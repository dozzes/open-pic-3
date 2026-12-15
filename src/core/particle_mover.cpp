#include "core/particle_mover.h"
#include "config/config.h"
#include "core/benchmark_timings.h"
#include "core/check_particle.h"
#include "core/particle_energy_budget.h"
#include "core/particle_push.h"
#include "io/binary_io.h"
#include "io/io_utilities.h"
#include "mpi/mpi_runtime.h"
#include "particles/particle_groups.h"
#include "particles/particles.h"
#include "util/aligned_alloc.h"
#include "util/cache_line.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <optional>
#include <stdexcept>

#include <fmt/core.h>
#include <omp.h>

namespace PIC {

namespace {

void log_error(const char* msg)
{
    // Rank as well as thread: every rank has a thread of this number.
    const std::string file_name =
        fmt::format("opic_thread_{}{}_move_particles_half_time_err.log", omp_get_thread_num(), Config::rank_suffix());
    std::ofstream(file_name, std::ios_base::app) << msg << std::endl;
}

// The current time in units of T_scale, or 0 when the case sets no scale.
double normalized_time()
{
    const double T_scale = Config::parameters().T_scale;
    return T_scale > 0.0 ? static_cast<double>(Config::current_time_step()) * Config::tau() / T_scale : 0.0;
}

// Per-group W = 1/2 m sum(ni |v|^2) [erg] of the particles deposited this step,
// with v at step*tau, the time written beside it, appended to energy_kin.txt on
// save steps. The file is truncated on the first save step so a rerun is never
// joined to an earlier one; a resumed run starts past it and keeps appending.
void write_group_kinetic_energy(const std::vector<double>& ni_v2_by_group)
{
    const auto& id_table        = ParticleGroups::groups_by_id_table();
    const bool  first_save_step = Config::current_time_step() <= Config::save_time_steps();
    FILE*       f               = fopen("energy_kin.txt", first_save_step ? "w" : "a");
    if (!f)
        return;

    // The append position is implementation-defined until the first write.
    fseek(f, 0, SEEK_END);
    if (ftell(f) == 0) {
        fputs("step\tt", f);
        for (const auto* g : id_table)
            fprintf(f, "\tW_%s", g->name.c_str());
        fputc('\n', f);
    }

    // Labelled with the step, as energy.txt is. Since the ion push field was
    // time-centred these velocities stand at its B's time; before, half a step
    // behind it. Either way the two files do not form a closed balance.
    fprintf(f, "%lld\t%e", static_cast<long long>(Config::current_time_step()), normalized_time());
    for (size_t gi = 0; gi < id_table.size(); ++gi)
        fprintf(f, "\t%e", 0.5 * id_table[gi]->mass * Constants::mp() * ni_v2_by_group[gi]);
    fputc('\n', f);
    fclose(f);
}

// Names of the removal reasons in the log, in RemovalReason order.
const char* const removal_reason_names[RemovalReasonCount] = {
    "x_lo", "x_hi", "y_lo", "y_hi", "z_lo", "z_hi", "absorbed", "cfl", "rejected"};

// Removals are summed over the save window and reported once per window: a
// driven case loses particles every step. A departure in a step's second half
// is found at the top of the next step, which only blurs the window edges.
RemovalTally window_removals{};
index_t      window_first_step = 0;

void report_removals(const RemovalTally& step_removals, const std::string& group_name, bool force = false)
{
    if (window_first_step == 0)
        window_first_step = Config::current_time_step();

    size_t window_total = 0;
    for (int r = 0; r < RemovalReasonCount; ++r) {
        window_removals[r] += step_removals[r];
        window_total += window_removals[r];
    }

    if (!force && !Config::is_on_save_step())
        return;

    if (window_total != 0) {
        Config::logger() << "steps " << window_first_step << "-" << Config::current_time_step()
                         << ": particles removed [" << group_name << "]:";
        for (int r = 0; r < RemovalReasonCount; ++r)
            if (window_removals[r] != 0)
                Config::logger() << ' ' << removal_reason_names[r] << '=' << window_removals[r];
        Config::logger() << '\n';
    }

    window_removals   = RemovalTally{};
    window_first_step = 0;
}

// One thread's energy ledgers, one per group, on cache lines no other thread writes.
using LedgerRow = std::vector<ParticleEnergyBudget, AlignedAllocator<ParticleEnergyBudget, cache_line_bytes>>;

ParticleEnergyBudget& group_ledger(LedgerRow& ledgers, const Particle& particle)
{
    if (particle.group_id < 0 || static_cast<size_t>(particle.group_id) >= ledgers.size())
        throw std::logic_error("Energy budget: invalid live particle group");
    return ledgers[particle.group_id];
}

void require_finite(double value, const char* what)
{
    if (!std::isfinite(value))
        throw std::runtime_error(std::string("Energy budget: non-finite ") + what);
}

// One live particle's entries in the energy ledger across one mover pass:
// kinetic energy before, the push and the work E did in it, then either the
// energy retained or the energy removed, keyed by why it was removed.
class ParticleBudgetProbe
{
  public:
    ParticleBudgetProbe(ParticleEnergyBudget& ledger, const Particle& particle, const RemovalTally& removals)
        : ledger_(ledger)
        , removals_before_(removals)
        , velocity_before_(particle.v)
    {
        const ParticleGroups::ParticleGroup& group = *ParticleGroups::groups_by_id_table()[particle.group_id];
        charge_                                    = group.charge;
        coefficient_                               = 0.5 * group.mass * Constants::mp() * particle.ni;
        kinetic_before_                            = coefficient_ * particle.v.get_sqr_len();
        require_finite(kinetic_before_, "particle kinetic energy before push");
        ledger_.before += kinetic_before_;
        ++ledger_.count_before;
        ledger_.ni_before += particle.ni;
    }

    DblVector* electric_field_sink() { return &electric_field_; }

    void record_push(const Particle& particle, const DblVector* physical_field = nullptr)
    {
        pushed_        = true;
        kinetic_after_ = coefficient_ * particle.v.get_sqr_len();
        require_finite(kinetic_after_, "particle kinetic energy after push");
        const double work = charge_ * Constants::e() * particle.ni * Config::tau()
                            * (electric_field_ * (0.5 * (velocity_before_ + particle.v)));
        require_finite(work, "particle electric work");
        ledger_.before_push += kinetic_before_;
        ledger_.after_push += kinetic_after_;
        const double physical_work = physical_field ? charge_ * Constants::e() * particle.ni * Config::tau()
                                                          * (*physical_field * (0.5 * (velocity_before_ + particle.v)))
                                                    : work;
        require_finite(physical_work, "particle physical electric work");
        ledger_.electric_work += physical_work;
        ledger_.reaction_work += work - physical_work;
        ledger_.push_residual_sum += kinetic_after_ - kinetic_before_ - work;
        ++ledger_.count_pushed;
    }

    void finish(bool removed, const Particle& particle, const RemovalTally& removals)
    {
        const double kinetic = pushed_ ? kinetic_after_ : kinetic_before_;
        if (removed) {
            add_removal_energy(ledger_, !pushed_, removal_mask(removals_before_, removals), particle.ni, kinetic);
        } else {
            ledger_.retained += kinetic;
            ++ledger_.count_retained;
            ledger_.ni_retained += particle.ni;
        }
    }

  private:
    ParticleEnergyBudget& ledger_;
    RemovalTally          removals_before_;
    DblVector             velocity_before_;
    DblVector             electric_field_;
    double                charge_         = 0.0;
    double                coefficient_    = 0.0;
    double                kinetic_before_ = 0.0;
    double                kinetic_after_  = 0.0;
    bool                  pushed_         = false;
};

} // namespace

void save_removal_window(std::ostream& out)
{
    BinaryIO::write_pod(out, window_removals);
    BinaryIO::write_pod<std::uint64_t>(out, window_first_step);
}

void load_removal_window(std::istream& in)
{
    BinaryIO::read_pod(in, window_removals);
    window_first_step = static_cast<index_t>(BinaryIO::read_pod<std::uint64_t>(in));
}

void flush_removal_report()
{
    report_removals(RemovalTally{}, ParticleGroups::all_particles_name, true);
}

void move_particles_half_time(std::vector<DensityGrid>&           density_grids,
                              const Grid&                         grid,
                              Particles&                          particles,
                              const std::string&                  group_name,
                              const std::vector<ValidatorAnswer>* validator_answers,
                              const std::vector<DblVector>*       physical_electric_field)
{
    print_tm("move_particles_half_time: ", group_name);
    if (physical_electric_field && physical_electric_field->size() != grid.raw_size())
        throw std::logic_error("Ion reaction ledger requires a complete physical E snapshot");
    particles.remove_inactives();

    const size_t      particles_num    = particles.size();
    const int         group_id         = ParticleGroups::get_id_by_name(group_name);
    const bool        move_all         = (group_name == ParticleGroups::all_particles_name);
    const CFLSeverity cfl_severity     = Config::CFL_severity();
    const bool        standard_scatter = Config::scatter_alg() == ScatterAlg::Standard;
    const size_t      thread_count     = static_cast<size_t>(omp_get_max_threads());
    if (validator_answers != nullptr && validator_answers->size() != particles_num)
        throw std::logic_error("move_particles_half_time: validator answers kept for a different particle count");

    // Pre-filtered indices give every thread real work; the full range needs none.
    std::vector<index_t> group_indices;
    if (!move_all) {
        group_indices.reserve(particles_num / 8);
        for (index_t p = 0; p < particles_num; ++p)
            if (particles[p].group_id == group_id)
                group_indices.push_back(p);
    }
    const index_t work_size = move_all ? static_cast<index_t>(particles_num) : static_cast<index_t>(group_indices.size());

    const size_t energy_groups = ParticleGroups::get_groups_count();
    const bool   do_energy     = move_all && Config::is_on_save_step() && !Mpi::enabled() && energy_groups > 0;
    // The per-thread sums below each sit on cache lines no other thread writes
    // (util/cache_line.h): the energy and budget rows are added to for every
    // deposited particle, the removal tallies for every removed one.
    using KineticRow = std::vector<double, AlignedAllocator<double, cache_line_bytes>>;
    std::vector<KineticRow> ke_by_thread;
    if (do_energy)
        ke_by_thread.assign(thread_count, KineticRow(energy_groups, 0.0));

    const bool do_budget = Config::parameters().save_energy_budget;
    if (do_budget && !move_all)
        throw std::invalid_argument("Energy budget requires the all-particle production mover");
    std::vector<LedgerRow> budget_by_thread;
    store_particle_energy_budget({});
    if (do_budget) {
        validate_energy_budget_parameters(Config::parameters());
        budget_by_thread.resize(thread_count, LedgerRow(energy_groups));
    }

    std::vector<PerThread<RemovalTally>> removals_by_thread(thread_count);
    long                                 err_count = 0;
#ifdef OPENPIC_BENCHMARK_TIMINGS
    long long benchmark_scattered = 0;
#endif

    // An exception may not leave a worksharing construct, so each iteration
    // catches its own; the thread then skips the rest (a worksharing loop may
    // not be broken out of), since the next particle usually fails the same way.
    // nowait + the explicit barrier: all threads meet before the region closes.
#ifdef OPENPIC_BENCHMARK_TIMINGS
#pragma omp parallel reduction(+ : err_count, benchmark_scattered)
#else
#pragma omp parallel reduction(+ : err_count)
#endif
    {
        const int     tid           = omp_get_thread_num();
        RemovalTally& removals      = removals_by_thread[static_cast<size_t>(tid)].value;
        bool          thread_failed = false;
#ifdef OPENPIC_PARTICLE_AUTO_SCHEDULE
#pragma omp for schedule(runtime) nowait
#elif defined(OPENPIC_PARTICLE_STATIC_SCHEDULE)
#pragma omp for schedule(static) nowait
#else
#pragma omp for schedule(guided) nowait
#endif
        for (index_t i = 0; i < work_size; ++i) {
            if (thread_failed)
                continue;

            try {
                const index_t p        = move_all ? i : group_indices[i];
                Particle&     particle = particles[p];

                std::optional<ParticleBudgetProbe> budget;
                if (do_budget && !particles.is_inactive(p))
                    budget.emplace(group_ledger(budget_by_thread[tid], particle), particle, removals);

                // This check removes (and reports) the particles that crossed a
                // face in the half-step drift at this step's start.
                const ValidatorAnswer answer =
                    validator_answers != nullptr ? (*validator_answers)[p] : ValidatorAnswer::NotAsked;
                const bool can_move = standard_scatter
                                          ? is_particle_can_move_standard(particles, p, grid, &removals, answer)
                                          : is_particle_can_move(particles, p, grid, &removals, answer);
                if (can_move) {
                    // The energy ledger splits the push work into the part done
                    // by the physical E and the reaction part. The physical E
                    // is a flat snapshot, so FieldView gives it the grid
                    // interface gather_face reads through, and the particle
                    // sees it with exactly the weights of its own push.
                    DblVector physical_field;
                    if (budget && physical_electric_field) {
                        struct FieldView
                        {
                            struct NodeType
                            {
                                DblVector value;
                            };
                            const Grid&                   grid;
                            const std::vector<DblVector>& field;
                            double                        step() const { return grid.step(); }
                            index_t                       size_x() const { return grid.size_x(); }
                            index_t                       size_y() const { return grid.size_y(); }
                            index_t                       size_z() const { return grid.size_z(); }
                            NodeType                      operator()(index_t i, index_t j, index_t k) const
                            {
                                return {field[(static_cast<size_t>(i) * size_y() + j) * size_z() + k]};
                            }
                        } view{grid, *physical_electric_field};
                        gather_face(view, particle.r, &FieldView::NodeType::value, physical_field);
                    }
                    push_particle(grid, particle, budget ? budget->electric_field_sink() : nullptr);
                    if (budget)
                        budget->record_push(particle, physical_electric_field ? &physical_field : nullptr);

                    const DblVector dr = Config::tau_2() * particle.v;
                    if (!check_particle_move(particle, grid, dr)) {
                        if (cfl_severity == CFLSeverity::Absorb) {
                            particles.remove_later(p);
                            ++removals[RemovedCFL];
                        } else {
                            ++err_count;
                        }
                    } else if (is_particle_can_scatter(particles, p, grid, dr, &removals)) {
                        scatter_particle(particle, density_grids[tid], dr);
                        // Only deposited particles count; a removed one is a loss.
                        if (do_energy && particle.group_id >= 0 && static_cast<size_t>(particle.group_id) < energy_groups)
                            ke_by_thread[static_cast<size_t>(tid)][static_cast<size_t>(particle.group_id)] +=
                                particle.ni * particle.v.get_sqr_len();
#ifdef OPENPIC_BENCHMARK_TIMINGS
                        ++benchmark_scattered;
#endif
                        particle.r += dr;
                    }
                }

                if (budget)
                    budget->finish(particles.is_inactive(p), particle, removals);
            } catch (std::exception& e) {
                log_error(e.what());
                ++err_count;
                thread_failed = true;
            } catch (...) {
                log_error("Unknown exception in move_particles_half_time");
                ++err_count;
                thread_failed = true;
            }
        }
#pragma omp barrier
    }

    // Population state, on save steps only; the flow is the removals line.
    const size_t inactive_now = particles.inactive_count();
    if (Config::is_on_save_step() && inactive_now != 0)
        console_write(fmt::format("  particles [{}]: live={} free={} slots={}\n",
                                  group_name,
                                  particles.size() - inactive_now,
                                  particles.free_slot_count(),
                                  particles.size()));

    RemovalTally step_removals{};
    for (const PerThread<RemovalTally>& thread_removals : removals_by_thread)
        for (int r = 0; r < RemovalReasonCount; ++r)
            step_removals[r] += thread_removals.value[r];
    report_removals(step_removals, group_name);

    if (do_energy) {
        std::vector<double> ni_v2(energy_groups, 0.0);
        for (const auto& thread_sums : ke_by_thread)
            for (size_t gi = 0; gi < energy_groups; ++gi)
                ni_v2[gi] += thread_sums[gi];
        write_group_kinetic_energy(ni_v2);
    }

    if (err_count != 0)
        throw std::domain_error("Error occurred during the simulation!\nSee opic_thread_*_err.log files for details.");

    if (do_budget) {
        std::vector<ParticleEnergyBudget> total(energy_groups);
        for (const auto& thread_budgets : budget_by_thread)
            for (size_t gi = 0; gi < energy_groups; ++gi)
                total[gi] += thread_budgets[gi];
        store_particle_energy_budget(std::move(total));
    }

#ifdef OPENPIC_BENCHMARK_TIMINGS
    benchmark_timings.particle_iterations += static_cast<long long>(work_size);
    benchmark_timings.particles_scattered += benchmark_scattered;
#endif
}

void deposit_trial_moments(std::vector<DensityGrid>&     density_grids,
                           const Grid&                   grid,
                           const Particles&              particles,
                           std::vector<ValidatorAnswer>& validator_answers)
{
    // Pushes a copy of every live particle and deposits where the copy would
    // land, leaving the particles themselves untouched. The answers of the
    // validator are kept, so the real move pass asks it once per particle.
    print_tm("deposit_trial_moments");

    const index_t particles_num = static_cast<index_t>(particles.size());
    const double  tau_2         = Config::tau_2();
    // Every slot is written below, so no answer outlives the step it was got in.
    validator_answers.assign(particles.size(), ValidatorAnswer::NotAsked);

    // A copy the move pass would stop the run over -- an overlong step, or a
    // validator that raises -- is only dropped here, not reported: the move pass
    // meets the same particle one call later and reports it, or removes it
    // where the CFL policy absorbs. An exception may not leave the parallel
    // loop in any case.
#ifdef OPENPIC_PARTICLE_AUTO_SCHEDULE
#pragma omp parallel for schedule(runtime)
#elif defined(OPENPIC_PARTICLE_STATIC_SCHEDULE)
#pragma omp parallel for schedule(static)
#else
#pragma omp parallel for schedule(guided)
#endif
    for (index_t p = 0; p < particles_num; ++p) {
        if (particles.is_inactive(p))
            continue;
        try {
            Particle trial = particles[p];
            if (!particle_would_move(grid, trial, validator_answers[p]))
                continue;

            push_particle(grid, trial);
            const DblVector dr = tau_2 * trial.v;
            if (is_step_within_limit(dr) && particle_would_scatter(grid, trial.r + dr))
                scatter_particle(trial, density_grids[omp_get_thread_num()], dr);
        } catch (...) {}
    }
}

void move_particles_full_time(const Grid& grid, Particles& particles, const std::string& group_name)
{
    print_tm("move_particles_full_time: ", group_name);

    const double tau_2         = Config::tau_2();
    const size_t particles_num = particles.size();
    const int    group_id      = ParticleGroups::get_id_by_name(group_name);
    const bool   move_all      = (group_name == ParticleGroups::all_particles_name);

    // The second half-step drift with the new velocity. Particles an earlier
    // push removed are already inactive.
#pragma omp parallel for schedule(static)
    for (index_t p = 0; p < particles_num; ++p)
        if ((move_all || group_id == particles[p].group_id) && !particles.is_inactive(p))
            particles[p].r += tau_2 * particles[p].v;
}

} // namespace PIC
