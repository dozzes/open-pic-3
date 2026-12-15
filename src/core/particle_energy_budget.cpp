#include "core/particle_energy_budget.h"
#include "mpi/mpi_runtime.h"
#include "particles/particle_groups.h"
#include "particles/particles.h"

#include <cmath>
#include <filesystem>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <utility>

namespace PIC {

namespace {

// Written by the mover once per step, read by write_step after it.
std::vector<ParticleEnergyBudget> last_step_budget;

void add_removals(std::map<unsigned, ParticleRemovalEnergy>& dest, const std::map<unsigned, ParticleRemovalEnergy>& src)
{
    for (const auto& [mask, removal] : src) {
        ParticleRemovalEnergy& sum = dest[mask];
        sum.count += removal.count;
        sum.ni += removal.ni;
        sum.energy += removal.energy;
    }
}

// CSV quoting: the field in double quotes, any quote inside it doubled.
std::string csv_quoted(const std::string& value)
{
    std::string quoted = "\"";
    for (const char ch : value) {
        if (ch == '"')
            quoted += '"';
        quoted += ch;
    }
    return quoted + '"';
}

} // namespace

ParticleEnergyBudget& ParticleEnergyBudget::operator+=(const ParticleEnergyBudget& other)
{
    before += other.before;
    before_push += other.before_push;
    after_push += other.after_push;
    retained += other.retained;
    electric_work += other.electric_work;
    reaction_work += other.reaction_work;
    removed_before += other.removed_before;
    removed_after += other.removed_after;
    push_residual_sum += other.push_residual_sum;
    count_before += other.count_before;
    count_pushed += other.count_pushed;
    count_retained += other.count_retained;
    ni_before += other.ni_before;
    ni_retained += other.ni_retained;
    add_removals(removals_before, other.removals_before);
    add_removals(removals_after, other.removals_after);
    return *this;
}

unsigned removal_mask(const RemovalTally& before, const RemovalTally& after)
{
    unsigned mask = 0;
    for (int reason = 0; reason < RemovalReasonCount; ++reason)
        if (after[reason] != before[reason])
            mask |= 1u << reason;
    return mask;
}

void add_removal_energy(ParticleEnergyBudget& ledger, bool before_push, unsigned mask, double ni, double energy)
{
    if (mask == 0)
        throw std::logic_error("Energy budget: a particle was removed without a removal reason");
    ParticleRemovalEnergy& removed = before_push ? ledger.removals_before[mask] : ledger.removals_after[mask];
    ++removed.count;
    removed.ni += ni;
    removed.energy += energy;
    (before_push ? ledger.removed_before : ledger.removed_after) += energy;
}

const std::vector<ParticleEnergyBudget>& particle_energy_budget_last_step()
{
    return last_step_budget;
}

void store_particle_energy_budget(std::vector<ParticleEnergyBudget> ledger)
{
    last_step_budget = std::move(ledger);
}

void validate_energy_budget_parameters(const Config::Parameters& params)
{
    if (!params.save_energy_budget)
        return;
    // The ledger books only the electric work on the ions and the energy of
    // removed particles. Every setting excluded here changes the energy in a
    // way it does not book, so the budget could not close.
    if (Mpi::enabled() || params.process_num != 1 || params.process_rank != 0
        || params.particle_push_alg != ParticlePushAlg::Boris || !params.cold_electrons_enabled
        || params.resistivity != 0.0 || params.kappa_friction != 0.0 || params.hyper_resistivity != 0.0
        || params.electron_thermal_diffusivity != 0.0 || params.magnetic_field_alg != MagneticFieldAlg::FDTD
        || params.field_time_integrator != FieldTimeIntegrator::MidpointPredictorCorrector || params.isotropic_curl_enabled
        || params.curl_grid_filter_active() || params.use_filtering || params.ohm_experimental_compatible_curl)
        throw std::invalid_argument("save_energy_budget requires serial cold Boris, eta=kappa=hyper=chi=0, "
                                    "FDTD MidpointPredictorCorrector with ordinary curl and no filters");
}

void EnergyBudgetOutput::begin(const Grid& grid, const Particles& particles)
{
    const char* paths[] = {"particle_energy_budget.csv",
                           "particle_energy_removals.csv",
                           "energy_synchronized.csv",
                           "energy_budget_initial.csv",
                           "energy_budget_field.csv"};
    for (const char* path : paths)
        if (std::filesystem::exists(path))
            throw std::runtime_error(std::string("Energy budget refuses existing output: ") + path);

    groups_.open(paths[0]);
    removals_.open(paths[1]);
    synchronized_.open(paths[2]);
    std::ofstream initial(paths[3]);
    if (!groups_ || !removals_ || !synchronized_ || !initial)
        throw std::runtime_error("Cannot create energy-budget diagnostics");
    groups_ << std::setprecision(17);
    removals_ << std::setprecision(17);
    synchronized_ << std::setprecision(17);
    initial << std::setprecision(17);

    // Since the ion push field was time-centred the push takes velocities from
    // the step's start to its end, so the retained energy of step n stands at
    // n*tau and pairs with B after the step's second half. The half-step norm
    // stays as a column: it is the B a frame of the step holds. Earlier runs
    // wrote time_half_s, Ki_half and S_half_*, pairing with the half-step B;
    // the analyzers tell the two layouts apart by these names.
    groups_ << "step,time_s,group_id,group,K_before,K_before_push,K_after_push,K_retained,work_E,"
               "K_removed_before,K_removed_after,N_before,N_pushed,N_retained,ni_before,ni_retained,"
               "residual_push,residual_population,push_residual_sum,K_previous_retained,K_between_movers,work_ion_reaction\n";
    removals_ << "step,group_id,group,phase,reason_mask,count,ni,K_removed\n";
    synchronized_ << "step,time_s,time_normalized,Ki,WB_all,WB_interior,S_all,S_interior,"
                     "WB_half_all,WB_half_interior\n";
    initial << "group_id,group,Ki_initial,WB_initial_all,WB_initial_interior\n";

    const auto& table = ParticleGroups::groups_by_id_table();
    previous_retained_.assign(table.size(), 0.0);
    for (index_t p = 0; p < particles.size(); ++p) {
        if (particles.is_inactive(p))
            continue;
        const Particle& particle = particles[p];
        if (particle.group_id < 0 || static_cast<size_t>(particle.group_id) >= table.size())
            throw std::runtime_error("Energy budget: invalid initial particle group");
        const double energy =
            0.5 * table[particle.group_id]->mass * Constants::mp() * particle.ni * particle.v.get_sqr_len();
        if (!std::isfinite(energy))
            throw std::runtime_error("Energy budget: non-finite initial particle kinetic energy");
        previous_retained_[particle.group_id] += energy;
    }

    // The starting kinetic energy is what the first step compares K_before with.
    const MagneticEnergy magnetic = measure_magnetic_energy(grid);
    for (size_t gi = 0; gi < table.size(); ++gi)
        initial << gi << ',' << csv_quoted(table[gi]->name) << ',' << previous_retained_[gi] << ',' << magnetic.all
                << ',' << magnetic.interior << '\n';
    initial.flush();
    if (!initial)
        throw std::runtime_error("Cannot write initial energy budget");
}

void EnergyBudgetOutput::write_step(const Config::Parameters& params, const MagneticEnergy& half, const MagneticEnergy& full)
{
    const auto& table   = ParticleGroups::groups_by_id_table();
    const auto& ledgers = particle_energy_budget_last_step();
    if (ledgers.size() != table.size())
        throw std::logic_error("Energy budget: incomplete per-group mover ledger");

    const auto   step    = params.current_time_step;
    const double time    = static_cast<double>(step) * params.tau;
    double       kinetic = 0.0;
    // residual_push is the push's own energy error; residual_population is
    // what remains of the whole step's change after the work and the removals.
    // K_between_movers is the change between the end of the previous step and
    // the start of this one, which no mover books.
    for (size_t gi = 0; gi < table.size(); ++gi) {
        const ParticleEnergyBudget& row  = ledgers[gi];
        const std::string           name = csv_quoted(table[gi]->name);
        kinetic += row.retained;
        groups_ << step << ',' << time << ',' << gi << ',' << name << ',' << row.before << ',' << row.before_push << ','
                << row.after_push << ',' << row.retained << ',' << row.electric_work << ',' << row.removed_before << ','
                << row.removed_after << ',' << row.count_before << ',' << row.count_pushed << ',' << row.count_retained
                << ',' << row.ni_before << ',' << row.ni_retained << ','
                << row.after_push - row.before_push - row.electric_work - row.reaction_work << ','
                << row.retained - row.before - row.electric_work - row.reaction_work + row.removed_before
                       + row.removed_after
                << ',' << row.push_residual_sum << ',' << previous_retained_[gi] << ','
                << row.before - previous_retained_[gi] << ',' << row.reaction_work << '\n';
        previous_retained_[gi] = row.retained;

        for (const bool before_push : {true, false})
            for (const auto& [mask, removal] : before_push ? row.removals_before : row.removals_after)
                removals_ << step << ',' << gi << ',' << name << ',' << (before_push ? "before_push" : "after_push")
                          << ',' << mask << ',' << removal.count << ',' << removal.ni << ',' << removal.energy << '\n';
    }
    synchronized_ << step << ',' << time << ',' << (params.T_scale > 0.0 ? time / params.T_scale : 0.0) << ','
                  << kinetic << ',' << full.all << ',' << full.interior << ',' << kinetic + full.all << ','
                  << kinetic + full.interior << ',' << half.all << ',' << half.interior << '\n';

    groups_.flush();
    removals_.flush();
    synchronized_.flush();
    if (!groups_ || !removals_ || !synchronized_)
        throw std::runtime_error("Cannot write energy-budget diagnostics");
}

} // namespace PIC
