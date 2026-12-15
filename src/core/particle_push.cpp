#include "core/particle_push.h"
#include "config/config.h"
#include "core/electron_model.h"
#include "core/solver_workspace.h"
#include "particles/particle_groups.h"

#include <algorithm>
#include <stdexcept>

namespace PIC {

IonPushFieldScope::IonPushFieldScope(Grid& grid, SolverWorkspace& workspace)
    : grid_(grid)
    , workspace_(workspace)
{
    // Swapped in rather than copied, and swapped back in the destructor.
    if (!Config::parameters().ohmic_bulk_reaction())
        return;
    if (workspace_.ion_push_E.size() != grid_.raw_size())
        throw std::logic_error("Ohmic ion reaction requires the current stage's Ohm field");
    for (size_t i = 0; i < grid_.raw_size(); ++i)
        std::swap(grid_.raw_get_unchecked(i).E, workspace_.ion_push_E[i]);
    active_ = true;
}

IonPushFieldScope::~IonPushFieldScope()
{
    if (active_)
        for (size_t i = 0; i < grid_.raw_size(); ++i)
            std::swap(grid_.raw_get_unchecked(i).E, workspace_.ion_push_E[i]);
}

namespace {

// q/m in CGS units, from the group's charge and mass in units of e and m_p.
double charge_to_mass(const Particle& particle)
{
    const ParticleGroups::ParticleGroup& group = *ParticleGroups::groups_by_id_table()[particle.group_id];
    return group.charge / group.mass * Constants::e_mp();
}

// Implicit (Crank-Nicolson) velocity update, solved in closed form:
//   v' = D * (M v_rhs), D = 1 / (1 + a^2 + b^2 + c^2), (a, b, c) = tau*q*B / (2mc).
void push_particle_std(const Grid& grid, Particle& rp, DblVector* gathered_electric_field)
{
    DblVector Bp;
    DblVector Ep;
    gather_edge(grid, rp.r, &Cell::B, Bp);
    gather_face(grid, rp.r, &Cell::E, Ep);
    if (gathered_electric_field)
        *gathered_electric_field = Ep;

    const double tau_qm   = Config::tau() * charge_to_mass(rp);
    const double tau_2qmc = 0.5 * tau_qm / Constants::c();

    const double a = tau_2qmc * Bp.x;
    const double b = tau_2qmc * Bp.y;
    const double c = tau_2qmc * Bp.z;

    const double A = rp.v.x + tau_qm * Ep.x + c * rp.v.y - b * rp.v.z;
    const double B = rp.v.y + tau_qm * Ep.y + a * rp.v.z - c * rp.v.x;
    const double C = rp.v.z + tau_qm * Ep.z + b * rp.v.x - a * rp.v.y;

    const double a2 = a * a;
    const double b2 = b * b;
    const double c2 = c * c;
    const double D  = 1.0 / (a2 + b2 + c2 + 1.0);
    const double ab = a * b;
    const double ac = a * c;
    const double bc = b * c;

    rp.v.x = D * (A + a2 * A + ab * B + B * c - b * C + ac * C);
    rp.v.y = D * (ab * A + B + b2 * B - A * c + a * C + bc * C);
    rp.v.z = D * (A * b - a * B + ac * A + bc * B + C + c2 * C);
}

// Boris: half an electric kick, a rotation about B, the second half kick.
void push_particle_Boris_impl(const Grid& grid, Particle& particle, DblVector* gathered_electric_field)
{
    DblVector B;
    DblVector E;
    gather_edge(grid, particle.r, &Cell::B, B);
    gather_face(grid, particle.r, &Cell::E, E);

    const double tau_2qm  = 0.5 * Config::tau() * charge_to_mass(particle);
    const double tau_2qmc = tau_2qm / Constants::c();

    const DblVector Vm = particle.v + tau_2qm * E;
    const DblVector V0 = Vm + tau_2qmc * (Vm % B);
    const double    d  = 2.0 * tau_2qmc / (1.0 + tau_2qmc * tau_2qmc * B.get_sqr_len());
    const DblVector Vp = Vm + d * (V0 % B);

    particle.v = Vp + tau_2qm * E;
    if (gathered_electric_field != nullptr)
        *gathered_electric_field = E;
}

} // namespace

void push_particle_Boris(const Grid& grid, Particle& particle)
{
    push_particle_Boris_impl(grid, particle, nullptr);
}

// The reaction to the electron-ion friction of Ohm's law:
//   du/dt = nu * (Ue - u),  nu = (q/m) * e * ne * eta,
// Its charge-weighted mean supplies the Ohm reaction; individual particles
// also relax their velocity spread. Applied as a backward-Euler drag step
// after the E+B push. Even with B=0 its local time error is O(tau^2*nu^2);
// the composition has additional splitting error and is generally first order.
void apply_kappa_ion_friction(const Grid& grid, Particle& particle)
{
    const Config::Parameters& params = Config::parameters();
    if (!params.kappa_mode())
        return;

    // The rate comes from the same kappa_eta Ohm's law uses, with the density
    // floored the same way; a second formula once lacked the eta ceiling and
    // left the box with a net force (docs/audits/Code_Audit_2026-09-05.md, 1.3).
    const double ne_p   = std::max(gather_center(grid, particle.r, &Cell::NP), params.dens_cutoff);
    const double tau_nu = Config::tau() * charge_to_mass(particle) * Constants::e() * ne_p * kappa_eta(params, ne_p);

    // Held faces carry UE = 0 because there is no plasma, not plasma at rest.
    // Weighting the rate by the live share of the stencil drags the ion towards
    // the mean over live faces only, and not at all when every face is held.
    DblVector UEp, live;
    gather_face(grid, particle.r, &Cell::UE, UEp);
    gather_face_live_weight(grid, params, particle.r, live);

    particle.v.x = (particle.v.x + tau_nu * UEp.x) / (1.0 + tau_nu * live.x);
    particle.v.y = (particle.v.y + tau_nu * UEp.y) / (1.0 + tau_nu * live.y);
    particle.v.z = (particle.v.z + tau_nu * UEp.z) / (1.0 + tau_nu * live.z);
}

void push_particle(const Grid& grid, Particle& particle, DblVector* gathered_electric_field)
{
    if (Config::particle_push_alg() == ParticlePushAlg::Boris)
        push_particle_Boris_impl(grid, particle, gathered_electric_field);
    else
        push_particle_std(grid, particle, gathered_electric_field);

    apply_kappa_ion_friction(grid, particle);
}

void scatter_particle(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    switch (Config::scatter_alg()) {
        case ScatterAlg::NGP:
            scatter_particle_ngp(particle, grid, dr);
            break;
        case ScatterAlg::CompatibleQuadratic:
            scatter_particle_compatible(particle, grid, dr);
            break;
        case ScatterAlg::TSC:
            scatter_particle_tsc(particle, grid, dr);
            break;
        default:
            // Zigzag and Esirkepov stay disabled: they do not accumulate the face
            // weight UP_NP that normalizes UP at boundaries.
            scatter_particle_std(particle, grid, dr);
            break;
    }
}

void scatter_particle_snapshot(const Particle& particle, DensityGrid& grid)
{
    scatter_particle(particle, grid, DblVector(0, 0, 0));
}

} // namespace PIC
