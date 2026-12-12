#pragma once

#include "config/config.h"
#include "core/check_particle.h"
#include "core/field_energy_budget.h"

#include <cstdint>
#include <fstream>
#include <map>
#include <vector>

namespace PIC {

// Diagnostic sums only: no quantity in this ledger feeds the advance.
// Energies are CGS erg; ni is the number of represented real ions.
struct ParticleRemovalEnergy
{
    std::uint64_t count  = 0;
    double        ni     = 0.0;
    double        energy = 0.0;
};

struct ParticleEnergyBudget
{
    double        before            = 0.0;
    double        before_push       = 0.0;
    double        after_push        = 0.0;
    double        retained          = 0.0;
    double        electric_work     = 0.0;
    double        reaction_work     = 0.0; // Opposite bulk-ion Ohmic force work.
    double        removed_before    = 0.0;
    double        removed_after     = 0.0;
    double        push_residual_sum = 0.0;
    std::uint64_t count_before      = 0;
    std::uint64_t count_pushed      = 0;
    std::uint64_t count_retained    = 0;
    double        ni_before         = 0.0;
    double        ni_retained       = 0.0;
    // Keyed by the bitmask of RemovalReason, so a corner departure through two
    // faces contributes its energy once.
    std::map<unsigned, ParticleRemovalEnergy> removals_before;
    std::map<unsigned, ParticleRemovalEnergy> removals_after;

    ParticleEnergyBudget& operator+=(const ParticleEnergyBudget& other);
};

// Bitmask of the reasons whose tallies differ between the two snapshots.
unsigned removal_mask(const RemovalTally& before, const RemovalTally& after);
// Books a removed particle's energy; throws if the removal has no reason.
void add_removal_energy(ParticleEnergyBudget& ledger, bool before_push, unsigned mask, double ni, double energy);

// Per-group ledger of the last move_particles_half_time call; empty when the
// diagnostic is off. Written only by the mover.
const std::vector<ParticleEnergyBudget>& particle_energy_budget_last_step();
void                                     store_particle_energy_budget(std::vector<ParticleEnergyBudget> ledger);

void validate_energy_budget_parameters(const Config::Parameters& params);

// The particle-side energy-budget CSVs. begin() refuses to start if any of the
// five budget files (these and energy_budget_field.csv) already exists, so a
// rerun can never truncate or be mixed into an earlier one.
class EnergyBudgetOutput
{
  public:
    void begin(const Grid& grid, const Particles& particles);
    void write_step(const Config::Parameters& params, const MagneticEnergy& half, const MagneticEnergy& full);

  private:
    std::ofstream       groups_, removals_, synchronized_;
    std::vector<double> previous_retained_;
};

} // namespace PIC
