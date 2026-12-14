#include "lua/bind_to_lua.h"
#include "config/config.h"
#include "lua/call_lua_function.h"
#include "lua/use_lua.h"
#include "core/gather_scatter.h"
#include "grid/boundary_sync.h"
#include "grid/grid.h"
#include "grid/grid_filters.h"
#include "particles/particles.h"
#include "particles/particle_groups.h"
#include "particles/marker_particles.h"
#include "particles/particle_placement.h"
#include "io/save_grid.h"
#include "io/io_utilities.h"

#include <fmt/core.h>
#define SOL_ALL_SAFETIES_ON 1
#include <sol/sol.hpp>
#include <string>
#include <iostream>
#include <stdexcept>
#include <type_traits>

namespace {

// Runtime callbacks may update fields, but changing an explicit closure after
// startup would invalidate its checks and recorded configuration. Refuse the
// write itself, before another OpenMP worker can observe the changed value.
template <class T>
void set_guarded_parameter(PIC::Config::Parameters& params,
                           T PIC::Config::Parameters::* member,
                           T value,
                           const char* name)
{
    constexpr bool is_closure_selector = std::is_same_v<T, PIC::ResistiveClosureKind>
        || std::is_same_v<T, PIC::RarefiedThermalProfile>
        || std::is_same_v<T, PIC::ResistiveStabilityPolicy>;
    if (params.resistive_configuration_locked ||
        (params.resistive_configuration_started && is_closure_selector)) {
        if (params.*member != value)
            throw std::domain_error(fmt::format(
                "Parameter '{}' belongs to the validated configuration and cannot change during a run. "
                "Set it before startup.", name));
        // Even storing the same value would race with an OpenMP reader.
        return;
    }
    params.*member = value;
}

template <class T>
auto guarded_parameter(T PIC::Config::Parameters::* member, const char* name)
{
    return sol::property(
        [member](const PIC::Config::Parameters& params) { return params.*member; },
        [member, name](PIC::Config::Parameters& params, T value) {
            set_guarded_parameter(params, member, value, name);
        });
}

template <class GridT>
void set_guarded_grid_step(GridT& grid, double step)
{
    if (PIC::Config::parameters().resistive_configuration_locked) {
        if (grid.step() != step)
            throw std::domain_error(
                "Grid step belongs to the validated configuration and cannot change during a run.");
        return;
    }
    grid.set_step(step);
}

template <class GridT>
void resize_guarded_grid(GridT& grid, index_t nx, index_t ny, index_t nz)
{
    if (PIC::Config::parameters().resistive_configuration_locked) {
        if (grid.size_x() != nx || grid.size_y() != ny || grid.size_z() != nz)
            throw std::domain_error(
                "Grid dimensions belong to the validated configuration and cannot change during a run.");
        return;
    }
    grid.resize(nx, ny, nz);
}

} // unnamed namespace

// --- THERMAL INITIALIZATION ---
void init_thermal_from_lua(Grid& grid, sol::state& lua)
{
    auto temp_func = lua["get_initial_Te"];

    for (index_t kx = 0; kx < grid.size_x(); ++kx) {
        for (index_t ky = 0; ky < grid.size_y(); ++ky) {
            for (index_t kz = 0; kz < grid.size_z(); ++kz) {
                // Get coordinates for Lua logic
                double x = kx * grid.step();
                double y = ky * grid.step();
                double z = kz * grid.step();

                // Call Lua function for each cell
                grid(kx, ky, kz).Te = temp_func(x, y, z);
            }
        }
    }
}

void open_script_environment(sol::state& lua)
{
    using namespace PIC;

    // --- INITIALIZE LUA LIBRARIES ---
    lua.open_libraries(sol::lib::base,
                       sol::lib::os,
                       sol::lib::io,
                       sol::lib::table,
                       sol::lib::package,
                       sol::lib::debug,
                       sol::lib::string,
                       sol::lib::math);
    lua["package"]["path"] = lua["package"]["path"].get<std::string>() + ";./?.lua";

    // Lua 5.4 removed math.pow; task scripts and sim/lib predate that.
    lua.script("math.pow = math.pow or function(x, y) return x ^ y end");

    // Everything a script prints joins the engine's own console output instead
    // of going straight to stdout, so that it cannot be written over the
    // progress bar (see console_write). Done by replacing the two standard
    // sinks rather than by publishing a special printer, because then no
    // sim/lib module and no case script has to remember to use it. Argument
    // conversion stays on the Lua side so that tostring metamethods still work.
    lua.set_function("opic_console_write", [](const std::string& text) { console_write(text); });
    // A long operation announces itself on the progress bar line and takes the
    // announcement down with "" when it finishes; see console_progress_note.
    lua.set_function("opic_progress_note", [](const std::string& text) { console_progress_note(text); });
    lua.script(R"(
        local sink = opic_console_write
        io.write = function(...)
            for i = 1, select('#', ...) do sink(tostring((select(i, ...)))) end
            return io.stdout
        end
        print = function(...)
            local parts = {}
            for i = 1, select('#', ...) do parts[i] = tostring((select(i, ...))) end
            sink(table.concat(parts, '\t') .. '\n')
        end
    )");
}

bool bind_to_lua(sol::state& lua, const char* lua_cfg_file_name, Grid& grid, Particles& particles)
{
    using namespace PIC;

    open_script_environment(lua);

    // --- BIND GLOBAL FUNCTIONS ---
    lua.set_function("pic_gather", sol::overload([](const Grid& g, const DblVector& v, Grid::NodeType& n) {
                         from_grid_to_point(g, v, n);
                     }));
    lua.set_function("pic_save_grid_node", &save_grid_node);

    // --- BIND DblVector ---
    lua.new_usertype<DblVector>(
        "DblVector",
        sol::call_constructor,
        sol::constructors<DblVector(), DblVector(const DblVector&), DblVector(double, double, double)>(),
        "x",
        sol::property(&DblVector::get_x, &DblVector::set_x),
        "y",
        sol::property(&DblVector::get_y, &DblVector::set_y),
        "z",
        sol::property(&DblVector::get_z, &DblVector::set_z),
        "abs",
        &DblVector::abs);

    // --- BIND ENUMS ---
    lua.new_enum("CellState",
                 "cs_active",
                 CellState::cs_active,
                 "cs_absorptive",
                 CellState::cs_absorptive,
                 "cs_custom",
                 CellState::cs_custom);

    lua.new_enum("Diagnostics",
                 "no_diag",
                 Diagnostics::no_diag,
                 "save_positions",
                 Diagnostics::save_positions,
                 "save_grid_values",
                 Diagnostics::save_grid_values,
                 "save_all",
                 Diagnostics::save_all);

    // --- BIND CELL ---
    lua.new_usertype<Cell>(
        "Cell",
        sol::constructors<Cell(),
                          Cell(double, const DblVector&, const DblVector&, const DblVector&, const DblVector&, double, double&),
                          Cell(const Cell&)>(),
        "NP",
        &Cell::NP,
        "B",
        &Cell::B,
        "E",
        &Cell::E,
        "UE",
        &Cell::UE,
        "UP",
        &Cell::UP,
        "Te",
        &Cell::Te,
        "eta",
        &Cell::eta,
        "state",
        sol::property(&Cell::state, &Cell::set_state),
        // Set where a body is built (sim/lib/em_field.lua), alongside the
        // absorptive state that takes its particles out: this is the half that
        // holds its field. See Cell::solid in grid/grid.h.
        "solid",
        sol::property(&Cell::solid, &Cell::set_solid));

    // --- BIND GRID ---
    lua.new_usertype<Grid>("Grid",
                           "at",
                           sol::overload(static_cast<Cell& (Grid::*)(index_t, index_t, index_t)>(&Grid::at),
                                         static_cast<const Cell& (Grid::*)(index_t, index_t, index_t) const>(&Grid::at)),
                           "set",
                           &Grid::set,
                           "size_x",
                           &Grid::size_x,
                           "size_y",
                           &Grid::size_y,
                           "size_z",
                           &Grid::size_z,
                           "resize",
                           &resize_guarded_grid<Grid>,
                           "length_x",
                           &Grid::length_x,
                           "length_y",
                           &Grid::length_y,
                           "length_z",
                           &Grid::length_z,
                           "set_boundary_state",
                           &Grid::set_boundary_state,
                           "step",
                           sol::property(&Grid::step, &set_guarded_grid_step<Grid>),
                           "sync_boundary_scalar",
                           static_cast<void (*)(Grid&, const std::string&)>(&sync_boundary_scalar),
                           "sync_boundary_vector",
                           static_cast<void (*)(Grid&, const std::string&)>(&sync_boundary_vector));

    // --- BIND DENSITY ---
    lua.new_usertype<Density>(
        "Density", sol::call_constructor, sol::constructors<Density()>(), "UP", &Density::UP, "NP", &Density::NP);

    // --- BIND DENSITYGRID ---
    lua.new_usertype<DensityGrid>(
        "DensityGrid",
        "at",
        sol::overload(static_cast<Density& (DensityGrid::*)(index_t, index_t, index_t)>(&DensityGrid::at),
                      static_cast<const Density& (DensityGrid::*)(index_t, index_t, index_t) const>(&DensityGrid::at)),
        "size_x",
        &DensityGrid::size_x,
        "size_y",
        &DensityGrid::size_y,
        "size_z",
        &DensityGrid::size_z,
        "step",
        sol::property(&DensityGrid::step, &set_guarded_grid_step<DensityGrid>),
        "resize",
        &resize_guarded_grid<DensityGrid>,
        "cell_volume",
        &DensityGrid::cell_volume,
        "sync_boundary_scalar",
        static_cast<void (*)(DensityGrid&, const std::string&)>(&sync_boundary_scalar),
        "sync_boundary_vector",
        static_cast<void (*)(DensityGrid&, const std::string&)>(&sync_boundary_vector));

    // --- BIND USERGRIDFILTERS ---
    lua.new_usertype<UserGridFilters>("GridSaveFilters", "at", &UserGridFilters::at, "add", &UserGridFilters::append);

    // --- BIND PARTICLE ---
    lua.new_usertype<Particle>("Particle",
                               sol::constructors<Particle(),
                                                 Particle(const Particle&),
                                                 Particle(int, const DblVector&, const DblVector&, double),
                                                 Particle(int, double, double, double, double, double, double, double)>(),
                               "ni",
                               &Particle::ni,
                               "r",
                               &Particle::r,
                               "v",
                               &Particle::v,
                               "group_id",
                               sol::readonly(&Particle::group_id));

    // --- BIND PARTICLES ---
    lua.new_usertype<Particles>(
        "Particles",
        sol::constructors<Particles()>(),
        "at",
        sol::overload(static_cast<Particle& (Particles::*)(index_t)>(&Particles::at),
                      static_cast<const Particle& (Particles::*)(index_t) const>(&Particles::at)),
        "set",
        sol::overload(
            static_cast<void (Particles::*)(index_t, const Particle&)>(&Particles::set),
            static_cast<void (Particles::*)(index_t, const std::string&, const DblVector&, const DblVector&, double)>(
                &Particles::set),
            static_cast<void (Particles::*)(index_t, int, double, double, double, double, double, double, double)>(
                &Particles::set)),
        "add",
        sol::overload(static_cast<void (Particles::*)(const Particle&)>(&Particles::add),
                      static_cast<void (Particles::*)(const std::string&, const DblVector&, const DblVector&, double)>(
                          &Particles::add),
                      static_cast<void (Particles::*)(int, double, double, double, double, double, double, double)>(
                          &Particles::add)),
        "erase",
        &Particles::erase,
        "size",
        sol::property(&Particles::size, &Particles::resize));

    // --- BIND PARTICLEGROUPS ---
    lua.new_usertype<ParticleGroups::ParticleGroup>("ParticleGroup",
                                                    "name",
                                                    &ParticleGroups::ParticleGroup::name,
                                                    "id",
                                                    &ParticleGroups::ParticleGroup::id,
                                                    "charge",
                                                    &ParticleGroups::ParticleGroup::charge,
                                                    "mass",
                                                    &ParticleGroups::ParticleGroup::mass,
                                                    "boundary_kind",
                                                    &ParticleGroups::ParticleGroup::boundary_kind);

    lua.new_usertype<ParticleGroups>("ParticleGroups",
                                     "create_group",
                                     &ParticleGroups::create_group,
                                     "set_boundary_kind",
                                     &ParticleGroups::set_boundary_kind,
                                     "get_group",
                                     sol::overload([](ParticleGroups&    self,
                                                      const std::string& name) { return self.get_group(name); },
                                                   [](ParticleGroups& self, int id) { return self.get_group(id); }));

    // --- BIND MARKERPARTICLES ---
    // A deck hands add() the same number it hands Particles::set() -- the global
    // placement index, counted off as it walks its own lattice. It has no way to
    // know that under MPI this rank holds only one site in every partition_size,
    // at a slot of its own, so the translation is made here rather than at the
    // ten call sites in sim/lib and in every deck beyond them. Binding
    // insert_idx() straight through recorded the site number and the marker then
    // followed whatever particle happened to occupy that slot
    // (docs/audits/Code_Audit_2026-09-05.md, 3).
    lua.new_usertype<MarkerParticles>(
        "MarkerParticles",
        "add",
        [&particles](MarkerParticles& self, const std::string& name, index_t global_idx) {
            const index_t slot = particles.slot_of_global_index(global_idx);
            if (slot != Particles::not_owned)
                self.insert_idx(name, slot);
        });

    // --- BIND CONSTANTS ---
    sol::table pic       = lua.create_named_table("PIC");
    sol::table constants = pic.create_named("Constants");

    constants["c"]  = PIC::Constants::c();
    constants["e"]  = PIC::Constants::e();
    constants["mp"] = PIC::Constants::mp();
    constants["me"] = PIC::Constants::me();

    // --- BIND PARAMETER ENUMS ---
    lua.new_enum("ParticlePushAlg", "Direct", ParticlePushAlg::Direct, "Boris", ParticlePushAlg::Boris);

    lua.new_enum("ScatterAlg", "Standard", ScatterAlg::Standard, "NGP", ScatterAlg::NGP, "TSC", ScatterAlg::TSC, "CompatibleQuadratic", ScatterAlg::CompatibleQuadratic
                 // "Zigzag",    ScatterAlg::Zigzag,    // disabled: no UP_NP accumulation
                 // "Esirkepov", ScatterAlg::Esirkepov  // disabled: no UP_NP accumulation
    );

    lua.new_enum("GridThreshold", "Min_Density", GridThreshold::Min_Density, "Local_CFL", GridThreshold::Local_CFL);

    lua.new_enum("CFLSeverity", "Ignore", CFLSeverity::Ignore, "Absorb", CFLSeverity::Absorb, "Stop", CFLSeverity::Stop);

    lua.new_enum("MagneticFieldAlg", "FDTD", MagneticFieldAlg::FDTD, "PSTD", MagneticFieldAlg::PSTD);
    lua.new_enum("FieldTimeIntegrator",
                 "MidpointPredictorCorrector", FieldTimeIntegrator::MidpointPredictorCorrector,
                 "SSPRK3", FieldTimeIntegrator::SSPRK3);

    lua.new_enum("OhmLaw",
                 "Standard", OhmLaw::Standard,
                 "AdjointA2", OhmLaw::AdjointA2,
                 "Pair", OhmLaw::Pair);

    lua.new_enum("ResistiveClosureKind",
                 "Legacy", ResistiveClosureKind::Legacy,
                 "None", ResistiveClosureKind::None,
                 "OhmicConstant", ResistiveClosureKind::OhmicConstant,
                 "OhmicSpitzer", ResistiveClosureKind::OhmicSpitzer,
                 "KappaFriction", ResistiveClosureKind::KappaFriction);
    lua.new_enum("RarefiedThermalProfile",
                 "Legacy", RarefiedThermalProfile::Legacy,
                 "Cold", RarefiedThermalProfile::Cold,
                 "ReferenceHold", RarefiedThermalProfile::ReferenceHold,
                 "NoReferenceHold", RarefiedThermalProfile::NoReferenceHold);
    lua.new_enum("ResistiveStabilityPolicy",
                 "CapCurrent", ResistiveStabilityPolicy::CapCurrent,
                 "RejectOnExceed", ResistiveStabilityPolicy::RejectOnExceed);

    lua.new_enum("CurlFilterSites",
                 "All",
                 CurlFilterSites::All,
                 "Faraday",
                 CurlFilterSites::Faraday,
                 "Ohm",
                 CurlFilterSites::Ohm);

    lua.new_enum("BoundaryKind",
                 "Default",
                 ParticleGroups::BoundaryKind::Default,
                 "FlowBackground",
                 ParticleGroups::BoundaryKind::FlowBackground);

    // --- BIND CONFIG PARAMETERS ---
    lua.new_usertype<Config::Parameters>("Parameters",
                                         "tau",
                                         guarded_parameter(&Config::Parameters::tau, "tau"),
                                         "field_substeps",
                                         guarded_parameter(&Config::Parameters::field_substeps, "field_substeps"),
                                         "field_time_integrator",
                                         guarded_parameter(&Config::Parameters::field_time_integrator, "field_time_integrator"),
                                         "save_divb_diagnostics",
                                         &Config::Parameters::save_divb_diagnostics,
                                         "save_energy_budget",
                                         &Config::Parameters::save_energy_budget,
                                         "save_observer_turns",
                                         &Config::Parameters::save_observer_turns,
                                         "observer_turn_axis_x",
                                         &Config::Parameters::observer_turn_axis_x,
                                         "observer_turn_axis_y",
                                         &Config::Parameters::observer_turn_axis_y,
                                         "time_steps",
                                         &Config::Parameters::time_steps,
                                         "current_time_step",
                                         sol::readonly(&Config::Parameters::current_time_step),
                                         "save_time_steps",
                                         &Config::Parameters::save_time_steps,
                                         "dens_cutoff",
                                         guarded_parameter(&Config::Parameters::dens_cutoff, "dens_cutoff"),
                                         "save_all_particles",
                                         &Config::Parameters::save_all_particles,
                                         "save_particle_diagnostics",
                                         &Config::Parameters::save_particle_diagnostics,
                                         "save_raw_grid_debug",
                                         &Config::Parameters::save_raw_grid_debug,
                                         "save_whole_grid",
                                         &Config::Parameters::save_whole_grid,
                                         "save_grid_x_plains",
                                         &Config::Parameters::save_grid_x_plains,
                                         "save_grid_y_plains",
                                         &Config::Parameters::save_grid_y_plains,
                                         "save_grid_z_plains",
                                         &Config::Parameters::save_grid_z_plains,
                                         "save_grid_x_plain_index",
                                         &Config::Parameters::save_grid_x_plain_index,
                                         "save_grid_y_plain_index",
                                         &Config::Parameters::save_grid_y_plain_index,
                                         "save_grid_z_plain_index",
                                         &Config::Parameters::save_grid_z_plain_index,
                                         "os_name",
                                         sol::readonly(&Config::Parameters::os_name),
                                         "process_idx",
                                         sol::readonly(&Config::Parameters::process_rank),
                                         "process_num",
                                         sol::readonly(&Config::Parameters::process_num),
                                         "L_scale",
                                         guarded_parameter(&Config::Parameters::L_scale, "L_scale"),
                                         "T_scale",
                                         guarded_parameter(&Config::Parameters::T_scale, "T_scale"),
                                         "U_scale",
                                         guarded_parameter(&Config::Parameters::U_scale, "U_scale"),
                                         "N_scale",
                                         guarded_parameter(&Config::Parameters::N_scale, "N_scale"),
                                         "E_scale",
                                         guarded_parameter(&Config::Parameters::E_scale, "E_scale"),
                                         "B_scale",
                                         guarded_parameter(&Config::Parameters::B_scale, "B_scale"),
                                         "push_method",
                                         guarded_parameter(&Config::Parameters::particle_push_alg, "particle_push_alg"),
                                         "scatter_method",
                                         guarded_parameter(&Config::Parameters::scatter_alg, "scatter_alg"),
                                         "grid_threshold",
                                         guarded_parameter(&Config::Parameters::grid_threshold, "grid_threshold"),
                                         "electron_thermal_diffusivity",
                                         guarded_parameter(&Config::Parameters::electron_thermal_diffusivity, "electron_thermal_diffusivity"),
                                         "density_threshold",
                                         guarded_parameter(&Config::Parameters::grid_threshold, "grid_threshold"),
                                         "cfl_severity",
                                         guarded_parameter(&Config::Parameters::CFL_severity, "CFL_severity"),
                                         "resistivity",
                                         guarded_parameter(&Config::Parameters::resistivity, "resistivity"),
                                         "resistive_closure_kind",
                                         guarded_parameter(&Config::Parameters::resistive_closure_kind, "resistive_closure_kind"),
                                         "rarefied_thermal_profile",
                                         guarded_parameter(&Config::Parameters::rarefied_thermal_profile, "rarefied_thermal_profile"),
                                         "resistive_stability_policy",
                                         guarded_parameter(&Config::Parameters::resistive_stability_policy, "resistive_stability_policy"),
                                         "expected_electrons",
                                         guarded_parameter(&Config::Parameters::expected_electrons, "expected_electrons"),
                                         "expected_resistive_closure",
                                         guarded_parameter(&Config::Parameters::expected_resistive_closure, "expected_resistive_closure"),
                                         "expected_hypercorrection",
                                         guarded_parameter(&Config::Parameters::expected_hypercorrection, "expected_hypercorrection"),
                                         "validate_resistive_configuration",
                                         &Config::Parameters::validate_resistive_configuration,
                                         "resolved_resistive_closure",
                                         sol::property(&Config::Parameters::resolved_resistive_closure_name),
                                         "resistive_configuration_summary",
                                         sol::property(&Config::Parameters::resistive_configuration_summary),
                                         // Read-only: the solver owns this counter, and a case or
                                         // a diagnostic that wrote to it would be silently editing
                                         // the run's energy ledger.
                                         "resistive_dissipation",
                                         sol::readonly(&Config::Parameters::resistive_dissipation),
                                         "hyper_magnetic_energy_change",
                                         sol::readonly(&Config::Parameters::hyper_magnetic_energy_change),
                                         // Read-only for the same reason: the two energies the
                                         // electron energy equation cannot deliver are counted by
                                         // the solver, and a case that wrote to them would be
                                         // editing the record of its own defect.
                                         "electron_energy_floor_input",
                                         sol::readonly(&Config::Parameters::electron_energy_floor_input),
                                         "electron_heat_dropped",
                                         sol::readonly(&Config::Parameters::electron_heat_dropped),
                                         "Spitzer_Te_ref",
                                         guarded_parameter(&Config::Parameters::Spitzer_Te_ref, "Spitzer_Te_ref"),
                                         "Spitzer_Te_smooth_passes",
                                         guarded_parameter(&Config::Parameters::Spitzer_Te_smooth_passes, "Spitzer_Te_smooth_passes"),
                                         "Spitzer_eta_floor_mult",
                                         guarded_parameter(&Config::Parameters::Spitzer_eta_floor_mult, "Spitzer_eta_floor_mult"),
                                         "Spitzer_eta_ceil_mult",
                                         guarded_parameter(&Config::Parameters::Spitzer_eta_ceil_mult, "Spitzer_eta_ceil_mult"),
                                         "hyper_resistivity",
                                         guarded_parameter(&Config::Parameters::hyper_resistivity, "hyper_resistivity"),
                                         "kappa_friction",
                                         guarded_parameter(&Config::Parameters::kappa_friction, "kappa_friction"),
                                         "kappa_B_ref",
                                         guarded_parameter(&Config::Parameters::kappa_B_ref, "kappa_B_ref"),
                                         "kappa_vacuum_gate",
                                         guarded_parameter(&Config::Parameters::kappa_vacuum_gate, "kappa_vacuum_gate"),
                                         "use_filtering",
                                         guarded_parameter(&Config::Parameters::use_filtering, "use_filtering"),
                                         "random_seed",
                                         guarded_parameter(&Config::Parameters::random_seed, "random_seed"),
                                         "magnetic_field_alg",
                                         guarded_parameter(&Config::Parameters::magnetic_field_alg, "magnetic_field_alg"),
                                         "isotropic_curl_enabled",
                                         guarded_parameter(&Config::Parameters::isotropic_curl_enabled, "isotropic_curl_enabled"),
                                         "isotropic_curl_weight",
                                         guarded_parameter(&Config::Parameters::isotropic_curl_weight, "isotropic_curl_weight"),
                                         "ohm_face_B_isotropic_enabled",
                                         guarded_parameter(&Config::Parameters::ohm_face_B_isotropic_enabled, "ohm_face_B_isotropic_enabled"),
                                         "ohm_law",
                                         guarded_parameter(&Config::Parameters::ohm_law, "ohm_law"),
                                         "ohm_experimental_interpolation_order",
                                         guarded_parameter(&Config::Parameters::ohm_experimental_interpolation_order, "ohm_experimental_interpolation_order"),
                                         "ohm_experimental_density_split",
                                         guarded_parameter(&Config::Parameters::ohm_experimental_density_split, "ohm_experimental_density_split"),
                                         "ohm_pair_axial_isotropy",
                                         guarded_parameter(&Config::Parameters::ohm_pair_axial_isotropy, "ohm_pair_axial_isotropy"),
                                         "ohm_experimental_spectral_correction",
                                         guarded_parameter(&Config::Parameters::ohm_experimental_spectral_correction, "ohm_experimental_spectral_correction"),
                                         "ohm_experimental_compatible_curl",
                                         guarded_parameter(&Config::Parameters::ohm_experimental_compatible_curl, "ohm_experimental_compatible_curl"),
                                         "ohm_spectral_periodic_axes",
                                         guarded_parameter(&Config::Parameters::ohm_spectral_periodic_axes, "ohm_spectral_periodic_axes"),
                                         "curl_grid_filter_strength",
                                         guarded_parameter(&Config::Parameters::curl_grid_filter_strength, "curl_grid_filter_strength"),
                                         "curl_grid_filter_passes",
                                         guarded_parameter(&Config::Parameters::curl_grid_filter_passes, "curl_grid_filter_passes"),
                                         "curl_grid_filter_sites",
                                         guarded_parameter(&Config::Parameters::curl_grid_filter_sites, "curl_grid_filter_sites"),
                                         "curl_grid_filter_compensated",
                                         guarded_parameter(&Config::Parameters::curl_grid_filter_compensated, "curl_grid_filter_compensated"),
                                         "cold_electrons_enabled",
                                         guarded_parameter(&Config::Parameters::cold_electrons_enabled, "cold_electrons_enabled"),
                                         "isothermal_Te",
                                         guarded_parameter(&Config::Parameters::isothermal_Te, "isothermal_Te"),
                                         "freeze_empty_cell_field",
                                         guarded_parameter(&Config::Parameters::freeze_empty_cell_field, "freeze_empty_cell_field"));

    try {
        // --- ASSIGN GLOBAL INSTANCES ---
        lua["pic_grid"]      = &grid;
        lua["pic_particles"] = &particles;

        static UserGridFilters grid_save_filters;
        lua["pic_grid_save_filters"] = &grid_save_filters;

        static ParticleGroups part_groups;
        lua["pic_particle_groups"] = &part_groups;

        static MarkerParticles markers;
        lua["pic_marker_particles"] = &markers;

        bind_particle_placement(lua, particles, part_groups, markers);

        Config::Parameters& parameters = Config::parameters();
        parameters.cfg_script_name     = lua_cfg_file_name;
        lua["pic_parameters"]          = &parameters;

        // --- CONFIG SETTER METHODS (called from main.lua before sim_core) ---
        // Usage: pic_config.set_Spitzer_eta_floor_mult(1.0) etc.
        sol::table pic_config = lua.create_table();
        pic_config.set_function("set_Spitzer_eta_floor_mult",
            [&parameters](double val) { set_guarded_parameter(parameters, &Config::Parameters::Spitzer_eta_floor_mult, val, "Spitzer_eta_floor_mult"); });
        pic_config.set_function("set_Spitzer_eta_ceil_mult",
            [&parameters](double val) { set_guarded_parameter(parameters, &Config::Parameters::Spitzer_eta_ceil_mult, val, "Spitzer_eta_ceil_mult"); });
        pic_config.set_function("set_Spitzer_Te_ref",
            [&parameters](double val) { set_guarded_parameter(parameters, &Config::Parameters::Spitzer_Te_ref, val, "Spitzer_Te_ref"); });
        pic_config.set_function("set_isotropic_curl_enabled",
            [&parameters](bool val) { set_guarded_parameter(parameters, &Config::Parameters::isotropic_curl_enabled, val, "isotropic_curl_enabled"); });
        pic_config.set_function("set_isotropic_curl_weight",
            [&parameters](double val) { set_guarded_parameter(parameters, &Config::Parameters::isotropic_curl_weight, val, "isotropic_curl_weight"); });
        pic_config.set_function("set_ohm_face_B_isotropic_enabled",
            [&parameters](bool val) { set_guarded_parameter(parameters, &Config::Parameters::ohm_face_B_isotropic_enabled, val, "ohm_face_B_isotropic_enabled"); });
        pic_config.set_function("set_ohm_law",
            [&parameters](OhmLaw val) { set_guarded_parameter(parameters, &Config::Parameters::ohm_law, val, "ohm_law"); });
        pic_config.set_function("set_ohm_experimental_interpolation_order",
            [&parameters](int val) { set_guarded_parameter(parameters, &Config::Parameters::ohm_experimental_interpolation_order, val, "ohm_experimental_interpolation_order"); });
        pic_config.set_function("set_ohm_experimental_density_split",
            [&parameters](bool val) { set_guarded_parameter(parameters, &Config::Parameters::ohm_experimental_density_split, val, "ohm_experimental_density_split"); });
        pic_config.set_function("set_ohm_pair_axial_isotropy",
            [&parameters](bool val) { set_guarded_parameter(parameters, &Config::Parameters::ohm_pair_axial_isotropy, val, "ohm_pair_axial_isotropy"); });
        pic_config.set_function("set_ohm_experimental_spectral_correction",
            [&parameters](bool val) { set_guarded_parameter(parameters, &Config::Parameters::ohm_experimental_spectral_correction, val, "ohm_experimental_spectral_correction"); });
        pic_config.set_function("set_ohm_spectral_periodic_axes",
            [&parameters](int val) { set_guarded_parameter(parameters, &Config::Parameters::ohm_spectral_periodic_axes, val, "ohm_spectral_periodic_axes"); });
        pic_config.set_function("set_ohm_experimental_compatible_curl",
            [&parameters](bool val) { set_guarded_parameter(parameters, &Config::Parameters::ohm_experimental_compatible_curl, val, "ohm_experimental_compatible_curl"); });
        pic_config.set_function("set_curl_grid_filter_strength",
            [&parameters](double val) { set_guarded_parameter(parameters, &Config::Parameters::curl_grid_filter_strength, val, "curl_grid_filter_strength"); });
        pic_config.set_function("set_curl_grid_filter_passes",
            [&parameters](int val) { set_guarded_parameter(parameters, &Config::Parameters::curl_grid_filter_passes, val, "curl_grid_filter_passes"); });
        pic_config.set_function("set_curl_grid_filter_sites",
            [&parameters](CurlFilterSites val) { set_guarded_parameter(parameters, &Config::Parameters::curl_grid_filter_sites, val, "curl_grid_filter_sites"); });
        pic_config.set_function("set_curl_grid_filter_compensated",
            [&parameters](bool val) { set_guarded_parameter(parameters, &Config::Parameters::curl_grid_filter_compensated, val, "curl_grid_filter_compensated"); });
        pic_config.set_function("set_cold_electrons_enabled",
            [&parameters](bool val) { set_guarded_parameter(parameters, &Config::Parameters::cold_electrons_enabled, val, "cold_electrons_enabled"); });
        pic_config.set_function("set_kappa_friction",
            [&parameters](double val) { set_guarded_parameter(parameters, &Config::Parameters::kappa_friction, val, "kappa_friction"); });
        pic_config.set_function("set_resistivity",
            [&parameters](double val) { set_guarded_parameter(parameters, &Config::Parameters::resistivity, val, "resistivity"); });
        pic_config.set_function("set_field_substeps",
            [&parameters](int val) { set_guarded_parameter(parameters, &Config::Parameters::field_substeps, val, "field_substeps"); });
        pic_config.set_function("set_field_time_integrator",
            [&parameters](FieldTimeIntegrator val) { set_guarded_parameter(parameters, &Config::Parameters::field_time_integrator, val, "field_time_integrator"); });
        pic_config.set_function("set_save_divb_diagnostics",
            [&parameters](bool val) { parameters.save_divb_diagnostics = val; });
        pic_config.set_function("set_save_energy_budget",
            [&parameters](bool val) { parameters.save_energy_budget = val; });
        pic_config.set_function("set_verbosity_level",
            [&parameters](int val) { parameters.set_verbosity_level(val); });
        lua["pic_config"] = pic_config;

        // --- EXECUTE CONFIGURATION SCRIPT ---
        sol::state_view sv(static_cast<lua_State*>(lua));
        auto            result = sv.script_file(PIC::Config::cfg_script_name());

        if (!result.valid()) {
            sol::error  err       = result;
            std::string error_msg = fmt::format("FATAL: Lua execution failed: {}\n", err.what());
            fmt::print(stderr, "{}", error_msg);
            throw std::runtime_error(error_msg);
        }

        // --- POST-SCRIPT SYNCHRONIZATION ---
        // The electron model as a bare Lua global, which is how the fourteen
        // decks written against the pre-groups library state it (every deck of
        // sim/tasks/examples/ and MA20_D14_UNIF_COLD_CIC). They are kept
        // runnable, so the global is still read.
        //
        // It may not contradict the parameter, though. Every other setting
        // reaches the engine through the state schema and the pic_parameters
        // proxy, which refuses a write after sim_core.run(); a global read here,
        // after the whole script, is the one path around that lock, and until
        // 2026-09-07 it silently overwrote whatever the schema had installed. A
        // run configured through both channels at once now stops instead of
        // picking one and logging the other. Agreement costs nothing: all
        // fourteen legacy decks declare cold electrons, which is also the
        // engine's default, so nothing that runs today reaches this refusal.
        if (lua["cold_electrons_enabled"] != sol::nil) {
            const bool from_global = lua["cold_electrons_enabled"].get<bool>();
            if (from_global != parameters.cold_electrons_enabled) {
                throw std::runtime_error(fmt::format(
                    "The electron model is stated twice and differently: the global "
                    "cold_electrons_enabled says {}, while the parameter the script installed says "
                    "{}. State it once -- through state.electrons for a case built on the group "
                    "library, or through the global alone for one written against the older "
                    "library.",
                    from_global, parameters.cold_electrons_enabled));
            }
            parameters.cold_electrons_enabled = from_global;
        }

        parameters.h                   = grid.step();
        parameters.grid_size_x         = grid.size_x();
        parameters.grid_size_y         = grid.size_y();
        parameters.grid_size_z         = grid.size_z();
        parameters.total_particles_num = particles.total_size();

        // Validate after every script override and after the actual grid scales
        // are known. This also covers decks that do not use sim/lib/groups.
        parameters.resolve_particle_operator();
        parameters.validate_resistive_configuration();
        if (!parameters.is_valid()) {
            std::cerr << parameters;
            throw std::runtime_error("Invalid parameters after Lua configuration.");
        }

        // Finalize logging (applicability checks + lua_params.txt) now that
        // the ENTIRE script has run, including any pic_parameters overrides
        // a case makes after sim_core.run() returns. This guarantees the log
        // always reflects what the simulation actually uses -- see
        // opic_finalize_logging() in sim_core.lua for why this must happen
        // here rather than inside run() itself.
        //
        // Absence is tolerated here, unlike in the named hooks: the decks written
        // against the pre-groups library have no such function and log nothing,
        // which is a smaller record rather than a wrong one. A failure is not
        // tolerated, because the applicability checks it runs are what tells the
        // reader whether the case sits inside the model's range at all, and a run
        // whose only record of that is a Lua error nobody saw is worse than a run
        // that stopped.
        const Config::Parameters before_finalize = parameters;
        if (lua["opic_finalize_logging"] != sol::nil) {
            sol::protected_function finalize = lua["opic_finalize_logging"];
            auto                    finalize_result = finalize();
            if (!finalize_result.valid()) {
                sol::error err = finalize_result;
                console_write(fmt::format("Lua Runtime Error in 'opic_finalize_logging': {}\n",
                                          err.what()));
                throw_lua_callback_error("opic_finalize_logging");
            }
        }
        // A custom finalizer is Lua code too; it cannot bypass the startup
        // contract by changing a resistive setting after the earlier check.
        parameters.validate_resistive_configuration();
        if ((before_finalize.resistive_closure_kind != ResistiveClosureKind::Legacy ||
             parameters.resistive_closure_kind != ResistiveClosureKind::Legacy) &&
            (!parameters.same_resistive_configuration(before_finalize) ||
             grid.step() != before_finalize.h ||
             grid.size_x() != before_finalize.grid_size_x ||
             grid.size_y() != before_finalize.grid_size_y ||
             grid.size_z() != before_finalize.grid_size_z)) {
            throw std::runtime_error(
                "opic_finalize_logging changed the resistive configuration or grid geometry. "
                "Complete configuration before logging so the record matches the solver.");
        }
    } catch (const std::exception& e) {
        std::cerr << "\nStandard Exception: " << e.what() << std::endl;
        return false;
    } catch (...) {
        std::cerr << "\nUndefined error occurred in bind_to_lua." << std::endl;
        return false;
    }

    return true;
}
