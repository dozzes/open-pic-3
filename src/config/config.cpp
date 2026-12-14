#include "config/config.h"
#include "core/ohm_edge_adjoint.h"
#include "io/io_utilities.h"

#include <algorithm>
#include <iostream>
#include <ostream>
#include <fstream>
#include <string>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

// static
PIC::Config::Parameters PIC::Config::params = Config::Parameters();

// static
//
// Opened on first use, not by the loader. Under MPI every rank runs the whole of
// main(), so a stream constructed at static-initialization time had every rank
// truncating and appending to one file name: the ranks do not take turns, and
// what the run leaves behind is a splice of N traces with no way to tell whose
// line is whose (docs/audits/Code_Audit_2026-09-05.md, 3). Nothing writes to the log
// before MPI_Init has run and main() has put the rank in the parameters, so by
// the time this function is first called the name can carry it.
//
// Rank 0 keeps the plain name: that is the file every serial run writes and
// every analysis script reads, and a suffix there would break both for the sake
// of a mode most runs do not use.
namespace {
bool logger_append = false;
}

void PIC::Config::set_logger_append(bool append)
{
    logger_append = append;
}

std::ofstream& PIC::Config::logger()
{
    static std::ofstream out("opic_trace" + rank_suffix() + ".log",
                             logger_append ? std::ios::out | std::ios::app : std::ios::out | std::ios::trunc);
    return out;
}

// static
void PIC::Config::to_stream(std::ostream& os)
{
    os << params;
}

// static
void PIC::Config::constants_to_stream(std::ostream& os)
{
    os << "\n  Constants"
       << "\n  --------------------------------------------------------------"
       << "\n  c                      " << format_number(Constants::c())
       << "\n  e                      " << format_number(Constants::e())
       << "\n  mp                     " << format_number(Constants::mp())
       << "\n  e/mp                   " << format_number(Constants::e_mp())
       << "\n  pi                     " << format_number(Constants::pi())
       << "\n  c/4pi/e                " << format_number(Constants::c_4pi_e())
       << "\n  --------------------------------------------------------------"
       << std::endl;
}

PIC::Config::Parameters::Parameters()
{
    set_os_name();
}

const char* PIC::Config::Parameters::resolved_resistive_closure_name() const noexcept
{
    switch (resolved_resistive_closure()) {
    case ResistiveClosureKind::None: return "none";
    case ResistiveClosureKind::OhmicConstant: return "ohmic_constant";
    case ResistiveClosureKind::OhmicSpitzer: return "ohmic_spitzer";
    case ResistiveClosureKind::KappaFriction: return "kappa_friction";
    default: return "invalid";
    }
}

void PIC::Config::Parameters::validate_resistive_configuration() const
{
    auto require = [](bool condition, const std::string& message) {
        if (!condition) throw std::invalid_argument("Resistive configuration: " + message);
    };
    auto finite_nonnegative = [&](const char* name, double value) {
        require(std::isfinite(value) && value >= 0.0, std::string(name) + " must be finite and nonnegative");
    };
    require(std::isfinite(h) && h > 0.0 && std::isfinite(tau) && tau > 0.0
            && field_substeps >= 1 && std::isfinite(dens_cutoff) && dens_cutoff > 0.0,
            "h, tau and dens_cutoff must be finite and positive; field_substeps must be >= 1");
    finite_nonnegative("resistivity", resistivity);
    finite_nonnegative("hyper_resistivity", hyper_resistivity);
    finite_nonnegative("kappa_friction", kappa_friction);
    finite_nonnegative("kappa_B_ref", kappa_B_ref);
    finite_nonnegative("Spitzer_Te_ref", Spitzer_Te_ref);
    finite_nonnegative("Spitzer_eta_floor_mult", Spitzer_eta_floor_mult);
    finite_nonnegative("Spitzer_eta_ceil_mult", Spitzer_eta_ceil_mult);
    finite_nonnegative("electron_thermal_diffusivity", electron_thermal_diffusivity);
    require(std::isfinite(kappa_friction * kappa_B_ref), "kappa*B_ref overflows");
    require(Spitzer_Te_smooth_passes >= 0, "Spitzer_Te_smooth_passes must be nonnegative");
    finite_nonnegative("isothermal_Te", isothermal_Te);
    // Isothermal electrons have one Te and no energy equation: nothing for a
    // Spitzer law, a reference hold or conduction to act on.
    require(isothermal_Te == 0.0
                || (!cold_electrons_enabled && resistive_closure_kind == ResistiveClosureKind::Legacy
                    && Spitzer_Te_ref == 0.0 && electron_thermal_diffusivity == 0.0),
            "isothermal electrons need cold_electrons_enabled=false, the legacy closure, "
            "Spitzer_Te_ref=0 and electron_thermal_diffusivity=0");
    require(resistive_closure_kind == ResistiveClosureKind::Legacy
            || resistive_closure_kind == ResistiveClosureKind::None
            || resistive_closure_kind == ResistiveClosureKind::OhmicConstant
            || resistive_closure_kind == ResistiveClosureKind::OhmicSpitzer
            || resistive_closure_kind == ResistiveClosureKind::KappaFriction,
            "unknown resistive_closure_kind");
    require(resistive_stability_policy == ResistiveStabilityPolicy::CapCurrent
            || resistive_stability_policy == ResistiveStabilityPolicy::RejectOnExceed,
            "unknown resistive_stability_policy");
    const bool legacy = resistive_closure_kind == ResistiveClosureKind::Legacy;
    if (legacy) {
        require(rarefied_thermal_profile == RarefiedThermalProfile::Legacy
                && resistive_stability_policy == ResistiveStabilityPolicy::CapCurrent,
                "legacy fields cannot be mixed with a new thermal profile or stability policy");
        require((kappa_friction > 0.0) == (kappa_B_ref > 0.0),
                "legacy kappa_friction and kappa_B_ref must both be positive or both zero");
    } else {
        if (cold_electrons_enabled) {
            require(rarefied_thermal_profile == RarefiedThermalProfile::Cold,
                    "cold electrons require the cold thermal profile");
            require(electron_thermal_diffusivity == 0.0, "cold electrons cannot conduct heat (chi must be zero)");
        } else {
            require(rarefied_thermal_profile == RarefiedThermalProfile::ReferenceHold
                    || rarefied_thermal_profile == RarefiedThermalProfile::NoReferenceHold,
                    "thermal electrons require an explicit supported rarefied thermal profile");
            require((rarefied_thermal_profile == RarefiedThermalProfile::ReferenceHold) == (Spitzer_Te_ref > 0.0),
                    "reference_hold requires positive temperature; no_reference_hold requires zero hold temperature");
        }
        if (resistive_closure_kind == ResistiveClosureKind::OhmicSpitzer) {
            require(!cold_electrons_enabled && rarefied_thermal_profile == RarefiedThermalProfile::ReferenceHold,
                    "Spitzer requires thermal electrons and reference_hold");
            require(Spitzer_eta_floor_mult <= Spitzer_eta_ceil_mult,
                    "Spitzer lower bound exceeds its declared upper bound");
            require(resistivity == 0.0 || spitzer_eta_floor() < spitzer_eta_ceil(),
                    "active Spitzer bounds collapse to a constant; change bounds or explicitly choose a supported constant closure");
        } else {
            require(Spitzer_eta_floor_mult == 1e-3 && Spitzer_eta_ceil_mult == 2.5
                    && Spitzer_Te_smooth_passes == 0,
                    "Spitzer multipliers and temperature smoothing are not parameters of this closure");
        }
        if (resistive_closure_kind == ResistiveClosureKind::OhmicConstant && !cold_electrons_enabled)
            require(rarefied_thermal_profile == RarefiedThermalProfile::NoReferenceHold,
                    "thermal Constant currently supports only no_reference_hold");
        if (resistive_closure_kind == ResistiveClosureKind::KappaFriction) {
            require(resistivity == 0.0, "KappaFriction replaces ordinary eta; resistivity must be zero");
            require(kappa_friction == 0.0 || kappa_B_ref > 0.0, "active KappaFriction requires positive B_ref");
        } else {
            require(kappa_friction == 0.0 && kappa_B_ref == 0.0 && !kappa_vacuum_gate,
                    "kappa coefficient, reference field or gate supplied outside KappaFriction");
        }
        if (resistive_closure_kind == ResistiveClosureKind::None) {
            require(resistivity == 0.0, "None requires resistivity=0");
            require(resistive_stability_policy == ResistiveStabilityPolicy::CapCurrent,
                    "None has no nonzero eta to test against a stability ceiling");
        }
        if (hyper_resistivity > 0.0) {
            const double d4 = hyper_resistivity * Constants::c() * Constants::c() * tau
                / (4.0 * Constants::pi() * h * h * h * h);
            require(std::isfinite(d4) && d4 <= 1.0 / 72.0,
                    "hyper correction exceeds d4 <= 1/72 using the ION step (subcycling does not reduce its step)");
        }
    }
    const double cap = resistive_stability_ceiling();
    require(std::isfinite(cap) && cap > 0.0, "derived eta stability ceiling must be finite and positive");
    if (resistivity > 0.0 && !kappa_closure()) {
        require(std::isfinite(spitzer_eta_floor()) && std::isfinite(resistivity * Spitzer_eta_ceil_mult),
                "derived resistivity bounds overflow");
    }
    require(expected_electrons.empty() || expected_electrons == "cold" || expected_electrons == "thermal"
                || expected_electrons == "isothermal",
            "case_contract.electrons must be cold, thermal or isothermal");
    require(expected_electrons.empty() || expected_electrons == electron_model_name(),
            "case_contract.electrons disagrees with the resolved electron model");
    require(expected_resistive_closure.empty() || expected_resistive_closure == resolved_resistive_closure_name(),
            "case_contract.resistive_closure disagrees with resolved family " + std::string(resolved_resistive_closure_name()));
    require(expected_hypercorrection.empty() || expected_hypercorrection == "on" || expected_hypercorrection == "off",
            "case_contract.hypercorrection must be on or off");
    require(expected_hypercorrection.empty() || expected_hypercorrection == (hyper_resistivity > 0.0 ? "on" : "off"),
            "case_contract.hypercorrection disagrees with hyper_resistivity (check inherited settings)");
}

bool PIC::Config::Parameters::same_resistive_configuration(const Parameters& o) const noexcept
{
    return std::tie(resistive_closure_kind, rarefied_thermal_profile, resistive_stability_policy,
                    cold_electrons_enabled, isothermal_Te, resistivity, kappa_friction, kappa_B_ref, kappa_vacuum_gate,
                    Spitzer_Te_ref, Spitzer_eta_floor_mult, Spitzer_eta_ceil_mult, Spitzer_Te_smooth_passes,
                    electron_thermal_diffusivity, hyper_resistivity, h, tau, field_substeps, dens_cutoff,
                    grid_threshold, freeze_empty_cell_field, magnetic_field_alg, field_time_integrator,
                    isotropic_curl_enabled, isotropic_curl_weight, curl_grid_filter_strength,
                    curl_grid_filter_passes, curl_grid_filter_sites, curl_grid_filter_compensated,
                    ohm_face_B_isotropic_enabled, use_filtering, ohm_law,
                    ohm_experimental_interpolation_order, ohm_experimental_density_split, ohm_pair_axial_isotropy,
                    ohm_experimental_spectral_correction, ohm_experimental_compatible_curl,
                    ohm_spectral_periodic_axes, expected_electrons,
                    expected_resistive_closure, expected_hypercorrection)
        == std::tie(o.resistive_closure_kind, o.rarefied_thermal_profile, o.resistive_stability_policy,
                    o.cold_electrons_enabled, o.isothermal_Te, o.resistivity, o.kappa_friction, o.kappa_B_ref, o.kappa_vacuum_gate,
                    o.Spitzer_Te_ref, o.Spitzer_eta_floor_mult, o.Spitzer_eta_ceil_mult, o.Spitzer_Te_smooth_passes,
                    o.electron_thermal_diffusivity, o.hyper_resistivity, o.h, o.tau, o.field_substeps, o.dens_cutoff,
                    o.grid_threshold, o.freeze_empty_cell_field, o.magnetic_field_alg, o.field_time_integrator,
                    o.isotropic_curl_enabled, o.isotropic_curl_weight, o.curl_grid_filter_strength,
                    o.curl_grid_filter_passes, o.curl_grid_filter_sites, o.curl_grid_filter_compensated,
                    o.ohm_face_B_isotropic_enabled, o.use_filtering, o.ohm_law,
                    o.ohm_experimental_interpolation_order, o.ohm_experimental_density_split, o.ohm_pair_axial_isotropy,
                    o.ohm_experimental_spectral_correction, o.ohm_experimental_compatible_curl,
                    o.ohm_spectral_periodic_axes, o.expected_electrons,
                    o.expected_resistive_closure, o.expected_hypercorrection);
}

std::string PIC::Config::Parameters::resistive_configuration_summary() const
{
    // Numbers as the rest of the parameter dump writes them (format_number): the
    // summary is read on the console and in opic_config.txt, and every value in
    // it follows from parameters lua_params.txt keeps at full precision.
    std::ostringstream out;
    out << "resistive_config_version = " << (resistive_closure_kind == ResistiveClosureKind::Legacy ? "legacy" : "1")
        << "\nresistive_closure = " << resolved_resistive_closure_name()
        << "\neta_active = " << (kappa_closure() ? kappa_mode() : resistivity > 0.0)
        << "\neta_ref_s = " << format_number(resistivity)
        << "\nkappa = " << format_number(kappa_friction) << "\nkappa_B_ref_G = " << format_number(kappa_B_ref)
        << "\nkappa_gate = " << (kappa_vacuum_gate ? "near_floor" : "off")
        << "\neta_stability_policy = " << (resistive_stability_policy == ResistiveStabilityPolicy::CapCurrent ? "cap_current" : "reject_on_exceed")
        << "\neta_stability_ceiling_s = " << format_number(resistive_stability_ceiling())
        << "\nion_friction = " << (kappa_mode() ? "kappa_implicit_after_push"
                                    : ohmic_bulk_reaction() ? "ohmic_bulk_reciprocal_in_push" : "off")
        << "\nelectron_model = " << electron_model_name()
        << "\nisothermal_Te_K = " << format_number(isothermal_Te)
        << "\njoule_policy = " << (electron_energy_evolves() ? "thermal_deposit_with_skipped_heat_ledger" : "work_ledger_without_electron_heat")
        << "\nrarefied_thermal_profile = " << (!electron_energy_evolves() ? electron_model_name() : hold_rarefied_temperature() ? "reference_hold" : "no_reference_hold")
        << "\nreference_hold_temperature_K = " << format_number(hold_rarefied_temperature() ? Spitzer_Te_ref : 0.0)
        << "\nhold_before_eta = " << (hold_rarefied_temperature() && !kappa_closure())
        << "\nhold_after_density = " << hold_rarefied_temperature()
        << "\nthermal_diffusivity_cm2_s = " << format_number(electron_thermal_diffusivity)
        << "\nhyper_resistivity_s_cm2 = " << format_number(hyper_resistivity)
        << "\nhyper_update = once_per_ion_step; energy_destination=magnetic_change_ledger"
        << "\ncase_contract = " << (expected_electrons.empty() && expected_resistive_closure.empty()
                                  && expected_hypercorrection.empty() ? "absent" : "checked")
        << '\n';
    return out.str();
}

bool PIC::Config::Parameters::is_valid() const
{
    try {
        validate_resistive_configuration();
    } catch (const std::invalid_argument& error) {
        std::cerr << "\nERROR: " << error.what() << '\n';
        return false;
    }
    // Every positivity requirement of the configuration is stated here and
    // nowhere else. There used to be a second place -- eight static setters,
    // each throwing on a value that was not strictly positive -- and no
    // configuration ever passed through them: the Lua binding exposes the fields
    // of this structure themselves, so a deck assigns the number and the setter
    // is never entered. They are gone rather than kept as an unused API, because
    // a check that cannot be reached still reads like the place a reader would go
    // to change the rule (docs/audits/Code_Audit_2026-09-05.md, 3).
    //
    // Zero is not admissible for any of them: the step, the cell size and the six
    // normalization scales are divided by, so a zero produces an infinity in the
    // first derived quantity that uses it and a run full of values that are not
    // numbers, rather than an error.
    //
    // Both thresholds need a positive floor, not just the plain one. The
    // Alfven-speed floor is zero wherever the field is zero, so it cannot be a
    // floor on its own; the declared cutoff is its lower bound, and a run that
    // leaves the cutoff at its default of zero has no floor in that mode at all
    // (docs/audits/Code_Audit_2026-09-05.md, 2.3).
    const bool is_density_threshold_valid = dens_cutoff > 0.0;

    bool valid = (h > 0.0 && tau > 0.0 && is_density_threshold_valid && time_steps > 0 && save_time_steps > 0
                  && grid_size_x > 0 && grid_size_y > 0 && grid_size_z > 0 && L_scale > 0.0 && T_scale > 0.0 && U_scale > 0.0
                  && N_scale > 0.0 && E_scale > 0.0 && B_scale > 0.0);

    // The dissipative coefficients, checked here rather than in their setters
    // because the setters are not the way a case sets them: the Lua binding
    // exposes the fields themselves, so a deck writes the number straight into
    // the structure and any guard standing in a setter is never reached
    // (docs/audits/Code_Audit_2026-09-05.md, 3). This function is the one gate every
    // configuration passes, whichever route it arrived by.
    //
    // Each of these scales a term that takes energy out of the run, and each
    // enters its operator as a plain multiplier, so a negative value does not
    // weaken the term -- it reverses it, and the reversal grows fastest at the
    // scale the term exists to damp. A negative resistivity or friction makes the
    // Ohmic electric field a source; a negative hyper-resistivity amplifies the
    // cell-scale corrugation its fourth-order damping is there to remove; a
    // negative diffusivity is the backward heat equation, which has no solution
    // to march towards; a negative reference temperature raises a negative number
    // to a fractional power and yields a resistivity that is not a number at all.
    // None of it announces itself: the run simply grows until the Courant
    // condition stops it, hours later. Zero stays legal throughout -- it is how a
    // case switches each of them off.
    const auto check_not_negative = [&valid](const char* name, double val) {
        if (val >= 0.0)
            return;
        std::cerr << "\nERROR: " << name << "=" << val << " is negative.\n"
                  << "       Zero is how this quantity is switched off; below zero it has no\n"
                  << "       meaning, and the term it scales runs reversed rather than absent.\n\n";
        valid = false;
    };

    check_not_negative("resistivity", resistivity);
    check_not_negative("hyper_resistivity", hyper_resistivity);
    check_not_negative("electron_thermal_diffusivity", electron_thermal_diffusivity);
    check_not_negative("kappa_friction", kappa_friction);
    check_not_negative("kappa_B_ref", kappa_B_ref);
    check_not_negative("Spitzer_Te_ref", Spitzer_Te_ref);
    check_not_negative("Spitzer_eta_floor_mult", Spitzer_eta_floor_mult);
    check_not_negative("Spitzer_eta_ceil_mult", Spitzer_eta_ceil_mult);

    // The kappa closure engages on the product of the two numbers above, so one
    // of them alone engages nothing: a case that states the friction and leaves
    // the reference field at zero runs the Spitzer model it meant to replace,
    // with the friction printed in its own parameter log. The deck library pairs
    // them itself (groups/sim_core.lua sends the ambient field alongside), and
    // this catches the route that goes around it.
    if (resistive_closure_kind == ResistiveClosureKind::Legacy
        && (kappa_friction > 0.0) != (kappa_B_ref > 0.0)) {
        std::cerr << "\nERROR: kappa_friction=" << kappa_friction << " and kappa_B_ref=" << kappa_B_ref
                  << " disagree.\n"
                  << "       The kappa closure is the product of the two, so it engages only when\n"
                  << "       both are positive, and one of them alone leaves the Spitzer model\n"
                  << "       running while the log names a friction. Set both, or neither.\n\n";
        valid = false;
    }

    // Parameter conflict diagnostics (warnings, not errors).
    if (Spitzer_eta_floor_mult != 1e-3 && cold_electrons_enabled) {
        std::cerr << "\nWARNING: Spitzer_eta_floor_mult=" << Spitzer_eta_floor_mult
                  << " is set, but cold_electrons_enabled=true.\n"
                  << "         It is IGNORED. With cold electrons eta is exactly the declared\n"
                  << "         resistivity (capped only by explicit-scheme stability), so the\n"
                  << "         Spitzer floor and ceiling do not apply. Remove the line, or set\n"
                  << "         cold_electrons_enabled=false if the thermal closure was meant.\n\n";
    }

    if (Spitzer_eta_ceil_mult != 2.5 && cold_electrons_enabled) {
        std::cerr << "\nWARNING: Spitzer_eta_ceil_mult=" << Spitzer_eta_ceil_mult
                  << " is set, but cold_electrons_enabled=true.\n"
                  << "         It is IGNORED, for the same reason as the floor above: with cold\n"
                  << "         electrons eta is exactly the declared resistivity, capped only by\n"
                  << "         explicit-scheme stability. Remove the line, or set\n"
                  << "         cold_electrons_enabled=false if the thermal closure was meant.\n\n";
    }

    // The kappa closure is not a variant of the Spitzer law but its
    // replacement: eta follows the local density alone, and the floor and the
    // ceiling -- multiples of the declared resistivity -- belong to a law that
    // is not evaluated at all in this mode. Without this line a case's own
    // bounds are printed in the parameter log of a run that never applied them.
    if (kappa_mode() && (Spitzer_eta_floor_mult != 1e-3 || Spitzer_eta_ceil_mult != 2.5)) {
        std::cerr << "\nWARNING: a Spitzer floor or ceiling is set (floor_mult=" << Spitzer_eta_floor_mult
                  << ", ceil_mult=" << Spitzer_eta_ceil_mult << "), but kappa_friction=" << kappa_friction
                  << " is on.\n"
                  << "         Both are IGNORED. The kappa closure replaces the eta(Te) law\n"
                  << "         rather than joining it: eta is kappa*B_ref/(c*e*ne) per cell, and\n"
                  << "         the only bound left on it is the explicit-scheme stability wall.\n"
                  << "         Remove the two multipliers, or switch the friction off.\n\n";
    }

    // The smoothing acts on the electron temperature that the eta(Te) law
    // reads. Cold electrons hold that temperature at zero for the whole run and
    // the kappa closure never consults it, so in either case the passes are
    // performed on nothing and a scan over them repeats one point under
    // several names.
    if (Spitzer_Te_smooth_passes > 0 && (cold_electrons_enabled || kappa_mode())) {
        std::cerr << "\nWARNING: Spitzer_Te_smooth_passes=" << Spitzer_Te_smooth_passes << " is set, but "
                  << (cold_electrons_enabled ? "cold_electrons_enabled=true" : "the kappa closure is on") << ".\n"
                  << "         It is IGNORED. The passes smooth the temperature the eta(Te) law\n"
                  << "         reads, and that law is not evaluated here: eta is the declared\n"
                  << "         resistivity with cold electrons, and a function of density in the\n"
                  << "         kappa mode.\n\n";
    }

    // The gate is where the kappa friction is allowed to act. With the friction
    // off there is nothing for it to confine, and the flag would stand in the
    // log as a configured experiment that changed nothing.
    if (kappa_vacuum_gate && !kappa_mode()) {
        std::cerr << "\nWARNING: kappa_vacuum_gate is set, but the kappa closure is off"
                  << " (kappa_friction=" << kappa_friction << ", kappa_B_ref=" << kappa_B_ref << ").\n"
                  << "         It is IGNORED: the gate withholds a closure that is not running.\n\n";
    }

    // The two clamps are applied floor first, ceiling second, so a floor at or
    // above the ceiling sends every cell to the ceiling and eta comes out
    // uniform: a case named after a raised floor then measures a constant
    // resistivity at the stability wall. Two cases of the remedy survey sat in
    // the wrong column of the tables for months, because until the config dump
    // gained its resolved-resistivity block nothing said so at all -- and that
    // block is read after the fact, while this is read before the run.
    const bool spitzer_law_runs = eta_temperature_scaling();

    if (spitzer_law_runs && spitzer_eta_floor() >= spitzer_eta_ceil()) {
        std::cerr << "\nWARNING: the eta floor (" << spitzer_eta_floor() << ") stands at or above the ceiling ("
                  << spitzer_eta_ceil() << ").\n"
                  << "         The floor is applied first, so every cell then clamps to the\n"
                  << "         ceiling: eta is UNIFORM and the run measures a constant\n"
                  << "         resistivity, whatever the case is named. Lower the floor\n"
                  << "         multiplier, or declare the constant-eta run as one.\n\n";
    }

    // The ceiling is the smaller of the declared multiple and the stability
    // wall, and that wall is written against the field step. So a raised
    // multiple can change nothing at all, and what would move the ceiling is
    // the step rather than any resistivity setting.
    if (spitzer_law_runs && resistive_stability_policy == ResistiveStabilityPolicy::CapCurrent
        && Spitzer_eta_ceil_mult != 2.5
        && resistivity * Spitzer_eta_ceil_mult > resistive_stability_ceiling()) {
        std::cerr << "\nWARNING: Spitzer_eta_ceil_mult=" << Spitzer_eta_ceil_mult << " asks for a ceiling of "
                  << resistivity * Spitzer_eta_ceil_mult << ",\n"
                  << "         above the stability wall " << resistive_stability_ceiling()
                  << ", which is the one that binds.\n"
                  << "         Raising the multiplier alone changes nothing. The wall moves with\n"
                  << "         the field step: a smaller tau, or more field_substeps, is what\n"
                  << "         lets a higher ceiling take effect.\n\n";
    }

    if (field_time_integrator != FieldTimeIntegrator::MidpointPredictorCorrector
        && field_time_integrator != FieldTimeIntegrator::SSPRK3) {
        std::cerr << "\nERROR: field_time_integrator is not a supported integrator.\n";
        valid = false;
    }

    // Subcycling divides the step the field is advanced with; a count below one
    // would multiply it instead, and zero would divide by zero in tau_field().
    if (field_substeps < 1) {
        std::cerr << "\nERROR: field_substeps=" << field_substeps << " is below 1.\n"
                  << "       The field is advanced field_substeps times per ion step, so 1\n"
                  << "       is the un-subcycled scheme and there is nothing below it.\n\n";
        valid = false;
    }

    // Each substep of the spectral solver is a full-box FFT pair per component,
    // so subcycling multiplies the cost of the most expensive part of the step.
    // Not refused -- the scheme is sound either way -- but a case should not
    // meet that bill by accident.
    if (field_substeps > 1 && magnetic_field_alg == MagneticFieldAlg::PSTD) {
        std::cerr << "\nWARNING: field_substeps=" << field_substeps
                  << " with the PSTD solver.\n"
                  << "         Every substep transforms the whole box, so the field advance\n"
                  << "         costs " << field_substeps << " times what it does un-subcycled.\n"
                  << "         FDTD subcycles for the price of grid loops.\n\n";
    }

    // No resolution warning here, and there cannot be one. Until 2026-09-08 this
    // place compared h against three times L_scale and printed the ratio as
    // "h/d_i" -- but L_scale is whatever the case chose to normalize its output
    // lengths by, and the two deck libraries chose differently: the group library
    // sends the background ion inertial length (groups/sim_core.lua), the
    // verification library sends the cell size itself
    // (04_VERIFICATION/lib/verification_common.lua). For every case built on the
    // second one -- the whole KI-1 series among them -- the ratio was identically
    // one and the condition h > 3h could not hold, so the warning was unreachable
    // however coarse the mesh (docs/audits/Code_Audit_2026-09-05.md, 3).
    //
    // The engine has no ion inertial length of its own: it would need the
    // background density and the ion mass, and both reach it as numbers whose
    // meaning is likewise the deck's to assign. So the check belongs where those
    // quantities are known by name, and there it already is -- the first
    // applicability check of groups/applicability.lua weighs h against the
    // background c/omega_pi and says which of the three regimes the case is in.

    if (!isotropic_curl_enabled && isotropic_curl_weight != 1.0 / 24.0) {
        std::cerr << "\nWARNING: isotropic_curl_weight=" << isotropic_curl_weight
                  << " is set, but isotropic_curl_enabled=false.\n"
                  << "         The plain 2-point Yee curl is used and the weight is ignored,\n"
                  << "         so a g scan would silently compute the same point twice.\n"
                  << "         Set isotropic_curl_enabled=true; g=0 is this flag off.\n\n";
    }

    // Two ways of blunting the curl at the grid scale, and they are not the
    // same operator: the isotropic curl smooths each difference ACROSS its own
    // axis, the grid filter smooths the field ALONG every axis. Composing them
    // is meaningful but is not implemented, and running one while a case asked
    // for both would put the log at odds with what was computed. Refused rather
    // than silently resolved.
    if (isotropic_curl_enabled && curl_grid_filter_active()) {
        std::cerr << "\nERROR: isotropic_curl_enabled=true together with curl_grid_filter_strength="
                  << curl_grid_filter_strength << ".\n"
                  << "       The two curl modifications cannot be combined. Choose one:\n"
                  << "       isotropic_curl_enabled smooths each difference across its own axis\n"
                  << "       (transverse anisotropy), curl_grid_filter_strength smooths the field\n"
                  << "       along every axis (blindness to cell-scale structure).\n\n";
        valid = false;
    }

    // The spectral solver has no such stencil to reshape: it differentiates with
    // the exact wavenumber, and the transverse smoothing the isotropic curl
    // applies to each difference has no counterpart there. The flag would be
    // read from the deck, printed in the parameter log and then ignored by the
    // operator that ran -- the same gap the refusal above exists to close. The
    // grid filter is a different matter and is honoured: it is a product in
    // Fourier space, and the PSTD branch multiplies by its symbol.
    if (isotropic_curl_enabled && magnetic_field_alg == MagneticFieldAlg::PSTD) {
        std::cerr << "\nERROR: isotropic_curl_enabled=true together with the PSTD solver.\n"
                  << "       The isotropic curl is a modification of the finite-difference\n"
                  << "       stencil, and the spectral curl has no stencil to modify, so the\n"
                  << "       run would report a correction it did not make. Choose one:\n"
                  << "       magnetic_field_alg = FDTD to get the correction, or leave\n"
                  << "       isotropic_curl_enabled at false -- the spectral curl carries no\n"
                  << "       grid anisotropy of its own for it to cancel.\n\n";
        valid = false;
    }

    // Above 1 the response 1 - s*sin^2(k*h/2) turns negative at the grid scale:
    // the cell-scale part of the field would reach the difference with its sign
    // flipped instead of removed, which is a different experiment than the one
    // such a value would be set to run.
    if (curl_grid_filter_strength < 0.0 || curl_grid_filter_strength > 1.0) {
        std::cerr << "\nERROR: curl_grid_filter_strength=" << curl_grid_filter_strength
                  << " is outside [0, 1].\n"
                  << "       0 is the plain Yee curl, 1 makes the curl exactly blind to a\n"
                  << "       corrugation of period 2h. Outside that range the grid-scale\n"
                  << "       response changes sign rather than shrinking.\n\n";
        valid = false;
    }

    if (curl_grid_filter_strength != 0.0 && curl_grid_filter_passes <= 0) {
        std::cerr << "\nERROR: curl_grid_filter_strength=" << curl_grid_filter_strength
                  << " is set, but curl_grid_filter_passes=" << curl_grid_filter_passes << ".\n"
                  << "       Zero passes is the plain Yee curl, so the strength would have no\n"
                  << "       effect at all. Set passes to 1 or more, or leave the strength at 0.\n\n";
        valid = false;
    }

    // A site selector with the filter off would read as a configured experiment
    // in the log while the solver ran the plain Yee curl in every curl.
    if (!curl_grid_filter_active() && curl_grid_filter_sites != CurlFilterSites::All) {
        std::cerr << "\nERROR: curl_grid_filter_sites is set to a single curl, but the filter is\n"
                  << "       off (strength=" << curl_grid_filter_strength
                  << ", passes=" << curl_grid_filter_passes << ").\n"
                  << "       Selecting a site for an operator that is not running would put the\n"
                  << "       log at odds with what was computed. Set a non-zero strength, or\n"
                  << "       leave the sites at All.\n\n";
        valid = false;
    }

    // Same reasoning for the compensation sweep: it is a property of a pass,
    // and with no pass running it would be logged as a shaping of the operator
    // that never happened.
    if (!curl_grid_filter_active() && curl_grid_filter_compensated) {
        std::cerr << "\nERROR: curl_grid_filter_compensated is set, but the filter is off\n"
                  << "       (strength=" << curl_grid_filter_strength
                  << ", passes=" << curl_grid_filter_passes << ").\n"
                  << "       Compensation shapes a smoothing pass; with no pass there is\n"
                  << "       nothing to shape. Set a non-zero strength, or clear the flag.\n\n";
        valid = false;
    }

    if (curl_grid_filter_strength == 0.0 && curl_grid_filter_passes != 1) {
        std::cerr << "\nWARNING: curl_grid_filter_passes=" << curl_grid_filter_passes
                  << " is set, but curl_grid_filter_strength=0.\n"
                  << "         The plain 2-point Yee curl is used and the pass count is ignored,\n"
                  << "         so a scan over passes would silently compute the same point twice.\n\n";
    }

    // A dump walks the interior only, so a slice named outside it holds nothing
    // and the run writes a file of one header line per save step. That is worth
    // refusing rather than warning about: the case asked for the one slice it
    // means to read back, and the mistake is otherwise found hours later in an
    // empty plot.
    const auto check_plain_index = [&valid](const char* axis, bool enabled, int index, index_t size) {
        if (!enabled || index < 0)
            return;
        if (index >= 1 && index <= (int)size - 2)
            return;
        std::cerr << "\nERROR: save_grid_" << axis << "_plain_index=" << index << " is outside [1, " << (size - 2)
                  << "].\n"
                  << "       A grid dump covers the interior nodes only, so this slice would be\n"
                  << "       written as a file holding nothing but its header. The outermost\n"
                  << "       layer is the boundary copy, not plasma; name a slice inside it.\n\n";
        valid = false;
    };

    check_plain_index("x", save_grid_x_plains, save_grid_x_plain_index, grid_size_x);
    check_plain_index("y", save_grid_y_plains, save_grid_y_plain_index, grid_size_y);
    check_plain_index("z", save_grid_z_plains, save_grid_z_plain_index, grid_size_z);

    // The turned background planes are cut where the z planes are, and are
    // complete only within observer_turn_full_radius() of the axis. A source
    // filter widens what a node reads by its own stencil, which that radius
    // does not allow for, so a filtered run would write a rim that mixes in
    // particles never turned.
    if (save_observer_turns) {
        const char* why = !save_grid_z_plains ? "the z planes, where the turned planes are cut, are not written"
                          : use_filtering     ? "the source filter widens what a node reads beyond the turned disk"
                          : !(observer_turn_full_radius() > 0.0)
                              ? "the axis leaves no disk inside the box that the turned particles fill"
                              : nullptr;
        if (why) {
            std::cerr << "\nERROR: save_observer_turns: " << why << " (axis " << observer_turn_axis_x << ", "
                      << observer_turn_axis_y << " cm).\n\n";
            valid = false;
        }
    }

    try {
        PIC::validate_ohm_edge_adjoint_parameters(*this);
    } catch (const std::invalid_argument& error) {
        std::cerr << "\nERROR: " << error.what() << '\n';
        valid = false;
    }
    return valid;
}

// One cell short of the nearest side face, so no turned particle leaves the box.
double PIC::Config::Parameters::observer_turn_kept_radius() const noexcept
{
    const double to_x = std::min(observer_turn_axis_x, (grid_size_x - 1) * h - observer_turn_axis_x);
    const double to_y = std::min(observer_turn_axis_y, (grid_size_y - 1) * h - observer_turn_axis_y);
    return std::min(to_x, to_y) - h;
}

// A written node reads particles at most 2h away along each axis: 1.5h through
// the widest deposit (TSC) and 0.5h through the gather to the node.
double PIC::Config::Parameters::observer_turn_full_radius() const noexcept
{
    return observer_turn_kept_radius() - 2.0 * std::sqrt(2.0) * h;
}

bool PIC::Config::is_on_save_step()
{
    return ((current_time_step() % save_time_steps() == 0) || (current_time_step() == time_steps()));
}

bool PIC::Config::is_on_filter_step()
{
    // Every tenth step, and never the initial state: step 0 is what the deck
    // declared, and smoothing it would mean the run does not start from the
    // configuration its own log reports. The period is a literal here for the
    // same reason it was a literal at the one call site it used to have -- it
    // has never been a parameter -- but it is a literal in one place now.
    return use_filtering() && current_time_step() > 0 && current_time_step() % 10 == 0;
}

void PIC::Config::set_os_name()
{
#ifdef _WIN64
    params.os_name = "Windows 64-bit";
#elif _WIN32
    params.os_name = "Windows 32-bit";
#elif __unix || __unix__
    params.os_name = "Unix";
#elif __APPLE__ || __MACH__
    params.os_name = "Mac OSX";
#elif __linux__
    params.os_name = "Linux";
#elif __FreeBSD__
    params.os_name = "FreeBSD";
#else
    params.os_name = "Unknown";
#endif
}

namespace PIC {

std::ostream& operator<<(std::ostream& os, const Config::Parameters& params)
{
    // Knobs of the thermal closure that the cold one never reads: the eta(Te)
    // law does not run, so its reference, its smoothing and its floor are not
    // consulted, and the heat solver returns on the flag before it looks at
    // chi. Printed with the mark rather than hidden, because a case that set
    // one of them meant something by it and needs to see that it did not take.
    // Grid dumps write Te in kelvin; a cold reference does not scale that column.
    const char* const unread   = params.cold_electrons_enabled ? "   [cold: not read]" : "";
    // The kappa closure reads neither bound either: they are multiples of the
    // declared resistivity, and that law is replaced here rather than bounded.
    const char* const unclamped_mult = params.kappa_closure() ? "   [kappa mode: not read]" : unread;
    const char* const dump_ref = params.cold_electrons_enabled ? "   [cold: not read]" : "";

    // The same three quantities update_Spitzer_coefficients forms. The block
    // below has to predict what that function will do, since the dump runs
    // before it ever does -- and it predicts it by calling the same members the
    // closure calls, rather than by restating the formulas. The restatement is
    // what used to stand here, and it kept the ion step after subcycling gave
    // the closure the field step: the wall printed field_substeps times too
    // low, and it is a wall a case would size a resistive remedy against.
    const double eta_stab   = params.resistive_stability_ceiling();
    const double eta_floor  = params.spitzer_eta_floor();
    const double eta_ceil   = params.spitzer_eta_ceil();
    const bool   kappa_mode = params.kappa_closure();

    os << "\n  Runtime configuration"
       << "\n  --------------------------------------------------------------"
       << "\n  script                 " << params.cfg_script_name
       << "\n  grid                   " << params.grid_size_x << " x " << params.grid_size_y << " x " << params.grid_size_z
       << "\n  h                      " << format_number(params.h)
       << "\n  tau                    " << format_number(params.tau)
       << "\n  time steps             " << params.time_steps
       << "\n  save interval          " << params.save_time_steps
       << "\n  total particles        " << params.total_particles_num
       << "\n  density cutoff         " << format_number(params.dens_cutoff)
       << "\n  process                " << params.process_rank << " / " << params.process_num
       << "\n  OS                     " << params.os_name << std::boolalpha
       << "\n\n  Diagnostics"
       << "\n  save particles         " << params.save_particle_diagnostics
       << "\n  save all particles     " << params.save_all_particles
       << "\n  save whole grid        " << params.save_whole_grid
       << "\n  save X planes          " << params.save_grid_x_plains
       << "\n  save Y planes          " << params.save_grid_y_plains
       << "\n  save Z planes          " << params.save_grid_z_plains
       << "\n  raw grid debug         " << params.save_raw_grid_debug
       << "\n\n  Scales"
       << "\n  L_scale                " << format_number(params.L_scale)
       << "\n  T_scale                " << format_number(params.T_scale)
       << "\n  U_scale                " << format_number(params.U_scale)
       << "\n  N_scale                " << format_number(params.N_scale)
       << "\n  E_scale                " << format_number(params.E_scale)
       << "\n  B_scale                " << format_number(params.B_scale)
       << "\n\n  Numerics"
       << "\n  particle pusher        "
       << (params.particle_push_alg == ParticlePushAlg::Direct  ? "Direct"
           : params.particle_push_alg == ParticlePushAlg::Boris ? "Boris"
                                                                : "Undefined")
       << "\n  scatter                "
       << (params.scatter_alg == ScatterAlg::Standard    ? "Standard"
           : params.scatter_alg == ScatterAlg::Zigzag    ? "Zigzag"
           : params.scatter_alg == ScatterAlg::Esirkepov ? "Esirkepov"
           : params.scatter_alg == ScatterAlg::NGP       ? "NGP"
           : params.scatter_alg == ScatterAlg::CompatibleQuadratic ? "CompatibleQuadratic"
           : params.scatter_alg == ScatterAlg::TSC       ? "TSC"
                                                         : "Undefined")
       << "\n  grid threshold         "
       << (params.grid_threshold == GridThreshold::Min_Density ? "Min_Density"
           : params.grid_threshold == GridThreshold::Local_CFL ? "Local_CFL"
                                                               : "Undefined")
       << "\n  CFL severity           "
       << (params.CFL_severity == CFLSeverity::Ignore   ? "Ignore"
           : params.CFL_severity == CFLSeverity::Absorb ? "Absorb"
           : params.CFL_severity == CFLSeverity::Stop   ? "Stop"
                                                        : "Undefined")
       << "\n  magnetic solver        "
       << (params.magnetic_field_alg == MagneticFieldAlg::FDTD   ? "FDTD"
           : params.magnetic_field_alg == MagneticFieldAlg::PSTD ? "PSTD"
                                                                 : "Undefined")
       << "\n  field time integrator  "
       << (params.field_time_integrator == FieldTimeIntegrator::MidpointPredictorCorrector
               ? "MidpointPredictorCorrector"
               : params.field_time_integrator == FieldTimeIntegrator::SSPRK3 ? "SSPRK3" : "Undefined")
       // Where a frame's particles, moments and density stand, then where its B
       // and E stand; tools/dat_io.py reads the levels from these lines. A run
       // with neither was made before the ion push field was time-centred, and
       // its whole frame stands at (step - 1/2)*tau. A run with the first line
       // only has particles at step*tau and fields at (step - 1/2)*tau, E being
       // the field the push saw. A run with both has the whole frame at step*tau.
       << "\n  frame particle time    step*tau"
       << "\n  frame field time       step*tau"
       << "\n  native div B diag      " << params.save_divb_diagnostics
       << "\n  energy budget diag     " << params.save_energy_budget
       << "\n  observer turns diag    " << params.save_observer_turns
       << "\n  observer turn axis     " << format_number(params.observer_turn_axis_x) << ", "
       << format_number(params.observer_turn_axis_y) << (params.save_observer_turns ? "" : "   [off: not read]")
       << "\n  field substeps         " << params.field_substeps
       // The step the field advance is held stable against. It equals tau when
       // nothing is subcycled, and it is this number -- not tau -- that the
       // whistler CFL and the explicit resistive diffusion are weighed against.
       << "\n  field step             " << format_number(params.tau_field())
       << "\n  random seed            " << params.random_seed
       << "\n  isotropic curl         " << params.isotropic_curl_enabled
       // The weight that actually acts, not the one that was stored: with the
       // flag off the solver runs the plain Yee curl, which is g = 0.
       << "\n  isotropic curl g       "
       << format_number(params.isotropic_curl_enabled ? params.isotropic_curl_weight : 0.0)
       << "\n  Ohm face B isotropic   " << params.ohm_face_B_isotropic_enabled
       << "\n  Ohm law                "
       << (params.ohm_law == OhmLaw::Standard    ? "Standard"
           : params.ohm_law == OhmLaw::AdjointA2 ? "AdjointA2"
           : params.ohm_law == OhmLaw::Pair      ? "Pair"
                                                 : "Undefined")
       << "\n  Ohm exp. interp order  " << params.ohm_experimental_interpolation_order
       << "\n  Ohm exp. density split " << params.ohm_experimental_density_split
       << "\n  Ohm pair axial isotropy " << params.ohm_pair_axial_isotropy
       << "\n  Ohm exp. spectral corr " << params.ohm_experimental_spectral_correction
       << "\n  Ohm compatible curl    " << params.ohm_experimental_compatible_curl
       << "\n  Ohm periodic axes      " << params.ohm_spectral_periodic_axes << "   [x = 1, y = 2, z = 4]"
       << "\n  curl grid filter s     " << format_number(params.curl_grid_filter_strength)
       // As with g above: the pass count that actually acts. With s = 0 the
       // solver runs the plain Yee curl, which is no passes whatever is stored.
       << "\n  curl grid filter pass  "
       << (params.curl_grid_filter_active() ? params.curl_grid_filter_passes : 0)
       // And the sites that actually act. Reported as the curls the filter
       // reaches rather than as the enum's name, because "Ohm" alone does not
       // say that two call sites answer to it.
       << "\n  curl grid filter sites "
       << (!params.curl_grid_filter_active()
               ? "none"
               : params.curl_grid_filter_in_faraday()
                     ? (params.curl_grid_filter_in_ohm() ? "Faraday + Ohm (all curls)" : "Faraday only")
                     : "Ohm only (electron velocity, resistive term)")
       << "\n  curl grid filter comp  "
       << (params.curl_grid_filter_compensate() ? "on (response 1 - s^2 sin^4(kh/2))"
                                                : "off (response 1 - s sin^2(kh/2))")
       << "\n  cold electrons         " << params.cold_electrons_enabled
       << "\n  isothermal Te [K]      " << format_number(params.isothermal_Te)
       << "\n  field where floored    "
       << (params.freeze_empty_cell_field ? "frozen (E = 0 on those faces)"
                                          : "Ohm's law on the floored density")
       << "\n  filtering              " << params.use_filtering
       << "\n  electron heat chi      " << format_number(params.electron_thermal_diffusivity) << unread
       << "\n  resistivity            " << format_number(params.resistivity)
       << "\n  Spitzer Te ref         " << format_number(params.Spitzer_Te_ref) << dump_ref
       << (params.hold_rarefied_temperature()
               ? "   [also pins Te in cells at the density floor]"
               : "")
       << "\n  Spitzer Te smooth pass " << params.Spitzer_Te_smooth_passes << unclamped_mult
       << "\n  Spitzer eta floor mult " << format_number(params.Spitzer_eta_floor_mult) << unclamped_mult
       << "\n  Spitzer eta ceil mult  " << format_number(params.Spitzer_eta_ceil_mult) << unclamped_mult
       << "\n  hyper resistivity      " << format_number(params.hyper_resistivity)
       << "\n  kappa friction         " << format_number(params.kappa_friction)
       << "\n  kappa B ref            " << format_number(params.kappa_B_ref)
       << "\n  kappa vacuum gate      " << params.kappa_vacuum_gate
       << (params.kappa_vacuum_gate && !kappa_mode ? "   [kappa mode is off: not applied]" : "");

    // The eta a run ends up with is often not the eta it declared, and until
    // this block existed nothing said which of the two the numbers came from.
    // update_Spitzer_coefficients applies the floor BEFORE the ceiling, so a
    // floor standing at or above the ceiling sends every cell to the ceiling
    // and leaves eta uniform: a case named after a raised floor then measures a
    // constant resistivity instead, under its own misleading name. Two cases of
    // the remedy survey sat in the wrong column of the tables for months for
    // exactly that reason. Every value below is a pure function of the
    // parameters, so the run can state its own answer up front rather than
    // leave it to be inferred afterwards from the numbers it produced.
    const char* const unclamped = kappa_mode                     ? "   [kappa mode: not applied]"
                                  : params.cold_electrons_enabled ? "   [cold: not applied]"
                                                                  : "";

    os << "\n\n  Resistivity, as the run resolves it"
       << "\n  eta_stab (D = 0.1)     " << format_number(eta_stab)
       << "\n  eta floor              " << format_number(eta_floor) << unclamped
       << "\n  eta ceiling            " << format_number(eta_ceil)
       << (eta_ceil < params.resistivity * params.Spitzer_eta_ceil_mult
               ? "   [the stability wall, not the multiplier]"
               : "")
       << unclamped
       << "\n  eta in the run         ";

    if (params.resistive_closure_kind == ResistiveClosureKind::None)
        os << "zero (explicit None closure)";
    else if (params.resistive_stability_policy == ResistiveStabilityPolicy::RejectOnExceed) {
        if (kappa_mode)
            os << "per cell: kappa*B_ref/(c*e*ne); reject above eta_stab before density gate"
               << (params.kappa_vacuum_gate ? "; then apply near-floor gate" : "");
        else if (params.eta_temperature_scaling())
            os << "adaptive: declared Spitzer bounds; reject above eta_stab";
        else
            os << "uniform " << format_number(params.resistivity) << "; reject above eta_stab";
    }
    else if (kappa_mode && params.kappa_vacuum_gate)
        os << "per cell: kappa*B_ref/(c*e*ne), capped at eta_stab, times"
           << "\n                         0.5*(1-tanh((ne-3*n0)/n0)) with n0 = " << format_number(params.dens_cutoff)
           << "\n                         (floored cell keeps 0.98 of it, background cell ~0)";
    else if (kappa_mode)
        os << "per cell: kappa*B_ref/(c*e*ne), capped at eta_stab"
           << "\n                         (Spitzer floor and ceiling do not apply in this mode)";
    else if (params.cold_electrons_enabled)
        os << "uniform " << format_number(std::min(params.resistivity, eta_stab))
           << "\n                         (cold electrons: floor and ceiling are not read)";
    else if (params.Spitzer_Te_ref <= 0.0)
        os << "uniform " << format_number(std::min(std::max(params.resistivity, eta_floor), eta_ceil))
           << "\n                         (Spitzer Te ref = 0: the eta(Te) law is switched off)";
    else if (eta_floor >= eta_ceil)
        os << "uniform " << format_number(eta_ceil)
           << "\n                         (floor >= ceiling: every cell clamps to the ceiling,"
           << "\n                          so eta(Te) has no effect and this is a constant-eta run)";
    else
        os << "adaptive: eta(Te) free between the floor and the ceiling above";

    // The summary is the unindented "key = value" text that lua_params.txt logs.
    // Here it gets the indent of the blocks above, and its "=" signs are lined
    // up: its keys are too long for the value column the other blocks share.
    std::istringstream       summary(params.resistive_configuration_summary());
    std::vector<std::string> rows;
    std::size_t              key_width = 0;
    for (std::string row; std::getline(summary, row);) {
        const std::size_t eq = row.find(" = ");
        if (eq != std::string::npos)
            key_width = std::max(key_width, eq);
        rows.push_back(std::move(row));
    }
    os << "\n\n  Resolved closure contract";
    for (const std::string& row : rows) {
        const std::size_t eq = row.find(" = ");
        os << "\n  "
           << (eq == std::string::npos ? row : fmt::format("{:<{}}{}", row.substr(0, eq), key_width, row.substr(eq)));
    }

    os << "\n  --------------------------------------------------------------" << std::endl;

    return os;
}

} // namespace PIC
