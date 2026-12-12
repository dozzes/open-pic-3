#include "particles/particle_placement.h"
#include "particles/particles.h"
#include "particles/particle_groups.h"
#include "particles/marker_particles.h"
#include "config/diagnostics.h"

#define SOL_ALL_SAFETIES_ON 1
#include <sol/sol.hpp>

#include <fmt/core.h>

#include <cmath>
#include <stdexcept>

using namespace std;

void ExclusionRegions::add_ellipsoid(double x, double y, double z, double Rx, double Ry, double Rz)
{
    ExclusionRegion r;
    r.is_cone   = false;
    r.x         = x;
    r.y         = y;
    r.z         = z;
    r.Rx        = Rx;
    r.Ry        = Ry;
    r.Rz        = Rz;
    r.isotropic = (Rx == Ry) && (Ry == Rz);
    regions_.push_back(r);
}

void ExclusionRegions::add_cone(
    double x, double y, double z, const string& axis, double half, double s1, double s2, double tip)
{
    ExclusionRegion r;
    r.is_cone = true;
    r.x       = x;
    r.y       = y;
    r.z       = z;
    r.half    = half;
    r.s1      = s1;
    r.s2      = s2;
    r.tip     = tip;
    r.circular = (s1 == s2);

    // Same convention as init_particles.lua's axis_parts: a leading '-'
    // strips off as the sign, what remains is the axis letter.
    string letter = axis;
    double sign   = 1.0;
    if (!axis.empty() && axis[0] == '-') {
        letter = axis.substr(1);
        sign   = -1.0;
    }
    r.axis_letter = letter.empty() ? 'z' : letter[0];
    r.axis_sign   = sign;

    regions_.push_back(r);
}

namespace {

// Direct port of init_particles.lua's P.axis_lattice. `sites`/`origin_index`
// are signed (not index_t) because a pathological (origin, boundary, length)
// combination can drive them negative, exactly as the Lua floats can go
// negative -- the loop below treats a non-positive `sites` as "nothing to
// place", matching Lua's `for j = 0, sites - 1` doing nothing for sites <= 0,
// and origin_index only ever feeds a comparison, never an array index.
struct AxisLattice
{
    double   first;
    long long sites;
    long long origin_index;
};

AxisLattice axis_lattice(double origin_c, double length, double boundary_width, double dist)
{
    // Measured out from the wall rather than as origin_c + k*dist, and
    // re-registered to the middle half of a spacing below -- see the long
    // comment on P.axis_lattice in init_particles.lua for why; this must stay
    // a bit-for-bit port of that function, not a rederivation of it.
    double phase = fmod(origin_c - boundary_width, dist);
    if (phase < 0.0) phase += dist;

    if (phase < 0.25 * dist || phase >= 0.75 * dist) {
        phase = fmod(phase + 0.5 * dist, dist);
    }

    AxisLattice lat;
    lat.first        = boundary_width + phase;
    lat.sites        = static_cast<long long>(floor((length - boundary_width - lat.first) / dist)) + 1;
    lat.origin_index = static_cast<long long>(floor((origin_c - lat.first) / dist + 0.5));
    return lat;
}

// Port of init_particles.lua's P.point_in_region with strict = false (the
// convention place_uniform_lattice's exclusion test always uses).
bool point_in_region(const ExclusionRegion& s, double px, double py, double pz)
{
    double dx = px - s.x, dy = py - s.y, dz = pz - s.z;

    if (s.is_cone) {
        double a, t1, t2;
        switch (s.axis_letter) {
            case 'x': a = s.axis_sign * dx; t1 = dy; t2 = dz; break;
            case 'y': a = s.axis_sign * dy; t1 = dx; t2 = dz; break;
            default:  a = s.axis_sign * dz; t1 = dx; t2 = dy; break;
        }
        if (fabs(a) > s.half) return false;

        double f = 1.0 + (s.tip - 1.0) * (a + s.half) / (2.0 * s.half);
        if (s.circular && f == 1.0) {
            return (t1 * t1 + t2 * t2) <= s.s1 * s.s1;
        }
        double a1 = t1 / (s.s1 * f), a2 = t2 / (s.s2 * f);
        return (a1 * a1 + a2 * a2) <= 1.0;
    }

    if (s.isotropic) {
        // Deliberately sqrt(...) <= Rx, not dx^2+... <= Rx^2 -- the two
        // disagree in doubles for a point exactly on the surface, and this
        // is the form the background exclusion has always used.
        return sqrt(dx * dx + dy * dy + dz * dz) <= s.Rx;
    }
    double ax = dx / s.Rx, ay = dy / s.Ry, az = dz / s.Rz;
    return (ax * ax + ay * ay + az * az) <= 1.0;
}

bool point_excluded(double px, double py, double pz, const vector<ExclusionRegion>& exclude)
{
    for (const auto& s : exclude) {
        if (point_in_region(s, px, py, pz)) return true;
    }
    return false;
}

} // namespace

index_t place_uniform_lattice_native(Particles&              particles,
                                     ParticleGroups&          groups,
                                     MarkerParticles&         markers,
                                     const string&             group_name,
                                     double charge, double mass,
                                     double origin_x, double origin_y, double origin_z,
                                     double length_x, double length_y, double length_z,
                                     double bw_x, double bw_y, double bw_z,
                                     double macro_dist, double ni,
                                     double vx, double vy, double vz,
                                     const ExclusionRegions& exclude,
                                     index_t pk_start)
{
    // Charge and mass in proton units, from the case, exactly as the Lua
    // placement this ports registers them. They used to be the literals
    // (1.0, 1.0) here, which pinned the pusher to a proton whatever the case
    // declared -- the same defect that was found and fixed on the Lua side.
    // A port must copy the behaviour it replaces, and this is part of it.
    //
    // create_group answers false when the name is already taken, and it then
    // keeps the charge and mass the group was made with instead of the ones asked
    // for here. Dropping that answer is a second door to the very defect the
    // paragraph above records closing: the placement would push a species the
    // case did not declare, and nothing would say so
    // (docs/audits/Code_Audit_2026-09-05.md, 3). Placing again into a group that already
    // exists is legitimate as long as it is the same species; a disagreement is
    // not something to settle silently in either direction.
    if (!groups.create_group(group_name, charge, mass, PIC::save_grid_values)) {
        const ParticleGroups::ParticleGroup existing = ParticleGroups::get_group(group_name);
        if (existing.charge != charge || existing.mass != mass)
            throw invalid_argument(
                fmt::format("Particle group '{}' already exists with charge {} and mass {} in proton units, but this "
                            "placement asks for charge {} and mass {}. The particles would be pushed as the first "
                            "species while the case declares the second.",
                            group_name, existing.charge, existing.mass, charge, mass));
    }
    groups.set_boundary_kind(group_name, ParticleGroups::BoundaryKind::FlowBackground);
    int group_id = groups.get_group(group_name).id;

    AxisLattice lat_x = axis_lattice(origin_x, length_x, bw_x, macro_dist);
    AxisLattice lat_y = axis_lattice(origin_y, length_y, bw_y, macro_dist);
    AxisLattice lat_z = axis_lattice(origin_z, length_z, bw_z, macro_dist);

    const string marker_z0    = group_name + "_nominal_z=0";
    const string marker_z0_x0 = group_name + "_nominal_z=0_x=0";

    const vector<ExclusionRegion>& regions = exclude.regions();

    index_t pk = pk_start;

    for (long long jx = 0; jx < lat_x.sites; ++jx) {
        double x = lat_x.first + jx * macro_dist;
        for (long long jy = 0; jy < lat_y.sites; ++jy) {
            double y = lat_y.first + jy * macro_dist;
            for (long long jz = 0; jz < lat_z.sites; ++jz) {
                double z = lat_z.first + jz * macro_dist;

                if (point_excluded(x, y, z, regions)) continue;

                // pk counts lattice sites; a marker has to name a slot of this
                // rank's container, and under MPI the two are different numbers
                // for every site but the first (docs/audits/Code_Audit_2026-09-05.md, 3).
                // A site this rank does not hold records nothing here -- the rank
                // that holds it walks the same lattice and records it there.
                if (jz == lat_z.origin_index && jx >= lat_x.origin_index && jy >= lat_y.origin_index) {
                    const index_t slot = particles.slot_of_global_index(pk);
                    if (slot != Particles::not_owned) {
                        markers.insert_idx(marker_z0, slot);
                        if (jx == lat_x.origin_index) markers.insert_idx(marker_z0_x0, slot);
                    }
                }

                particles.set(pk, group_id, x, y, z, vx, vy, vz, ni);
                ++pk;
            }
        }
    }

    return pk;
}

void bind_particle_placement(sol::state& lua, Particles& particles, ParticleGroups& groups, MarkerParticles& markers)
{
    lua.new_usertype<ExclusionRegions>("ExclusionRegions",
                                       sol::constructors<ExclusionRegions()>(),
                                       "add_ellipsoid",
                                       &ExclusionRegions::add_ellipsoid,
                                       "add_cone",
                                       &ExclusionRegions::add_cone);

    lua["pic_place_background_lattice"] =
        [&particles, &groups, &markers](const string& group_name,
                                        double charge, double mass,
                                        double origin_x, double origin_y, double origin_z,
                                        double length_x, double length_y, double length_z,
                                        double bw_x, double bw_y, double bw_z,
                                        double macro_dist, double ni,
                                        double vx, double vy, double vz,
                                        const ExclusionRegions& exclude,
                                        index_t pk_start) -> index_t {
            return place_uniform_lattice_native(particles,
                                                groups,
                                                markers,
                                                group_name,
                                                charge,
                                                mass,
                                                origin_x,
                                                origin_y,
                                                origin_z,
                                                length_x,
                                                length_y,
                                                length_z,
                                                bw_x,
                                                bw_y,
                                                bw_z,
                                                macro_dist,
                                                ni,
                                                vx,
                                                vy,
                                                vz,
                                                exclude,
                                                pk_start);
        };
}
