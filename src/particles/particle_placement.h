#pragma once

// Native (C++) port of the hot part of sim/lib/groups/init_particles.lua's
// place_uniform_lattice: the background macroparticle lattice, for the
// jitter_enabled = false case. Moving this loop out of Lua removes both the
// interpreter cost and the per-particle Lua/C++ boundary crossing, which
// dominate particle-init time on large boxes (see the case this was written
// for, sim/tasks/22_MOVING_BACKGROUND/*_BIGBOX). Beam placement
// (place_ellipsoid/place_cone) stays in Lua for now; jittered backgrounds
// fall back to the Lua place_uniform_lattice, unchanged, from P.init.

#include "util/opic_fwd.h"

#include <string>
#include <vector>

class Particles;
class ParticleGroups;
class MarkerParticles;

// One beam's excluded volume, as sim/lib/groups/init_particles.lua's
// P.region_of/P.point_in_region build and test it, translated to C++.
struct ExclusionRegion
{
    bool is_cone = false;

    double x = 0.0, y = 0.0, z = 0.0;

    // ellipsoid
    double Rx = 0.0, Ry = 0.0, Rz = 0.0;
    bool   isotropic = false;

    // cone
    char   axis_letter = 'z';
    double axis_sign   = 1.0;
    double half = 0.0, s1 = 0.0, s2 = 0.0, tip = 1.0;
    bool   circular = false;
};

// Built incrementally from Lua (see bind_particle_placement) rather than
// converted in bulk from a Lua table -- there is no other precedent in this
// codebase for passing structured/bulk data across the Lua/C++ boundary, and
// this reuses the usertype-plus-bound-methods idiom already proven for
// Particles/ParticleGroups/MarkerParticles in src/lua/bind_to_lua.cpp.
class ExclusionRegions
{
  public:
    void add_ellipsoid(double x, double y, double z, double Rx, double Ry, double Rz);

    // `axis` is the same signed axis string the case script writes
    // ("x"/"-x"/"y"/"-y"/"z"/"-z"), matching
    // init_particles.lua's axis_parts/axis_split convention.
    void add_cone(double x, double y, double z, const std::string& axis,
                 double half, double s1, double s2, double tip);

    const std::vector<ExclusionRegion>& regions() const { return regions_; }

  private:
    std::vector<ExclusionRegion> regions_;
};

// Direct port of place_uniform_lattice (init_particles.lua), minus jitter
// and the mid-loop progress dots -- both dropped deliberately, see the plan
// this shipped with. Registers the group (create_group/set_boundary_kind),
// places the lattice, and returns the next free particle index, exactly as
// the Lua function it replaces does.
index_t place_uniform_lattice_native(Particles&              particles,
                                     ParticleGroups&          groups,
                                     MarkerParticles&         markers,
                                     const std::string&       group_name,
                                     double charge, double mass,
                                     double origin_x, double origin_y, double origin_z,
                                     double length_x, double length_y, double length_z,
                                     double bw_x, double bw_y, double bw_z,
                                     double macro_dist, double ni,
                                     double vx, double vy, double vz,
                                     const ExclusionRegions& exclude,
                                     index_t pk_start);

void bind_particle_placement(sol::state&      lua,
                             Particles&       particles,
                             ParticleGroups&  groups,
                             MarkerParticles& markers);
