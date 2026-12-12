#pragma once

#include "util/opic_fwd.h"
#include "config/diagnostics.h"

#include <string>
#include <unordered_map>
#include <vector>
#include <iostream>

class ParticleGroups
{
  public:
    // The name every group answers to, and the id it maps to. This is a selector
    // -- what the particle loops, the dumps and the removal report pass to mean
    // "every group" -- and not a group anything can belong to, which is why the
    // id is one no group ever has.
    static const char* all_particles_name;
    static const int   all_particles_id = -1;

    enum class BoundaryKind { Default, FlowBackground };

    struct ParticleGroup
    {
        ParticleGroup(const std::string& name_, int id_, double charge_, double mass_, PIC::Diagnostics diag_);

        std::string      name;
        int              id;
        double           charge;
        double           mass;
        PIC::Diagnostics diag;
        BoundaryKind     boundary_kind = BoundaryKind::Default;
    };

    ParticleGroups() = default;

    bool create_group(const std::string& name, double charge, double mass, PIC::Diagnostics diag);
    void set_boundary_kind(const std::string& name, BoundaryKind boundary_kind);
    void clear();

    static size_t        get_groups_count();
    static int           get_id_by_name(const std::string& name);

    // The id to stamp on a particle. The same lookup as get_id_by_name, minus the
    // selector: a particle's group id is read straight back as a table index --
    // apply_kappa_ion_friction and the per-group scatter both do it -- so the
    // aggregate's id would index one place before the start of the table, which
    // is a read of whatever lies there rather than a diagnosable error
    // (docs/audits/Code_Audit_2026-09-05.md, 3). A deck reaches this by naming "all"
    // where it meant a species.
    static int           get_member_id_by_name(const std::string& name);
    static ParticleGroup get_group(const std::string& name);
    static ParticleGroup get_group(int id);
    // Returns the flat id→group* table for O(1) access without per-call get_instance() overhead.
    // Cache this pointer before a parallel loop and index directly by group_id.
    static const std::vector<ParticleGroup*>& groups_by_id_table();

    // Heaviest and lightest species mass in the run, in proton masses. Which of
    // the two a caller wants is a question about safety, not about taste: a
    // stability floor built on the Alfven speed must take the lightest, because
    // that is the species that makes the speed largest.
    static double                   max_mp();
    static double                   min_mp();
    static std::vector<std::string> group_names();

    void to_stream(std::ostream& os) const;

  private:
    // Using unordered_map for O(1) string lookup
    typedef std::unordered_map<std::string, ParticleGroup> MapNameToGroup;

    struct State
    {
        MapNameToGroup              groups;
        std::vector<ParticleGroup*> groups_by_id; // indexed by id — O(1) vs hash map
        int                         next_id = 0;
        double                      max_mp  = 0.0;
        double                      min_mp  = 0.0; // 0 until the first group; see min_mp()
    };

    static State& get_instance();
};

std::ostream& operator<<(std::ostream& os, const ParticleGroups& pg);
