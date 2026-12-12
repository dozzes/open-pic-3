#pragma once

#include "util/opic_fwd.h"
#include "config/diagnostics.h"

#include <string>
#include <map>
#include <deque>
#include <vector>

class MarkerParticles
{
  public:
    typedef std::map<std::string, std::deque<index_t>> MapNameToMarkers;

    // particle_idx is a slot in this rank's Particles container, never a global
    // placement index. Callers that hold the latter -- the native placement and
    // the Lua binding of add() -- put it through Particles::slot_of_global_index
    // first and record nothing for a particle this rank does not hold.
    void             insert_idx(const std::string& name, index_t particle_idx);
    void             remove_group(const std::string& name);
    void             remove_idx(index_t idx);

    // Drop the listed indices, which must be sorted ascending. Unlike
    // remove_idx() this does NOT renumber the survivors: it is the counterpart
    // of slot reclamation, where a hole is refilled in place and nothing moves.
    void             forget_idxs(const std::vector<index_t>& sorted_idxs);

    void             clear() { markers_ = MapNameToMarkers(); }
    void             set_diagnostics(PIC::Diagnostics diag) { diag_ = diag; }
    PIC::Diagnostics diagnostics() { return diag_; }

    // get group by name
    const std::deque<index_t>& operator[](const std::string& name) const;

    MapNameToMarkers::const_iterator begin() const { return markers_.begin(); }
    MapNameToMarkers::const_iterator end() const { return markers_.end(); }

    MapNameToMarkers::iterator begin() { return markers_.begin(); }
    MapNameToMarkers::iterator end() { return markers_.end(); }

    const MapNameToMarkers& markers() const { return markers_; }

  private:
    static MapNameToMarkers markers_;
    static PIC::Diagnostics diag_;
};
