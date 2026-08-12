#include "particles/marker_particles.h"
#include "util/opic_fwd.h"

#include <algorithm>

using namespace PIC;
using namespace std;

// static
MarkerParticles::MapNameToMarkers MarkerParticles::markers_ = MarkerParticles::MapNameToMarkers();
Diagnostics                       MarkerParticles::diag_    = save_positions;

void MarkerParticles::insert_idx(const string& name, index_t particle_idx)
{
    deque<index_t>& seq_idx = markers_[name];
    if (find(seq_idx.begin(), seq_idx.end(), particle_idx) == seq_idx.end())
        seq_idx.push_back(particle_idx);
}

void MarkerParticles::remove_idx(index_t idx)
{
    MapNameToMarkers::iterator it = begin();
    for (; it != end(); ++it) {
        deque<index_t>& seq_idx = (*it).second;

        seq_idx.erase(remove(seq_idx.begin(), seq_idx.end(), idx), seq_idx.end());

        for (index_t i = 0; i != seq_idx.size(); ++i) {
            if (seq_idx[i] > idx)
                --seq_idx[i];
        }
    }
}

void MarkerParticles::forget_idxs(const vector<index_t>& sorted_idxs)
{
    if (sorted_idxs.empty())
        return;

    // One pass over the marker lists regardless of how many indices are being
    // dropped, since the lists are short and the index set is not: a per-index
    // remove_idx() would be quadratic in the number of particles leaving the box.
    MapNameToMarkers::iterator it = begin();
    for (; it != end(); ++it) {
        deque<index_t>& seq_idx = (*it).second;

        seq_idx.erase(remove_if(seq_idx.begin(),
                                seq_idx.end(),
                                [&sorted_idxs](index_t idx) {
                                    return binary_search(sorted_idxs.begin(), sorted_idxs.end(), idx);
                                }),
                      seq_idx.end());
    }
}

void MarkerParticles::remove_group(const string& name)
{
    markers_.erase(name);
}

const deque<index_t>& MarkerParticles::operator[](const string& name) const
{
    static deque<index_t>            empty;
    MapNameToMarkers::const_iterator it = markers_.find(name);
    return (it != end() ? (*it).second : empty);
}
