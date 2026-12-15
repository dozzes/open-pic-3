#pragma once

// Macroparticle container and the Particles collection.
// Units follow the CGS-Gaussian convention used throughout OpenPIC.

#include "util/opic_fwd.h"
#include "grid/vector_3d.h"
#include "util/aligned_alloc.h"

#include <cstdint>
#include <iosfwd>
#include <string>
#include <vector>

struct alignas(64) Particle
{
    Particle()
        : r(0.0, 0.0, 0.0)
        , v(0.0, 0.0, 0.0)
        , ni(0.0)
        , group_id(-2)
    {}

    Particle(int group_id_, double x_, double y_, double z_, double v_x_, double v_y_, double v_z_, double ni_)
        : r(x_, y_, z_)
        , v(v_x_, v_y_, v_z_)
        , ni(ni_)
        , group_id(group_id_)
    {}

    Particle(int group_id_, const DblVector& vec_r, const DblVector& vec_v, double ni_)
        : r(vec_r)
        , v(vec_v)
        , ni(ni_)
        , group_id(group_id_)
    {}

    void to_string(std::string& s) const;

    DblVector r;
    DblVector v;
    double    ni;       // number of real plasma ions this macroparticle represents

    int group_id;
};

// One particle per cache line: the mover threads write particles side by
// side, and a particle split across two lines would be touched by two threads.
// alignas(64) rounds any growth up to 128 bytes, doubling the memory silently,
// so a new field must be a deliberate decision.
static_assert(sizeof(Particle) == 64, "Particle must fill exactly one 64-byte cache line");


std::ostream& operator<<(std::ostream& out, const Particle& p);

class Particles
{
    typedef std::vector<Particle, AlignedAllocator<Particle, 64>> ParticlesContainer;

  public:
    Particles();

    // size()       — slots on this rank, the index range of operator[]; it
    //                includes inactive slots, see inactive_count().
    // total_size() — particles of the whole case, across all ranks, as
    //                recorded by the Lua script.
    index_t size() const;
    index_t total_size() const;
    void    resize(index_t new_size);

    // Must be called before bind_to_lua so injection callbacks see the correct
    // process_idx and skip particle creation on non-owner ranks.
    void use_rank_partition(int rank, int size);

    // The number a case script names a particle by is its global placement index:
    // the count of lattice sites the placement loops walk, and the index set() is
    // handed. Under MPI one rank in every partition_size holds that particle, and
    // it holds it at a slot of its own. Anything that records an index to use
    // later -- a marker list above all -- has to record the slot, or it points at
    // whatever particle happens to sit there. Answers not_owned when this rank
    // does not hold the particle, which is the caller's cue to record nothing:
    // the rank that does hold it records it (docs/audits/Code_Audit_2026-09-05.md, 3).
    static constexpr index_t not_owned = static_cast<index_t>(-1);
    index_t                  slot_of_global_index(index_t p) const;

    const Particle& operator[](index_t p) const;
    Particle&       operator[](index_t p);

    const Particle& at(index_t p) const;
    Particle&       at(index_t p);

    // Deferred removal: remove_later() flags without invalidating iterators.
    //
    // remove_inactives() reclaims rather than compacts. Compaction would renumber
    // every survivor, and three things hold raw particle indices: the OpenMP
    // particle loops, the marker lists that save_particles() writes trajectories
    // from, and the MPI ownership rule p % size == rank. So the freed slots go on
    // a free list instead, and add() refills them in place. Nothing moves, all
    // three stay valid, and the container stops growing without bound in a case
    // that continuously replaces particles at an inflow boundary.
    //
    // Returns the number of slots reclaimed by this call.
    size_t remove_inactives();

    // Slots not holding a live particle: those marked by remove_later() and not
    // yet reclaimed, plus those already waiting on the free list.
    size_t inactive_count() const;

    // Reclaimed slots waiting for add() to refill them.
    size_t free_slot_count() const;

    void   remove_later(index_t p);
    bool   is_inactive(index_t p) const;

    // for using from Lua
    void set(index_t p, const Particle& part);

    void set(index_t p, const std::string& group_name, const DblVector& vec_r, const DblVector& vec_v, double ni);

    // Fast path for bulk init from Lua: caller resolves group_id once and
    // passes raw components, skipping the per-call group-name lookup and
    // DblVector userdata construction that set(..., group_name, ...) incurs.
    void set(index_t p, int group_id, double x, double y, double z, double vx, double vy, double vz, double ni);

    // Appends. Deliberately unlike set() above, which is handed a global index
    // and drops it when this rank does not own it: an appended particle has no
    // global index to test, so add() takes everything it is given and the rank
    // that called it is the rank that keeps it.
    //
    // A caller under MPI therefore has to decide for itself which rank creates
    // what, and every injection callback in sim/lib does so the same way -- it
    // returns immediately unless it is on rank 0 (groups/callbacks.lua,
    // verification_callbacks.lua). That gate is not decoration: without it every
    // rank would append the same plane of background and the replenished density
    // would come out multiplied by the number of ranks. What it costs is
    // balance, not correctness -- a long driven run puts its whole replacement
    // population on one rank while the others only lose particles -- and the
    // remedy is an ownership rule here rather than a gate there
    // (docs/audits/Code_Audit_2026-09-05.md, 3).
    void add(const Particle& part);

    void add(const std::string& group_name, const DblVector& vec_r, const DblVector& vec_v, double ni);

    // Fast path counterpart to the raw-double set() overload above.
    void add(int group_id, double x, double y, double z, double vx, double vy, double vz, double ni);

    // Removes the slot outright, closing the gap. Throws std::out_of_range on an
    // index past the end, and refuses to run under MPI at all: closing the gap
    // renumbers every survivor, and the ownership rule p % size == rank is stated
    // over the numbering fixed at placement. remove_later() is the operation that
    // frees a slot without moving anything, and is what the particle loops use.
    void erase(index_t p);

    // There was a second implementation of the ownership rule here -- a pass that
    // walked the container after bind_to_lua and dropped what the rank did not
    // own -- with a header comment saying it was called then. Nothing called it,
    // and nothing should have: ownership is decided at placement by
    // accepts_global_index(), so a particle a rank does not own is never created
    // in the first place and there is nothing left to drop. What the pass would
    // have done is renumber every survivor, which is the one thing this container
    // must not do -- see remove_inactives() above for the three things that hold
    // raw indices. Removed 2026-09-08 (docs/audits/Code_Audit_2026-09-05.md, 3).

    // The container slot for slot, with the inactive flags and the free list,
    // for the checkpoint (io/checkpoint.h). Slots are not compacted: the order
    // is what the particle loops and the marker lists index, and a resumed run
    // has to find every particle where the interrupted one left it.
    void save_state(std::ostream& out) const;
    void load_state(std::istream& in);

    ParticlesContainer::const_iterator begin() const { return data_.begin(); }
    ParticlesContainer::const_iterator end() const { return data_.end(); }

    ParticlesContainer::iterator begin() { return data_.begin(); }
    ParticlesContainer::iterator end() { return data_.end(); }

  private:
    // Values of inactive_flags_[p]. Everything nonzero reads as inactive, so the
    // is_inactive() tests in the particle loops and the writers need not know
    // that a reclaimed slot is any different from a freshly marked one.
    enum SlotState : uint8_t
    {
        Live           = 0,
        MarkedInactive = 1, // left the box, not yet reclaimed
        FreeSlot       = 2  // reclaimed, waiting on free_slots_ for add()
    };

    bool    accepts_global_index(index_t p) const;
    index_t local_index(index_t p) const;
    index_t partitioned_size(index_t total_size) const;

    // Writes `part` into a reclaimed slot if there is one. Returns false when the
    // free list is empty and the caller has to append instead.
    bool    reuse_free_slot(const Particle& part);

    ParticlesContainer   data_;
    std::vector<uint8_t> inactive_flags_; // one SlotState per slot
    std::vector<index_t> free_slots_;     // slots in state FreeSlot, newest last
    index_t              total_size_     = 0;
    int                  partition_rank_ = 0;
    int                  partition_size_ = 1;
};
