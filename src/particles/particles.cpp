#include "particles/particles.h"
#include "particles/particle_groups.h"
#include "particles/marker_particles.h"
#include "core/check_particle.h"
#include "io/binary_io.h"
#include "io/io_utilities.h"

#include <fmt/core.h>
#include <algorithm>
#include <ostream>
#include <stdexcept>

Particles::Particles() {}

index_t Particles::size() const
{
    return data_.size();
}

index_t Particles::total_size() const
{
    return total_size_;
}

void Particles::use_rank_partition(int rank, int size)
{
    partition_rank_ = rank;
    partition_size_ = size > 1 ? size : 1;
}

void Particles::resize(index_t new_size)
{
    total_size_              = new_size;
    const index_t local_size = partitioned_size(new_size);
    data_.resize(local_size);
    inactive_flags_.resize(local_size, Live);

    // The case script reserves the whole initial population this way before
    // filling it with set(), so any slot recorded as free belongs to a previous
    // life of the container and names nothing now.
    free_slots_.clear();
}

const Particle& Particles::operator[](index_t p) const
{
    return data_[p];
}

Particle& Particles::operator[](index_t p)
{
    return data_[p];
}

const Particle& Particles::at(index_t p) const
{
    return data_.at(p);
}

Particle& Particles::at(index_t p)
{
    return data_.at(p);
}

void Particles::set(index_t i, const Particle& part)
{
    if (!accepts_global_index(i))
        return;
    data_.at(local_index(i)) = part;
}

void Particles::set(index_t p, const std::string& group_name, const DblVector& vec_r, const DblVector& vec_v, double ni)
{
    if (!accepts_global_index(p))
        return;

    Particle& particle = data_.at(local_index(p));

    particle.r        = vec_r;
    particle.v        = vec_v;
    particle.group_id = ParticleGroups::get_member_id_by_name(group_name);
    particle.ni       = ni;
}

void Particles::set(index_t p, int group_id, double x, double y, double z, double vx, double vy, double vz, double ni)
{
    if (!accepts_global_index(p))
        return;

    Particle& particle = data_.at(local_index(p));

    particle.r        = DblVector(x, y, z);
    particle.v        = DblVector(vx, vy, vz);
    particle.group_id = group_id;
    particle.ni       = ni;
}

bool Particles::reuse_free_slot(const Particle& part)
{
    if (free_slots_.empty())
        return false;

    const index_t p = free_slots_.back();
    free_slots_.pop_back();

    data_[p]           = part;
    inactive_flags_[p] = Live;
    return true;
}

void Particles::add(const Particle& part)
{
    // A hole left by a particle that flew out of the box is the cheapest place to
    // put the one the boundary is injecting to replace it. Without this the
    // container grows by the whole outflow of the run: a driven case replaces its
    // entire population many times over, and none of it was ever given back.
    if (reuse_free_slot(part))
        return;

    data_.push_back(part);
    inactive_flags_.push_back(Live);
    ++total_size_;
}

void Particles::add(const std::string& group_name, const DblVector& vec_r, const DblVector& vec_v, double ni)
{
    add(Particle(ParticleGroups::get_member_id_by_name(group_name), vec_r, vec_v, ni));
}

void Particles::add(int group_id, double x, double y, double z, double vx, double vy, double vz, double ni)
{
    add(Particle(group_id, x, y, z, vx, vy, vz, ni));
}

void Particles::erase(index_t p)
{
    // Exported to Lua, so p is whatever a case script passed in. Without this the
    // call walked off the end of the container -- data_.begin() + p on an index
    // past the size is undefined behaviour, not a caught error
    // (docs/audits/Code_Audit_2026-09-05.md, 3).
    if (p >= data_.size())
        throw std::out_of_range(
            fmt::format("Particles::erase: index {} is past the {} particle(s) this rank holds.", p, data_.size()));

    // This is the one operation in the container that renumbers survivors, and
    // the ownership rule p % size == rank is stated over the numbering the ranks
    // agreed on at placement. Erasing one particle shifts every later one down by
    // one and every rank then owns a different set than it did a moment ago, with
    // no exchange to move the particles to match. Refusing is the only answer that
    // keeps the rule true; a single-rank run has no rule to break.
    if (partition_size_ > 1)
        throw std::runtime_error("Particles::erase renumbers every particle after the erased one, which "
                                 "breaks the MPI ownership rule p % size == rank. Use remove_later() "
                                 "instead: it frees the slot without moving anything.");

    data_.erase(data_.begin() + p);
    inactive_flags_.erase(inactive_flags_.begin() + p);
    if (total_size_ > 0)
        --total_size_;

    // MarkerParticles holds its lists in static members, so this temporary is a
    // handle on the one real set of marker lists, not a copy of them.
    MarkerParticles markers;
    markers.remove_idx(p);

    // Every slot after p has just moved down by one, so the recorded free indices
    // no longer name the slots they were taken from. Dropping the list costs only
    // the reuse of holes found before this call, and is the one response that
    // cannot hand add() a stale index.
    free_slots_.clear();
}

void Particles::remove_later(index_t p)
{
    // Called from inside the OpenMP particle loops, one thread per index, so the
    // write is safe as long as it stays a single-element one. Marking only a Live
    // slot keeps a slot from being reclaimed twice and handed to two adds.
    if (p < inactive_flags_.size() && inactive_flags_[p] == Live)
        inactive_flags_[p] = MarkedInactive;
}

bool Particles::is_inactive(index_t p) const
{
    // A slot that does not exist holds no live particle. Every caller reads this
    // as a guard -- skip the particle if it comes back true -- so answering false
    // for an index past the end told each of them to go on and touch a slot that
    // is not there (docs/audits/Code_Audit_2026-09-05.md, 3). The flags and the particles
    // are the same length by construction, so this is a backstop rather than a
    // case that arises; a backstop that waves the caller through is worse than
    // none, because it reads like one that holds.
    if (p >= inactive_flags_.size())
        return true;
    return inactive_flags_[p] != Live;
}

size_t Particles::remove_inactives()
{
    std::vector<index_t> reclaimed;
    for (index_t p = 0; p < inactive_flags_.size(); ++p) {
        if (inactive_flags_[p] != MarkedInactive)
            continue;
        inactive_flags_[p] = FreeSlot;
        reclaimed.push_back(p);
    }

    if (reclaimed.empty())
        return 0;

    // A freed slot may still be registered as a marker. Right now that is
    // harmless -- save_particle() skips the slot because it reads inactive -- but
    // it stops being harmless the moment add() refills it, and an unrelated
    // particle would then continue the marker's trajectory file as if it were the
    // same one. The indices come out of the loop above in ascending order, which
    // is what forget_idxs() requires.
    MarkerParticles markers;
    markers.forget_idxs(reclaimed);

    free_slots_.insert(free_slots_.end(), reclaimed.begin(), reclaimed.end());
    return reclaimed.size();
}

size_t Particles::inactive_count() const
{
    return static_cast<size_t>(
        std::count_if(inactive_flags_.begin(), inactive_flags_.end(), [](uint8_t f) { return f != Live; }));
}

size_t Particles::free_slot_count() const
{
    return free_slots_.size();
}

void Particle::to_string(std::string& s) const
{
    s = fmt::format("x = {}\n"
                    "y = {}\n"
                    "z = {}\n"
                    "v_x = {}\n"
                    "v_y = {}\n"
                    "v_z = {}",
                    r.x,
                    r.y,
                    r.z,
                    v.x,
                    v.y,
                    v.z);
}

bool Particles::accepts_global_index(index_t p) const
{
    if (partition_size_ <= 1)
        return true;
    return static_cast<int>(p % static_cast<index_t>(partition_size_)) == partition_rank_;
}

index_t Particles::slot_of_global_index(index_t p) const
{
    if (!accepts_global_index(p))
        return not_owned;
    return local_index(p);
}

index_t Particles::local_index(index_t p) const
{
    if (partition_size_ <= 1)
        return p;
    return p / static_cast<index_t>(partition_size_);
}

index_t Particles::partitioned_size(index_t total_size) const
{
    if (partition_size_ <= 1)
        return total_size;
    if (partition_rank_ < 0 || partition_rank_ >= partition_size_)
        return 0;
    if (static_cast<index_t>(partition_rank_) >= total_size)
        return 0;
    return (total_size - static_cast<index_t>(partition_rank_) + static_cast<index_t>(partition_size_) - 1)
           / static_cast<index_t>(partition_size_);
}

void Particles::save_state(std::ostream& out) const
{
    PIC::BinaryIO::write_pod<std::int64_t>(out, partition_rank_);
    PIC::BinaryIO::write_pod<std::int64_t>(out, partition_size_);
    PIC::BinaryIO::write_pod<std::uint64_t>(out, total_size_);
    PIC::BinaryIO::write_vector(out, data_);
    PIC::BinaryIO::write_vector(out, inactive_flags_);
    PIC::BinaryIO::write_vector(out, free_slots_);
}

void Particles::load_state(std::istream& in)
{
    // The slots are this rank's share of the placement numbering, so a share
    // cut for another rank count is not a state this container can hold.
    const auto rank = PIC::BinaryIO::read_pod<std::int64_t>(in);
    const auto size = PIC::BinaryIO::read_pod<std::int64_t>(in);
    if (rank != partition_rank_ || size != partition_size_)
        throw std::runtime_error("checkpoint: particles were saved under another rank partition");
    total_size_ = static_cast<index_t>(PIC::BinaryIO::read_pod<std::uint64_t>(in));
    PIC::BinaryIO::read_vector(in, data_, "particles");
    PIC::BinaryIO::read_vector(in, inactive_flags_, "particle slot flags");
    PIC::BinaryIO::read_vector(in, free_slots_, "particle free slots");
    if (inactive_flags_.size() != data_.size())
        throw std::runtime_error("checkpoint: particle slot flags do not match the particle count");
    for (const index_t slot : free_slots_)
        if (slot >= data_.size() || inactive_flags_[slot] != FreeSlot)
            throw std::runtime_error("checkpoint: the particle free list names a slot that is not free");
}

std::ostream& operator<<(std::ostream& out, const Particle& particle)
{
    return (out << particle.r.x << "\t" << particle.r.y << "\t" << particle.r.z << "\t" << particle.v.x << "\t"
                << particle.v.y << "\t" << particle.v.z << "\t" << particle.ni << std::endl);
}
