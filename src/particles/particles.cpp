#include "particles/particles.h"
#include "particles/particle_groups.h"
#include "particles/marker_particles.h"
#include "core/check_particle.h"
#include "io/io_utilities.h"

#include <fmt/core.h>
#include <algorithm>
#include <ostream>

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
    const int id      = ParticleGroups::get_id_by_name(group_name);
    particle.group_id = id;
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
    add(Particle(ParticleGroups::get_id_by_name(group_name), vec_r, vec_v, ni));
}

void Particles::add(int group_id, double x, double y, double z, double vx, double vy, double vz, double ni)
{
    add(Particle(group_id, x, y, z, vx, vy, vz, ni));
}

void Particles::erase(index_t p)
{
    data_.erase(data_.begin() + p);
    inactive_flags_.erase(inactive_flags_.begin() + p);
    if (total_size_ > 0)
        --total_size_;

    MarkerParticles markers;
    markers.remove_idx(p);

    // Every slot after p has just moved down by one, so the recorded free indices
    // no longer name the slots they were taken from. Dropping the list costs only
    // the reuse of holes found before this call, and is the one response that
    // cannot hand add() a stale index.
    free_slots_.clear();
}

void Particles::keep_rank_partition(int rank, int size)
{
    if (size <= 1)
        return;

    ParticlesContainer   kept_particles;
    std::vector<uint8_t> kept_inactive_flags;

    for (index_t p = 0; p < data_.size(); ++p) {
        if ((static_cast<int>(p % static_cast<index_t>(size))) == rank) {
            kept_particles.push_back(data_[p]);
            kept_inactive_flags.push_back(p < inactive_flags_.size() ? inactive_flags_[p] : 0);
        }
    }

    data_.swap(kept_particles);
    inactive_flags_.swap(kept_inactive_flags);
    total_size_ = data_.size();

    // The kept particles were renumbered by the compaction above, so free indices
    // recorded against the old numbering are meaningless; the flags travelled with
    // their slots, though, so the list is rebuilt from them rather than dropped.
    // A FreeSlot flag with no entry here would be a slot nothing could ever use.
    free_slots_.clear();
    for (index_t p = 0; p < inactive_flags_.size(); ++p) {
        if (inactive_flags_[p] == FreeSlot)
            free_slots_.push_back(p);
    }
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
    if (p >= inactive_flags_.size())
        return false;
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

std::ostream& operator<<(std::ostream& out, const Particle& particle)
{
    return (out << particle.r.x << "\t" << particle.r.y << "\t" << particle.r.z << "\t" << particle.v.x << "\t"
                << particle.v.y << "\t" << particle.v.z << "\t" << particle.ni << std::endl);
}
