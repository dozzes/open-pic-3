#pragma once

#include <cstddef>

// The unit of memory a core takes into its cache and gives up whole. Two
// threads that write different variables lying in one line still take the line
// from each other on every write (false sharing), so data each thread writes on
// its own is kept on lines of its own. 64 bytes on the x86 processors this code
// runs on, the value the particle and grid storage is aligned to as well.
inline constexpr std::size_t cache_line_bytes = 64;

// One thread's slot in an array of per-thread accumulators. The alignment starts
// every slot on a line boundary and pads its size to whole lines, so the slots
// of two threads never share a line; a std::vector of them gets line-aligned
// storage from the C++17 aligned operator new. Only what the slot holds inline
// is covered: a member that owns heap memory (a std::vector's elements) needs a
// line-owning allocation of its own, AlignedAllocator<T, cache_line_bytes>.
template <class T> struct alignas(cache_line_bytes) PerThread
{
    T value{};
};

static_assert(sizeof(PerThread<char>) == cache_line_bytes && alignof(PerThread<char>) == cache_line_bytes);
