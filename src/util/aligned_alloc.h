#pragma once

#include <cstdlib>
#include <new>
#include <limits>

#if defined(_MSC_VER) || defined(__MINGW32__)
#include <malloc.h> // Necessary for MSVC-specific alignment functions
#endif

template <typename T, std::size_t Alignment> struct AlignedAllocator
{
    using value_type = T;

    // --- Key fix for MSVC: rebind support ---
    template <class U> struct rebind
    {
        using other = AlignedAllocator<U, Alignment>;
    };
    // -----------------------------------------

    AlignedAllocator() noexcept = default;
    template <class U> AlignedAllocator(const AlignedAllocator<U, Alignment>&) noexcept {}

    T* allocate(std::size_t n)
    {
        if (n == 0)
            return nullptr;
        if (n > std::numeric_limits<std::size_t>::max() / sizeof(T))
            throw std::bad_array_new_length();

        // Use the larger of the requested Alignment and the natural alignment of T.
        std::size_t actual_alignment = (Alignment > alignof(T)) ? Alignment : alignof(T);

        // The block is also rounded up to whole alignment units, so with a
        // cache-line Alignment it owns its last line as well as its first. An
        // element size that is not a multiple of the line (a 56-byte density
        // node) otherwise ends the array mid-line, and the rest of that line may
        // be another heap block that some other thread writes: a per-thread
        // deposit buffer would share a line with it (false sharing).
        const std::size_t bytes = n * sizeof(T);
        if (bytes > std::numeric_limits<std::size_t>::max() - (actual_alignment - 1))
            throw std::bad_array_new_length();
        const std::size_t whole_units = (bytes + actual_alignment - 1) / actual_alignment * actual_alignment;

        void* ptr = nullptr;
#if defined(_MSC_VER) || defined(__MINGW32__)
        // Use the computed alignment.
        ptr = _aligned_malloc(whole_units, actual_alignment);
        if (!ptr)
            throw std::bad_alloc();
#else
        if (posix_memalign(&ptr, actual_alignment, whole_units) != 0)
            throw std::bad_alloc();
#endif
        return static_cast<T*>(ptr);
    }

    void deallocate(T* p, std::size_t) noexcept
    {
        if (!p)
            return;
#if defined(_MSC_VER) || defined(__MINGW32__)
        _aligned_free(p);
#else
        free(p);
#endif
    }
};

template <class T, class U, std::size_t Alignment>
bool operator==(const AlignedAllocator<T, Alignment>&, const AlignedAllocator<U, Alignment>&)
{
    return true;
}

template <class T, class U, std::size_t Alignment>
bool operator!=(const AlignedAllocator<T, Alignment>&, const AlignedAllocator<U, Alignment>&)
{
    return false;
}
