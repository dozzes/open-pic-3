#pragma once

// Raw binary reads and writes for the checkpoint (io/checkpoint.h). The file
// is read back by the same executable on the same machine, so values go out
// as their in-memory bytes: a restart must reproduce the state bit for bit,
// and any text form of a double would have to prove that it does.

#include <cstdint>
#include <istream>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace PIC::BinaryIO {

inline void require_stream(const std::ios& stream, const char* what)
{
    if (!stream)
        throw std::runtime_error(std::string("checkpoint: cannot ") + what);
}

template <class T> void write_pod(std::ostream& out, const T& value)
{
    static_assert(std::is_trivially_copyable_v<T>, "only trivially copyable values have a byte image");
    out.write(reinterpret_cast<const char*>(&value), sizeof(T));
    require_stream(out, "write");
}

template <class T> void read_pod(std::istream& in, T& value)
{
    static_assert(std::is_trivially_copyable_v<T>, "only trivially copyable values have a byte image");
    in.read(reinterpret_cast<char*>(&value), sizeof(T));
    require_stream(in, "read: the file is truncated");
}

template <class T> T read_pod(std::istream& in)
{
    T value{};
    read_pod(in, value);
    return value;
}

// The element size travels with the data, so a checkpoint written by a build
// whose structures differ is refused instead of being read as other fields.
template <class T, class A> void write_vector(std::ostream& out, const std::vector<T, A>& values)
{
    static_assert(std::is_trivially_copyable_v<T>, "only trivially copyable values have a byte image");
    write_pod<std::uint64_t>(out, sizeof(T));
    write_pod<std::uint64_t>(out, values.size());
    if (!values.empty())
        out.write(reinterpret_cast<const char*>(values.data()), static_cast<std::streamsize>(sizeof(T) * values.size()));
    require_stream(out, "write");
}

template <class T, class A> void read_vector(std::istream& in, std::vector<T, A>& values, const char* name)
{
    static_assert(std::is_trivially_copyable_v<T>, "only trivially copyable values have a byte image");
    if (read_pod<std::uint64_t>(in) != sizeof(T))
        throw std::runtime_error(std::string("checkpoint: element size of ") + name
                                 + " differs from this build; resume with the executable that wrote it");
    const std::uint64_t count = read_pod<std::uint64_t>(in);
    // Released before it is refilled: the case script has already built a
    // container of the same order of size, and resizing on top of it would hold
    // both at once.
    values.clear();
    values.shrink_to_fit();
    values.resize(static_cast<size_t>(count));
    if (count != 0)
        in.read(reinterpret_cast<char*>(values.data()), static_cast<std::streamsize>(sizeof(T) * count));
    require_stream(in, "read: the file is truncated");
}

inline void write_string(std::ostream& out, const std::string& text)
{
    write_pod<std::uint64_t>(out, text.size());
    out.write(text.data(), static_cast<std::streamsize>(text.size()));
    require_stream(out, "write");
}

inline std::string read_string(std::istream& in)
{
    std::string text(static_cast<size_t>(read_pod<std::uint64_t>(in)), '\0');
    if (!text.empty())
        in.read(text.data(), static_cast<std::streamsize>(text.size()));
    require_stream(in, "read: the file is truncated");
    return text;
}

} // namespace PIC::BinaryIO
