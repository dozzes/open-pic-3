#pragma once

#include <iosfwd>
#include <cmath>
#include <cstdint> // to_idx() goes through a signed integer on purpose; see there
#include <vector>

template <class NodeT> class GridContainer;

struct Cell;
typedef GridContainer<Cell> Grid;

template <class ScalarT> class Vector3D;

typedef Vector3D<double> DblVector;

typedef double(DblVector::* VectorComp);

struct Particle;

class Particles;

typedef size_t index_t;

// Which cell a coordinate falls in. A point outside the box on the low side has
// no cell, and every caller finds that out the same way: the index comes back as
// a very large number and fails the single unsigned comparison `i >= size`, which
// is one test instead of two and is what the bounds checks in check_particle.cpp
// are written against.
//
// The conversion therefore goes through a signed integer. Converting a negative
// double directly to an unsigned type is undefined behaviour in C++ -- it is not
// a wrap, the standard says nothing at all about the result -- so the wrap those
// callers rely on was a property of one compiler on one architecture rather than
// of the language (docs/audits/Code_Audit_2026-09-05.md, 3). Signed to unsigned, on the
// other hand, is defined to wrap, so the two-step conversion produces exactly the
// index the callers were already reading, and now by rule instead of by luck.
inline index_t to_idx(double pos, double h, double offset = 0.0)
{
    return static_cast<index_t>(static_cast<std::int64_t>(std::floor(pos / h - offset)));
}

namespace sol {

class state;
};
