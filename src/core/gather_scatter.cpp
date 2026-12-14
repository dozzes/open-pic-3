#include "core/gather_scatter.h"
#include "core/particle_mass_coupling.h"
#include "config/config.h"
#include "lua/use_lua.h"
#include "io/io_utilities.h"
#include "particles/particle_groups.h"
#include "particles/particles.h"
#include "core/check_particle.h"
#include "core/field_solver.h" // face_has_plasma: which faces Ohm's law solved
#include "lua/call_lua_function.h"

#include <fmt/core.h>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace PIC {

namespace {

struct CicAxisWeights
{
    index_t integer_index;
    index_t half_index;
    double  integer_weight[2];
    double  half_weight[2];
};

inline CicAxisWeights cic_axis_weights(double position, double inverse_h)
{
    const double scaled       = position * inverse_h;
    const double integer_base = std::floor(scaled);
    const double half_base    = std::floor(scaled - 0.5);
    const double integer_frac = scaled - integer_base;
    const double half_frac    = scaled - (half_base + 0.5);
    return {static_cast<index_t>(integer_base),
            static_cast<index_t>(half_base),
            {1.0 - integer_frac, integer_frac},
            {1.0 - half_frac, half_frac}};
}

} // namespace

// Interpolates an edge-centered vector (B) to an arbitrary particle position.
// Each component uses a different (e,f,f)/(f,e,f)/(f,f,e) offset combination
// matching the Yee edge topology; the two weight arrays are precomputed once.
void gather_edge(const Grid& grid, const DblVector& at_point, CellVectorValue val, DblVector& ret_vec)
{
    const double h  = grid.step();
    const double px = at_point.x, py = at_point.y, pz = at_point.z;

    if (Config::scatter_alg() == ScatterAlg::NGP) {
        ret_vec.x = (grid(nearest_grid_index(px, h, EdgeXCentering::x()),
                          nearest_grid_index(py, h, EdgeXCentering::y()),
                          nearest_grid_index(pz, h, EdgeXCentering::z())).*val).x;
        ret_vec.y = (grid(nearest_grid_index(px, h, EdgeYCentering::x()),
                          nearest_grid_index(py, h, EdgeYCentering::y()),
                          nearest_grid_index(pz, h, EdgeYCentering::z())).*val).y;
        ret_vec.z = (grid(nearest_grid_index(px, h, EdgeZCentering::x()),
                          nearest_grid_index(py, h, EdgeZCentering::y()),
                          nearest_grid_index(pz, h, EdgeZCentering::z())).*val).z;
        return;
    }
    if ((Config::scatter_alg() == ScatterAlg::TSC || Config::scatter_alg() == ScatterAlg::CompatibleQuadratic)) {
        ret_vec.x = gather_vector<EdgeXCentering>(grid, at_point, val, &DblVector::x);
        ret_vec.y = gather_vector<EdgeYCentering>(grid, at_point, val, &DblVector::y);
        ret_vec.z = gather_vector<EdgeZCentering>(grid, at_point, val, &DblVector::z);
        return;
    }

    // Home cell indices for edge (offset=0) and face (offset=0.5) centerings.
    const double inverse_h = 1.0 / h;
    const auto   wx = cic_axis_weights(px, inverse_h);
    const auto   wy = cic_axis_weights(py, inverse_h);
    const auto   wz = cic_axis_weights(pz, inverse_h);
    const index_t pi_e = wx.integer_index, pi_f = wx.half_index;
    const index_t pj_e = wy.integer_index, pj_f = wy.half_index;
    const index_t pk_e = wz.integer_index, pk_f = wz.half_index;
    const double* rx_e = wx.integer_weight; const double* rx_f = wx.half_weight;
    const double* ry_e = wy.integer_weight; const double* ry_f = wy.half_weight;
    const double* rz_e = wz.integer_weight; const double* rz_f = wz.half_weight;

    // Bx: EdgeX centering (x=face/0.5, y=edge/0.0, z=edge/0.0)
    {
        double sum = 0.0;
        for (int di = 0; di < 2; ++di)
            for (int dj = 0; dj < 2; ++dj) {
                const double wxy = rx_f[di] * ry_e[dj];
                for (int dk = 0; dk < 2; ++dk)
                    sum += (grid(pi_f + di, pj_e + dj, pk_e + dk).*val).x * wxy * rz_e[dk];
            }
        ret_vec.x = sum;
    }

    // By: EdgeY centering (x=edge/0.0, y=face/0.5, z=edge/0.0)
    {
        double sum = 0.0;
        for (int di = 0; di < 2; ++di)
            for (int dj = 0; dj < 2; ++dj) {
                const double wxy = rx_e[di] * ry_f[dj];
                for (int dk = 0; dk < 2; ++dk)
                    sum += (grid(pi_e + di, pj_f + dj, pk_e + dk).*val).y * wxy * rz_e[dk];
            }
        ret_vec.y = sum;
    }

    // Bz: EdgeZ centering (x=edge/0.0, y=edge/0.0, z=face/0.5)
    {
        double sum = 0.0;
        for (int di = 0; di < 2; ++di)
            for (int dj = 0; dj < 2; ++dj) {
                const double wxy = rx_e[di] * ry_e[dj];
                for (int dk = 0; dk < 2; ++dk)
                    sum += (grid(pi_e + di, pj_e + dj, pk_f + dk).*val).z * wxy * rz_f[dk];
            }
        ret_vec.z = sum;
    }
}

// Interpolates a face-centered vector (E, UP, UE) to an arbitrary particle position.
// Offset pattern: Ex=(e,f,f), Ey=(f,e,f), Ez=(f,f,e) — dual to gather_edge.
void gather_face(const Grid& grid, const DblVector& at_point, CellVectorValue val, DblVector& ret_vec)
{
    const double h  = grid.step();
    const double px = at_point.x, py = at_point.y, pz = at_point.z;

    if (Config::scatter_alg() == ScatterAlg::NGP) {
        ret_vec.x = (grid(nearest_grid_index(px, h, FaceXCentering::x()),
                          nearest_grid_index(py, h, FaceXCentering::y()),
                          nearest_grid_index(pz, h, FaceXCentering::z())).*val).x;
        ret_vec.y = (grid(nearest_grid_index(px, h, FaceYCentering::x()),
                          nearest_grid_index(py, h, FaceYCentering::y()),
                          nearest_grid_index(pz, h, FaceYCentering::z())).*val).y;
        ret_vec.z = (grid(nearest_grid_index(px, h, FaceZCentering::x()),
                          nearest_grid_index(py, h, FaceZCentering::y()),
                          nearest_grid_index(pz, h, FaceZCentering::z())).*val).z;
        return;
    }
    if ((Config::scatter_alg() == ScatterAlg::TSC || Config::scatter_alg() == ScatterAlg::CompatibleQuadratic)) {
        ret_vec.x = gather_vector<FaceXCentering>(grid, at_point, val, &DblVector::x);
        ret_vec.y = gather_vector<FaceYCentering>(grid, at_point, val, &DblVector::y);
        ret_vec.z = gather_vector<FaceZCentering>(grid, at_point, val, &DblVector::z);
        return;
    }

    // Home cell indices for edge (offset=0) and face (offset=0.5) centerings.
    const double inverse_h = 1.0 / h;
    const auto   wx = cic_axis_weights(px, inverse_h);
    const auto   wy = cic_axis_weights(py, inverse_h);
    const auto   wz = cic_axis_weights(pz, inverse_h);
    const index_t pi_e = wx.integer_index, pi_f = wx.half_index;
    const index_t pj_e = wy.integer_index, pj_f = wy.half_index;
    const index_t pk_e = wz.integer_index, pk_f = wz.half_index;
    const double* rx_e = wx.integer_weight; const double* rx_f = wx.half_weight;
    const double* ry_e = wy.integer_weight; const double* ry_f = wy.half_weight;
    const double* rz_e = wz.integer_weight; const double* rz_f = wz.half_weight;

    // Ex: FaceX centering (x=edge/0.0, y=face/0.5, z=face/0.5)
    {
        double sum = 0.0;
        for (int di = 0; di < 2; ++di)
            for (int dj = 0; dj < 2; ++dj) {
                const double wxy = rx_e[di] * ry_f[dj];
                for (int dk = 0; dk < 2; ++dk)
                    sum += (grid(pi_e + di, pj_f + dj, pk_f + dk).*val).x * wxy * rz_f[dk];
            }
        ret_vec.x = sum;
    }

    // Ey: FaceY centering (x=face/0.5, y=edge/0.0, z=face/0.5)
    {
        double sum = 0.0;
        for (int di = 0; di < 2; ++di)
            for (int dj = 0; dj < 2; ++dj) {
                const double wxy = rx_f[di] * ry_e[dj];
                for (int dk = 0; dk < 2; ++dk)
                    sum += (grid(pi_f + di, pj_e + dj, pk_f + dk).*val).y * wxy * rz_f[dk];
            }
        ret_vec.y = sum;
    }

    // Ez: FaceZ centering (x=face/0.5, y=face/0.5, z=edge/0.0)
    {
        double sum = 0.0;
        for (int di = 0; di < 2; ++di)
            for (int dj = 0; dj < 2; ++dj) {
                const double wxy = rx_f[di] * ry_f[dj];
                for (int dk = 0; dk < 2; ++dk)
                    sum += (grid(pi_f + di, pj_f + dj, pk_e + dk).*val).z * wxy * rz_e[dk];
            }
        ret_vec.z = sum;
    }
}

namespace {

// The weight sum of gather_vector's stencil, counting only the nodes `live`
// accepts. Deliberately a line-by-line twin of gather_vector: same three
// branches, same node indices, same form factors. What it gathers is the
// indicator of a live face instead of a field component, so the two are
// guaranteed to be the numerator and denominator of one weighted average.
template <class Centering, class Live>
double gather_live(const Grid& grid, const DblVector& at_point, Live live)
{
    const double h = grid.step();

    if (Config::scatter_alg() == ScatterAlg::NGP) {
        return live(nearest_grid_index(at_point.x, h, Centering::x()),
                    nearest_grid_index(at_point.y, h, Centering::y()),
                    nearest_grid_index(at_point.z, h, Centering::z()))
                   ? 1.0
                   : 0.0;
    }

    if (Config::scatter_alg() == ScatterAlg::CompatibleQuadratic) {
        const auto pi = static_cast<long long>(std::floor(at_point.x / h - Centering::x() + 0.5));
        const auto pj = static_cast<long long>(std::floor(at_point.y / h - Centering::y() + 0.5));
        const auto pk = static_cast<long long>(std::floor(at_point.z / h - Centering::z() + 0.5));
        double     sum = 0.0;
        for (long long i = pi - 1; i <= pi + 1; ++i)
            for (long long j = pj - 1; j <= pj + 1; ++j)
                for (long long k = pk - 1; k <= pk + 1; ++k) {
                    if (i < 0 || j < 0 || k < 0 || i >= static_cast<long long>(grid.size_x())
                        || j >= static_cast<long long>(grid.size_y())
                        || k >= static_cast<long long>(grid.size_z()))
                        continue;
                    if (!live(static_cast<index_t>(i), static_cast<index_t>(j), static_cast<index_t>(k)))
                        continue;
                    sum += compatible_particle_axis(Centering::x(), (i + Centering::x()) * h - at_point.x, h)
                           * compatible_particle_axis(Centering::y(), (j + Centering::y()) * h - at_point.y, h)
                           * compatible_particle_axis(Centering::z(), (k + Centering::z()) * h - at_point.z, h);
                }
        return sum;
    }
    if ((Config::scatter_alg() == ScatterAlg::TSC || Config::scatter_alg() == ScatterAlg::CompatibleQuadratic)) {
        const auto pi = static_cast<long long>(std::floor(at_point.x / h - Centering::x() + 0.5));
        const auto pj = static_cast<long long>(std::floor(at_point.y / h - Centering::y() + 0.5));
        const auto pk = static_cast<long long>(std::floor(at_point.z / h - Centering::z() + 0.5));
        double     sum = 0.0;
        for (long long i = pi - 1; i <= pi + 1; ++i)
            for (long long j = pj - 1; j <= pj + 1; ++j)
                for (long long k = pk - 1; k <= pk + 1; ++k) {
                    if (i < 0 || j < 0 || k < 0 || i >= static_cast<long long>(grid.size_x())
                        || j >= static_cast<long long>(grid.size_y())
                        || k >= static_cast<long long>(grid.size_z()))
                        continue;
                    if (!live(static_cast<index_t>(i), static_cast<index_t>(j), static_cast<index_t>(k)))
                        continue;
                    sum += R_TSC((i + Centering::x()) * h - at_point.x, h)
                           * R_TSC((j + Centering::y()) * h - at_point.y, h)
                           * R_TSC((k + Centering::z()) * h - at_point.z, h);
                }
        return sum;
    }

    const index_t pi = to_idx(at_point.x, h, Centering::x());
    const index_t pj = to_idx(at_point.y, h, Centering::y());
    const index_t pk = to_idx(at_point.z, h, Centering::z());

    double sum = 0.0;
    for (index_t i = pi; i != pi + 2; ++i)
        for (index_t j = pj; j != pj + 2; ++j)
            for (index_t k = pk; k != pk + 2; ++k) {
                if (!live(i, j, k))
                    continue;
                sum += R((i + Centering::x()) * h - at_point.x,
                         (j + Centering::y()) * h - at_point.y,
                         (k + Centering::z()) * h - at_point.z,
                         h);
            }
    return sum;
}

} // namespace

void gather_face_live_weight(const Grid& grid, const Config::Parameters& params, const DblVector& at_point,
                             DblVector& ret_weight)
{
    // A face belongs to the two cells that share it, and the x-face of cell
    // (i,j,k) is the one it shares with (i-1,j,k) -- the same pairing Ohm's law
    // uses when it decides whether to solve that face. Index 0 has no lower
    // neighbour, so its face is never solved and never live.
    const auto live_x = [&](index_t i, index_t j, index_t k) {
        return i > 0 && face_has_plasma(grid(i, j, k), grid(i - 1, j, k), params);
    };
    const auto live_y = [&](index_t i, index_t j, index_t k) {
        return j > 0 && face_has_plasma(grid(i, j, k), grid(i, j - 1, k), params);
    };
    const auto live_z = [&](index_t i, index_t j, index_t k) {
        return k > 0 && face_has_plasma(grid(i, j, k), grid(i, j, k - 1), params);
    };

    ret_weight.x = gather_live<FaceXCentering>(grid, at_point, live_x);
    ret_weight.y = gather_live<FaceYCentering>(grid, at_point, live_y);
    ret_weight.z = gather_live<FaceZCentering>(grid, at_point, live_z);
}

double gather_center(const Grid& grid, const DblVector& at_point, CellScalarValue val)
{
    return gather_scalar<CellCentering>(grid, at_point, val);
}

void from_grid_to_point(const Grid& grid, const DblVector& vec_to_point, Grid::NodeType& val_at_point)
{
    // interpolate NP
    val_at_point.NP = gather_center(grid, vec_to_point, &Cell::NP);
    val_at_point.Te = gather_center(grid, vec_to_point, &Cell::Te);

    // interpolate B
    gather_edge(grid, vec_to_point, &Cell::B, val_at_point.B);

    // interpolate E
    gather_face(grid, vec_to_point, &Cell::E, val_at_point.E);

    // interpolate UP
    gather_face(grid, vec_to_point, &Cell::UP, val_at_point.UP);

    // interpolate UE
    gather_face(grid, vec_to_point, &Cell::UE, val_at_point.UE);
}

// Every overload below stops the run on a missing or failing callback, under
// the contract shared with the iteration hooks (lua/call_lua_function.h). The
// underlying Lua/C++ error is printed before the throw, so the exception itself
// carries only what the reader has to act on: which callback, which script.
void set_boundary_conditions(const std::string& lua_func_name)
{
    require_lua_function(lua_func_name.c_str());
}

void set_boundary_conditions(const std::string& lua_func_name, DensityGrid& dg)
{
    try {
        const ResistiveCallbackGuard closure_guard;
        // Pass dg directly, sol2 handles the reference
        ScriptBridge::Call<void>(get_lua_state(), lua_func_name, dg);
        closure_guard.verify(lua_func_name);
    } catch (const std::exception& e) {
        console_write(fmt::format("Lua error in '{}': {}\n", lua_func_name, e.what()));
        throw_lua_callback_error(lua_func_name);
    }
}

void set_boundary_conditions(const std::string& lua_func_name, DensityGrid& dg, const std::string& group_name)
{
    try {
        const ResistiveCallbackGuard closure_guard;
        ScriptBridge::Call<void>(get_lua_state(), lua_func_name, dg, group_name);
        closure_guard.verify(lua_func_name);
    } catch (const std::exception& e) {
        console_write(fmt::format("Lua error in '{}': {}\n", lua_func_name, e.what()));
        throw_lua_callback_error(lua_func_name);
    }
}

/**
 * @brief Standard particle-to-grid deposition (Scatter).
 * Matches OpenPIC Staggered C-Grid Topology:
 * - NP (Density)      -> Cell Center (i+0.5, j+0.5, k+0.5)
 * - UP.x (Velocity X) -> Face X      (i,     j+0.5, k+0.5)
 * - UP.y (Velocity Y) -> Face Y      (i+0.5, j,     k+0.5)
 * - UP.z (Velocity Z) -> Face Z      (i+0.5, j+0.5, k)
 */
void scatter_particle_std(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    const double h = Config::h();

    // Pre-calculate total charge and current components.
    // Use the flat id-table to avoid a hash-map lookup + get_instance() on every call.
    const auto&     id_table = ParticleGroups::groups_by_id_table();
    const double    q        = particle.ni * id_table[particle.group_id]->charge;
    const DblVector qv       = {q * particle.v.x, q * particle.v.y, q * particle.v.z};

    // Use new position
    const double px = particle.r.x + dr.x;
    const double py = particle.r.y + dr.y;
    const double pz = particle.r.z + dr.z;

    // Integer- and half-offset lattices have different two-point CIC bases.
    // Treat the four deposited quantities as four exact 2x2x2 stencils rather
    // than their 3x3x3 union: this avoids writing zero-weight contributions.
    const double inverse_h = 1.0 / h;
    const auto   wx = cic_axis_weights(px, inverse_h);
    const auto   wy = cic_axis_weights(py, inverse_h);
    const auto   wz = cic_axis_weights(pz, inverse_h);
    const index_t pi_e = wx.integer_index, pi_f = wx.half_index;
    const index_t pj_e = wy.integer_index, pj_f = wy.half_index;
    const index_t pk_e = wz.integer_index, pk_f = wz.half_index;
    if (pi_e >= grid.size_x() - 1 || pi_f >= grid.size_x() - 1 || pj_e >= grid.size_y() - 1
        || pj_f >= grid.size_y() - 1 || pk_e >= grid.size_z() - 1 || pk_f >= grid.size_z() - 1)
        return;

    const double* rx_e = wx.integer_weight; const double* rx_f = wx.half_weight;
    const double* ry_e = wy.integer_weight; const double* ry_f = wy.half_weight;
    const double* rz_e = wz.integer_weight; const double* rz_f = wz.half_weight;

    const size_t stride_y = grid.size_z();
    const size_t stride_x = static_cast<size_t>(grid.size_y()) * stride_y;
    const auto stencil_index = [stride_x, stride_y](size_t base, int di, int dj, int dk) {
        return base + static_cast<size_t>(di) * stride_x + static_cast<size_t>(dj) * stride_y
               + static_cast<size_t>(dk);
    };
    const size_t np_base  = grid.flat_index(pi_f, pj_f, pk_f);
    const size_t upx_base = grid.flat_index(pi_e, pj_f, pk_f);
    const size_t upy_base = grid.flat_index(pi_f, pj_e, pk_f);
    const size_t upz_base = grid.flat_index(pi_f, pj_f, pk_e);

    for (int di = 0; di < 2; ++di)
        for (int dj = 0; dj < 2; ++dj) {
            const double wxy = rx_f[di] * ry_f[dj];
            for (int dk = 0; dk < 2; ++dk)
                grid.raw_get_unchecked(stencil_index(np_base, di, dj, dk)).NP += q * wxy * rz_f[dk];
        }

    for (int di = 0; di < 2; ++di)
        for (int dj = 0; dj < 2; ++dj) {
            const double wxy = rx_e[di] * ry_f[dj];
            for (int dk = 0; dk < 2; ++dk) {
                const double w = wxy * rz_f[dk];
                Density& cell = grid.raw_get_unchecked(stencil_index(upx_base, di, dj, dk));
                cell.UP.x += qv.x * w;
                cell.UP_NP.x += q * w;
            }
        }

    for (int di = 0; di < 2; ++di)
        for (int dj = 0; dj < 2; ++dj) {
            const double wxy = rx_f[di] * ry_e[dj];
            for (int dk = 0; dk < 2; ++dk) {
                const double w = wxy * rz_f[dk];
                Density& cell = grid.raw_get_unchecked(stencil_index(upy_base, di, dj, dk));
                cell.UP.y += qv.y * w;
                cell.UP_NP.y += q * w;
            }
        }

    for (int di = 0; di < 2; ++di)
        for (int dj = 0; dj < 2; ++dj) {
            const double wxy = rx_f[di] * ry_f[dj];
            for (int dk = 0; dk < 2; ++dk) {
                const double w = wxy * rz_e[dk];
                Density& cell = grid.raw_get_unchecked(stencil_index(upz_base, di, dj, dk));
                cell.UP.z += qv.z * w;
                cell.UP_NP.z += q * w;
            }
        }
}

/**
 * Nearest-grid-point deposition on the staggered C-grid.  Each scalar or
 * vector component is assigned to the nearest point of its own lattice:
 * NP->[HHH], UPx->[FHH], UPy->[HFH], UPz->[HHF].  Using one common cell for
 * all four quantities would shift the face moments by h/2 and would not be
 * the adjoint of the NGP field gather above.
 */
void scatter_particle_ngp(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    const double h = Config::h();

    const auto&     id_table = ParticleGroups::groups_by_id_table();
    const double    q        = particle.ni * id_table[particle.group_id]->charge;
    const DblVector qv       = {q * particle.v.x, q * particle.v.y, q * particle.v.z};

    const double px = particle.r.x + dr.x;
    const double py = particle.r.y + dr.y;
    const double pz = particle.r.z + dr.z;

    const index_t ci = nearest_grid_index(px, h, CellCentering::x());
    const index_t cj = nearest_grid_index(py, h, CellCentering::y());
    const index_t ck = nearest_grid_index(pz, h, CellCentering::z());

    const index_t xi = nearest_grid_index(px, h, FaceXCentering::x());
    const index_t xj = nearest_grid_index(py, h, FaceXCentering::y());
    const index_t xk = nearest_grid_index(pz, h, FaceXCentering::z());
    const index_t yi = nearest_grid_index(px, h, FaceYCentering::x());
    const index_t yj = nearest_grid_index(py, h, FaceYCentering::y());
    const index_t yk = nearest_grid_index(pz, h, FaceYCentering::z());
    const index_t zi = nearest_grid_index(px, h, FaceZCentering::x());
    const index_t zj = nearest_grid_index(py, h, FaceZCentering::y());
    const index_t zk = nearest_grid_index(pz, h, FaceZCentering::z());

    const auto inside = [&grid](index_t i, index_t j, index_t k) {
        return i < grid.size_x() && j < grid.size_y() && k < grid.size_z();
    };
    if (!inside(ci, cj, ck) || !inside(xi, xj, xk) || !inside(yi, yj, yk) || !inside(zi, zj, zk))
        return;

    grid(ci, cj, ck).NP += q;

    Density& dx = grid(xi, xj, xk);
    dx.UP.x += qv.x;
    dx.UP_NP.x += q;

    Density& dy = grid(yi, yj, yk);
    dy.UP.y += qv.y;
    dy.UP_NP.y += q;

    Density& dz = grid(zi, zj, zk);
    dz.UP.z += qv.z;
    dz.UP_NP.z += q;
}

/**
 * Quadratic triangular-shaped-cloud deposition on the staggered C-grid.
 * Each moment is deposited on the same lattice from which its corresponding
 * field/velocity component is gathered, making the two operations an
 * adjoint pair away from physical boundaries.
 */
void scatter_particle_tsc(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    const double h = Config::h();

    const auto&     id_table = ParticleGroups::groups_by_id_table();
    const double    q        = particle.ni * id_table[particle.group_id]->charge;
    const DblVector qv       = {q * particle.v.x, q * particle.v.y, q * particle.v.z};
    const DblVector position = particle.r + dr;

    const auto deposit_scalar = [&](double ox, double oy, double oz) {
        const auto pi = static_cast<long long>(std::floor(position.x / h - ox + 0.5));
        const auto pj = static_cast<long long>(std::floor(position.y / h - oy + 0.5));
        const auto pk = static_cast<long long>(std::floor(position.z / h - oz + 0.5));
        for (long long i = pi - 1; i <= pi + 1; ++i)
            for (long long j = pj - 1; j <= pj + 1; ++j)
                for (long long k = pk - 1; k <= pk + 1; ++k) {
                    if (i < 0 || j < 0 || k < 0 || i >= static_cast<long long>(grid.size_x())
                        || j >= static_cast<long long>(grid.size_y()) || k >= static_cast<long long>(grid.size_z()))
                        continue;
                    const double w = R_TSC((i + ox) * h - position.x, h)
                                     * R_TSC((j + oy) * h - position.y, h)
                                     * R_TSC((k + oz) * h - position.z, h);
                    grid(static_cast<index_t>(i), static_cast<index_t>(j), static_cast<index_t>(k)).NP += q * w;
                }
    };

    const auto deposit_vector = [&](double ox, double oy, double oz, double DblVector::* comp, double qv_comp) {
        const auto pi = static_cast<long long>(std::floor(position.x / h - ox + 0.5));
        const auto pj = static_cast<long long>(std::floor(position.y / h - oy + 0.5));
        const auto pk = static_cast<long long>(std::floor(position.z / h - oz + 0.5));
        for (long long i = pi - 1; i <= pi + 1; ++i)
            for (long long j = pj - 1; j <= pj + 1; ++j)
                for (long long k = pk - 1; k <= pk + 1; ++k) {
                    if (i < 0 || j < 0 || k < 0 || i >= static_cast<long long>(grid.size_x())
                        || j >= static_cast<long long>(grid.size_y()) || k >= static_cast<long long>(grid.size_z()))
                        continue;
                    const double w = R_TSC((i + ox) * h - position.x, h)
                                     * R_TSC((j + oy) * h - position.y, h)
                                     * R_TSC((k + oz) * h - position.z, h);
                    Density& node = grid(static_cast<index_t>(i), static_cast<index_t>(j), static_cast<index_t>(k));
                    node.UP.*comp += qv_comp * w;
                    node.UP_NP.*comp += q * w;
                }
    };

    deposit_scalar(CellCentering::x(), CellCentering::y(), CellCentering::z());
    deposit_vector(FaceXCentering::x(), FaceXCentering::y(), FaceXCentering::z(), &DblVector::x, qv.x);
    deposit_vector(FaceYCentering::x(), FaceYCentering::y(), FaceYCentering::z(), &DblVector::y, qv.y);
    deposit_vector(FaceZCentering::x(), FaceZCentering::y(), FaceZCentering::z(), &DblVector::z, qv.z);
}

void scatter_particle_compatible(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    const double h = Config::h();

    const auto&     id_table = ParticleGroups::groups_by_id_table();
    const double    q        = particle.ni * id_table[particle.group_id]->charge;
    const DblVector qv       = {q * particle.v.x, q * particle.v.y, q * particle.v.z};
    const DblVector position = particle.r + dr;
    ParticleMass::deposit(grid,position,q);

    const auto deposit_scalar = [&](double ox, double oy, double oz) {
        const auto pi = static_cast<long long>(std::floor(position.x / h - ox + 0.5));
        const auto pj = static_cast<long long>(std::floor(position.y / h - oy + 0.5));
        const auto pk = static_cast<long long>(std::floor(position.z / h - oz + 0.5));
        const double wx[3] = {R_TSC(((pi-1) + ox) * h - position.x, h), R_TSC(((pi+0) + ox) * h - position.x, h), R_TSC(((pi+1) + ox) * h - position.x, h)};
        const double wy[3] = {R_TSC(((pj-1) + oy) * h - position.y, h), R_TSC(((pj+0) + oy) * h - position.y, h), R_TSC(((pj+1) + oy) * h - position.y, h)};
        const double wz[3] = {R_TSC(((pk-1) + oz) * h - position.z, h), R_TSC(((pk+0) + oz) * h - position.z, h), R_TSC(((pk+1) + oz) * h - position.z, h)};
        for (long long i = pi - 1; i <= pi + 1; ++i)
            for (long long j = pj - 1; j <= pj + 1; ++j)
                for (long long k = pk - 1; k <= pk + 1; ++k) {
                    if (i < 0 || j < 0 || k < 0 || i >= static_cast<long long>(grid.size_x())
                        || j >= static_cast<long long>(grid.size_y()) || k >= static_cast<long long>(grid.size_z()))
                        continue;
                    const double w = wx[i-pi+1]
                                     * wy[j-pj+1]
                                     * wz[k-pk+1];
                    grid(static_cast<index_t>(i), static_cast<index_t>(j), static_cast<index_t>(k)).NP += q * w;
                }
    };

    const auto deposit_vector = [&](double ox, double oy, double oz, double DblVector::* comp, double qv_comp) {
        const auto pi = static_cast<long long>(std::floor(position.x / h - ox + 0.5));
        const auto pj = static_cast<long long>(std::floor(position.y / h - oy + 0.5));
        const auto pk = static_cast<long long>(std::floor(position.z / h - oz + 0.5));
        const double wx[3] = {compatible_particle_axis(ox, ((pi-1) + ox) * h - position.x, h), compatible_particle_axis(ox, ((pi+0) + ox) * h - position.x, h), compatible_particle_axis(ox, ((pi+1) + ox) * h - position.x, h)};
        const double wy[3] = {compatible_particle_axis(oy, ((pj-1) + oy) * h - position.y, h), compatible_particle_axis(oy, ((pj+0) + oy) * h - position.y, h), compatible_particle_axis(oy, ((pj+1) + oy) * h - position.y, h)};
        const double wz[3] = {compatible_particle_axis(oz, ((pk-1) + oz) * h - position.z, h), compatible_particle_axis(oz, ((pk+0) + oz) * h - position.z, h), compatible_particle_axis(oz, ((pk+1) + oz) * h - position.z, h)};
        // The face component's own axis has the linear weight, one of whose
        // three nodes is always zero. Adding an exact zero changes no node,
        // so that plane is skipped: 18 nodes per component instead of 27.
        for (long long i = pi - 1; i <= pi + 1; ++i) {
            if (wx[i-pi+1] == 0.0)
                continue;
            for (long long j = pj - 1; j <= pj + 1; ++j) {
                if (wy[j-pj+1] == 0.0)
                    continue;
                for (long long k = pk - 1; k <= pk + 1; ++k) {
                    if (wz[k-pk+1] == 0.0)
                        continue;
                    if (i < 0 || j < 0 || k < 0 || i >= static_cast<long long>(grid.size_x())
                        || j >= static_cast<long long>(grid.size_y()) || k >= static_cast<long long>(grid.size_z()))
                        continue;
                    const double w = wx[i-pi+1]
                                     * wy[j-pj+1]
                                     * wz[k-pk+1];
                    Density& node = grid(static_cast<index_t>(i), static_cast<index_t>(j), static_cast<index_t>(k));
                    node.UP.*comp += qv_comp * w;
                    node.UP_NP.*comp += q * w;
                }
            }
        }
    };

    deposit_scalar(CellCentering::x(), CellCentering::y(), CellCentering::z());
    deposit_vector(FaceXCentering::x(), FaceXCentering::y(), FaceXCentering::z(), &DblVector::x, qv.x);
    deposit_vector(FaceYCentering::x(), FaceYCentering::y(), FaceYCentering::z(), &DblVector::y, qv.y);
    deposit_vector(FaceZCentering::x(), FaceZCentering::y(), FaceZCentering::z(), &DblVector::z, qv.z);
}

} // end of namespace PIC
