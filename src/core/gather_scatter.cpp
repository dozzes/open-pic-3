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

// Each component of B sits on its own edge lattice: Bx at (f,e,e), By at
// (e,f,e), Bz at (e,e,f), where e is an integer and f a half-integer offset.
void gather_edge(const Grid& grid, const DblVector& at_point, CellVectorValue val, DblVector& ret_vec)
{
    // Every scheme but the trilinear one interpolates component by component.
    // The trilinear one shares its two per-axis weight pairs between the
    // three components instead of recomputing them.
    const ScatterAlg alg = Config::scatter_alg();
    if (alg == ScatterAlg::NGP || alg == ScatterAlg::TSC || alg == ScatterAlg::CompatibleQuadratic) {
        ret_vec.x = gather_vector<EdgeXCentering>(grid, at_point, val, &DblVector::x);
        ret_vec.y = gather_vector<EdgeYCentering>(grid, at_point, val, &DblVector::y);
        ret_vec.z = gather_vector<EdgeZCentering>(grid, at_point, val, &DblVector::z);
        return;
    }

    const double h  = grid.step();
    const double px = at_point.x, py = at_point.y, pz = at_point.z;

    // Lower stencil node and weight pair on the integer (e) and half-integer (f)
    // lattice of each axis.
    const double  inverse_h = 1.0 / h;
    const auto    wx        = cic_axis_weights(px, inverse_h);
    const auto    wy        = cic_axis_weights(py, inverse_h);
    const auto    wz        = cic_axis_weights(pz, inverse_h);
    const index_t pi_e = wx.integer_index, pi_f = wx.half_index;
    const index_t pj_e = wy.integer_index, pj_f = wy.half_index;
    const index_t pk_e = wz.integer_index, pk_f = wz.half_index;
    const double* rx_e = wx.integer_weight;
    const double* rx_f = wx.half_weight;
    const double* ry_e = wy.integer_weight;
    const double* ry_f = wy.half_weight;
    const double* rz_e = wz.integer_weight;
    const double* rz_f = wz.half_weight;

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

// Face components are dual to the edge ones: Ex at (e,f,f), Ey at (f,e,f),
// Ez at (f,f,e).
void gather_face(const Grid& grid, const DblVector& at_point, CellVectorValue val, DblVector& ret_vec)
{
    // Every scheme but the trilinear one interpolates component by component.
    // The trilinear one shares its two per-axis weight pairs between the
    // three components instead of recomputing them.
    const ScatterAlg alg = Config::scatter_alg();
    if (alg == ScatterAlg::NGP || alg == ScatterAlg::TSC || alg == ScatterAlg::CompatibleQuadratic) {
        ret_vec.x = gather_vector<FaceXCentering>(grid, at_point, val, &DblVector::x);
        ret_vec.y = gather_vector<FaceYCentering>(grid, at_point, val, &DblVector::y);
        ret_vec.z = gather_vector<FaceZCentering>(grid, at_point, val, &DblVector::z);
        return;
    }

    const double h  = grid.step();
    const double px = at_point.x, py = at_point.y, pz = at_point.z;

    // Lower stencil node and weight pair on the integer (e) and half-integer (f)
    // lattice of each axis.
    const double  inverse_h = 1.0 / h;
    const auto    wx        = cic_axis_weights(px, inverse_h);
    const auto    wy        = cic_axis_weights(py, inverse_h);
    const auto    wz        = cic_axis_weights(pz, inverse_h);
    const index_t pi_e = wx.integer_index, pi_f = wx.half_index;
    const index_t pj_e = wy.integer_index, pj_f = wy.half_index;
    const index_t pk_e = wz.integer_index, pk_f = wz.half_index;
    const double* rx_e = wx.integer_weight;
    const double* rx_f = wx.half_weight;
    const double* ry_e = wy.integer_weight;
    const double* ry_f = wy.half_weight;
    const double* rz_e = wz.integer_weight;
    const double* rz_f = wz.half_weight;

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
// accepts. It gathers the indicator of a live face through the same
// gather_component as the field itself, so the two are guaranteed to be the
// numerator and denominator of one weighted average. Multiplying a weight by
// 1.0 and adding 0.0 are exact, so this equals the sum of the live weights.
template <class Centering, class Live> double gather_live(const Grid& grid, const DblVector& at_point, Live live)
{
    return gather_component<Centering>(grid, at_point, [&](index_t i, index_t j, index_t k) {
        return live(i, j, k) ? 1.0 : 0.0;
    });
}

} // namespace

void gather_face_live_weight(const Grid&               grid,
                             const Config::Parameters& params,
                             const DblVector&          at_point,
                             DblVector&                ret_weight)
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
    val_at_point.NP = gather_center(grid, vec_to_point, &Cell::NP);
    val_at_point.Te = gather_center(grid, vec_to_point, &Cell::Te);

    gather_edge(grid, vec_to_point, &Cell::B, val_at_point.B);

    gather_face(grid, vec_to_point, &Cell::E, val_at_point.E);

    gather_face(grid, vec_to_point, &Cell::UP, val_at_point.UP);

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

// Trilinear (cloud-in-cell) deposition on the staggered grid:
//   NP   -> cell centre (i+1/2, j+1/2, k+1/2)
//   UP.x -> x face      (i,     j+1/2, k+1/2)
//   UP.y -> y face      (i+1/2, j,     k+1/2)
//   UP.z -> z face      (i+1/2, j+1/2, k)
void scatter_particle_std(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    const double h = Config::h();

    // The flat id table avoids a hash-map lookup on every particle.
    const auto&     id_table = ParticleGroups::groups_by_id_table();
    const double    q        = particle.ni * id_table[particle.group_id]->charge;
    const DblVector qv       = {q * particle.v.x, q * particle.v.y, q * particle.v.z};

    const double px = particle.r.x + dr.x;
    const double py = particle.r.y + dr.y;
    const double pz = particle.r.z + dr.z;

    // Integer- and half-offset lattices have different two-point CIC bases.
    // Treat the four deposited quantities as four exact 2x2x2 stencils rather
    // than their 3x3x3 union: this avoids writing zero-weight contributions.
    const double  inverse_h = 1.0 / h;
    const auto    wx        = cic_axis_weights(px, inverse_h);
    const auto    wy        = cic_axis_weights(py, inverse_h);
    const auto    wz        = cic_axis_weights(pz, inverse_h);
    const index_t pi_e = wx.integer_index, pi_f = wx.half_index;
    const index_t pj_e = wy.integer_index, pj_f = wy.half_index;
    const index_t pk_e = wz.integer_index, pk_f = wz.half_index;
    if (pi_e >= grid.size_x() - 1 || pi_f >= grid.size_x() - 1 || pj_e >= grid.size_y() - 1 || pj_f >= grid.size_y() - 1
        || pk_e >= grid.size_z() - 1 || pk_f >= grid.size_z() - 1)
        return;

    const double* rx_e = wx.integer_weight;
    const double* rx_f = wx.half_weight;
    const double* ry_e = wy.integer_weight;
    const double* ry_f = wy.half_weight;
    const double* rz_e = wz.integer_weight;
    const double* rz_f = wz.half_weight;

    const size_t stride_y      = grid.size_z();
    const size_t stride_x      = static_cast<size_t>(grid.size_y()) * stride_y;
    const auto   stencil_index = [stride_x, stride_y](size_t base, int di, int dj, int dk) {
        return base + static_cast<size_t>(di) * stride_x + static_cast<size_t>(dj) * stride_y + static_cast<size_t>(dk);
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
                const double w    = wxy * rz_f[dk];
                Density&     cell = grid.raw_get_unchecked(stencil_index(upx_base, di, dj, dk));
                cell.UP.x += qv.x * w;
                cell.UP_NP.x += q * w;
            }
        }

    for (int di = 0; di < 2; ++di)
        for (int dj = 0; dj < 2; ++dj) {
            const double wxy = rx_f[di] * ry_e[dj];
            for (int dk = 0; dk < 2; ++dk) {
                const double w    = wxy * rz_f[dk];
                Density&     cell = grid.raw_get_unchecked(stencil_index(upy_base, di, dj, dk));
                cell.UP.y += qv.y * w;
                cell.UP_NP.y += q * w;
            }
        }

    for (int di = 0; di < 2; ++di)
        for (int dj = 0; dj < 2; ++dj) {
            const double wxy = rx_f[di] * ry_f[dj];
            for (int dk = 0; dk < 2; ++dk) {
                const double w    = wxy * rz_e[dk];
                Density&     cell = grid.raw_get_unchecked(stencil_index(upz_base, di, dj, dk));
                cell.UP.z += qv.z * w;
                cell.UP_NP.z += q * w;
            }
        }
}

// Nearest-grid-point deposition. Each scalar or vector component goes to the
// nearest point of its own lattice: NP -> [HHH], UPx -> [FHH], UPy -> [HFH],
// UPz -> [HHF]. One common cell for all four would shift the face moments by
// h/2 and would not be the adjoint of the NGP gather.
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

namespace {

// Quadratic deposition shared by TSC and CompatibleQuadratic. Each moment is
// deposited on the lattice its field or velocity is gathered from, with the
// weights of that gather, which makes the two an adjoint pair away from the
// walls. NP is quadratic along all three axes under both schemes; the face
// moments use face_factor.
template <class AxisFactor>
void deposit_quadratic(const Particle& particle, DensityGrid& grid, const DblVector& position, AxisFactor face_factor)
{
    const double h = Config::h();

    const auto&     id_table = ParticleGroups::groups_by_id_table();
    const double    q        = particle.ni * id_table[particle.group_id]->charge;
    const DblVector qv       = {q * particle.v.x, q * particle.v.y, q * particle.v.z};

    const auto density =
        quadratic_stencil(position, h, CellCentering::x(), CellCentering::y(), CellCentering::z(), TscAxis{});
    for_each_stencil_node(grid, density, [&](index_t i, index_t j, index_t k, double wx, double wy, double wz) {
        const double w = wx * wy * wz;
        grid(i, j, k).NP += q * w;
    });

    const auto deposit_face = [&](double ox, double oy, double oz, double DblVector::* comp, double qv_comp) {
        const auto face = quadratic_stencil(position, h, ox, oy, oz, face_factor);
        for_each_stencil_node(grid, face, [&](index_t i, index_t j, index_t k, double wx, double wy, double wz) {
            const double w    = wx * wy * wz;
            Density&     node = grid(i, j, k);
            node.UP.*comp += qv_comp * w;
            node.UP_NP.*comp += q * w;
        });
    };
    deposit_face(FaceXCentering::x(), FaceXCentering::y(), FaceXCentering::z(), &DblVector::x, qv.x);
    deposit_face(FaceYCentering::x(), FaceYCentering::y(), FaceYCentering::z(), &DblVector::y, qv.y);
    deposit_face(FaceZCentering::x(), FaceZCentering::y(), FaceZCentering::z(), &DblVector::z, qv.z);
}

} // namespace

void scatter_particle_tsc(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    deposit_quadratic(particle, grid, particle.r + dr, TscAxis{});
}

// CompatibleQuadratic also deposits the particle's mass on the corner lattice
// of the mass-coupled Pair2 operator (core/particle_mass_coupling.h).
void scatter_particle_compatible(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    const DblVector position = particle.r + dr;
    const auto&     id_table = ParticleGroups::groups_by_id_table();
    ParticleMass::deposit(grid, position, particle.ni * id_table[particle.group_id]->charge);
    deposit_quadratic(particle, grid, position, CompatibleAxis{});
}

} // namespace PIC
