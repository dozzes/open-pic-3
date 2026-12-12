#pragma once

#include "grid/grid_filters.h"
#include "core/gather_scatter.h"
#include "particles/particle_groups.h"
#include "config/constants.h"
#include "io/io_utilities.h"
#include "util/cache_line.h"

#include <omp.h>
#include <cstdio>
#include <vector>
#include <string>

// The species a dump's Alfven speed and inertial length are written with.
//
// Both are properties of a mass density, and the grid does not carry one. The
// scatter multiplies every particle's weight by its group's charge
// (scatter_particle_std in core/gather_scatter.cpp), so NP is the electron
// density n_e = sum_s Z_s n_s; the mass density behind it,
// sum_s n_s m_s, equals NP times m/Z whenever every species shares that ratio
// and is not determined by NP at all when they do not. Mass per unit charge is
// therefore the one number that turns this grid's NP into the two speeds, and
// it is what a dump has to be handed instead of assuming a proton.
//
// The two members are different numbers because the two columns divide by
// different densities. Ma is a group's velocity against the Alfven speed of the
// whole plasma, which is built from the main grid's NP; c/w_pi is the inertial
// length of the plasma the file is a dump of, which is built from its own NP.
struct SpeciesReference
{
    double plasma; // grams per unit charge, every species together (Ma)
    double dumped; // grams per unit charge of this file's species (c_Wpi)
};

// The pair above for one dump, exact when every declared group shares a mass
// per charge. When they do not it takes the background's and says so once in
// the run log: no single number can be right in both a proton background and an
// aluminium cloud, and a column that quietly picks one is worse than a column
// that says which.
SpeciesReference dump_species_reference(const std::string& group_name);

template <class GridT, class DensGridT, class PointFilterFoT>
void save_subgrid(const GridT&               grid,
                  const DensGridT&           dens_grid,
                  const PointFilterFoT&      point_filter,
                  const SpeciesReference&    species)
{
    using namespace PIC;

    std::string fileName = create_out_file_name(point_filter.name(), "grd", PIC::Config::current_time_step());

    FILE* fout = fopen(fileName.c_str(), "w");
    if (!fout) {
        std::cerr << "can't save data: " << fileName << std::endl;
        return;
    }

    // Every column but one is dimensionless, divided by the run's own scale.
    // Te is the exception and is named for it: it is written in kelvin, the
    // unit it is held in and the unit the node and raw dumps have always used
    // (save_grid.cpp). Until 2026-09-07 it was divided by Spitzer_Te_ref, which
    // is not a temperature scale but the reference of the resistivity law, so
    // the column meant different things in two decks of one comparison series
    // and was inf or NaN in every deck that sets a constant resistivity, where
    // that reference is zero. The name carries the unit so that a file written
    // before that date cannot be read as one written after.
    const char* the_header = "X\tY\tZ\t"
                             "NP\t"
                             "B\tBx\tBy\tBz\t"
                             "E\tEx\tEy\tEz\tdiv(E)\t"
                             "UP\tUPx\tUPy\tUPz\tMa\t"
                             "UE\tUEx\tUEy\tUEz\tTe_K\tc_Wpi\n";

    fputs(the_header, fout);

    const double h = grid.step();
    const double L = Config::L_scale();
    const double U = Config::U_scale();
    const double N = Config::N_scale();
    const double E = Config::E_scale();
    const double B = Config::B_scale();

    const index_t m  = 1;
    const long    nx = (long)(grid.size_x() - m);
    const long    ny = (long)(grid.size_y() - m);
    const long    nz = (long)(grid.size_z() - m);

    // Per-node gather (from_grid_to_point + 6x gather_vector for div(E)) dominates the
    // cost, not the I/O itself: format in parallel into per-thread buffers, then do the
    // actual (sequential, order-preserving) file write once, outside the parallel region.
    // A string's size lives in the object and changes on every append, so each
    // thread's string sits on lines of its own.
    const int                          max_threads = omp_get_max_threads();
    std::vector<PerThread<std::string>> thread_bufs(max_threads);

#pragma omp parallel
    {
        const int    tid = omp_get_thread_num();
        std::string& buf = thread_bufs[tid].value;
        char         line[512];

#pragma omp for collapse(3) schedule(static)
        for (long i = (long)m; i < nx; ++i)
            for (long j = (long)m; j < ny; ++j)
                for (long k = (long)m; k < nz; ++k) {
                    DblVector node(i * 1.0, 1.0 * j * 1.0, k * 1.0);
                    DblVector point(i * h, j * h, k * h);

                    if (point_filter(node, point)) {
                        typename GridT::NodeType point_val;
                        from_grid_to_point(grid, point, point_val);

                        typename DensGridT::NodeType dgNode;
                        dgNode.NP = gather_scalar<PIC::CellCentering>(dens_grid, point, &DensGridT::NodeType::NP);

                        gather_face(dens_grid, point, &DensGridT::NodeType::UP, dgNode.UP);

                        const double vA =
                            point_val.B.abs() / sqrt(4 * Constants::pi() * point_val.NP * species.plasma);

                        const double d    = 0.5 * h;
                        const double Ex_r = gather_vector<PIC::FaceXCentering>(
                            grid, point.x + d, point.y, point.z, &GridT::NodeType::E, &DblVector::x);
                        const double Ex_l = gather_vector<PIC::FaceXCentering>(
                            grid, point.x - d, point.y, point.z, &GridT::NodeType::E, &DblVector::x);

                        const double Ey_r = gather_vector<PIC::FaceYCentering>(
                            grid, point.x, point.y + d, point.z, &GridT::NodeType::E, &DblVector::y);
                        const double Ey_l = gather_vector<PIC::FaceYCentering>(
                            grid, point.x, point.y - d, point.z, &GridT::NodeType::E, &DblVector::y);

                        const double Ez_r = gather_vector<PIC::FaceZCentering>(
                            grid, point.x, point.y, point.z + d, &GridT::NodeType::E, &DblVector::z);
                        const double Ez_l = gather_vector<PIC::FaceZCentering>(
                            grid, point.x, point.y, point.z - d, &GridT::NodeType::E, &DblVector::z);

                        const double divE = (L / E) * ((Ex_r - Ex_l) + (Ey_r - Ey_l) + (Ez_r - Ez_l)) / h;

                        // w_pi^2 = 4 pi n_i Z^2 e^2 / m_i, and NP is Z n_i, so
                        // one power of Z cancels and what is left is the mass
                        // per unit charge above. The result is divided by L
                        // like every other length in the file; it was written
                        // in centimetres next to coordinates in units of L
                        // until 2026-09-07, which made the one column of this
                        // dump that is a length incomparable with its own axes.
                        const double Wpi   = 2.0 * Constants::e() * sqrt(Constants::pi() * dgNode.NP / species.dumped);
                        const double c_Wpi = (Wpi > 1e-20) ? (Constants::c() / Wpi) : 0.0;

                        const int len = snprintf(line,
                                sizeof(line),
                                "%e\t%e\t%e\t" /* point.x/L, point.y/L, point.z/L */
                                "%e\t"         /* dgNode.NP/N */
                                "%e\t"         /* point_val.B.abs()/B */
                                "%e\t%e\t%e\t" /* point_val.B.x/B, point_val.B.y/B, point_val.B.z/B */
                                "%e\t"         /* point_val.E.abs()/E */
                                "%e\t%e\t%e\t" /* point_val.E.x/E, point_val.E.y/E, point_val.E.z/E */
                                "%e\t"         /* div(E)/(E/L) */
                                "%e\t"         /* dgNode.UP.abs()/U */
                                "%e\t%e\t%e\t" /* dgNode.UP.x/U, dgNode.UP.y/U, dgNode.UP.z/U */
                                "%e\t"         /* dgNode.UP.abs()/vA */
                                "%e\t"         /* point_val.UE.abs()/U */
                                "%e\t%e\t%e\t" /* dpoint_val.UE.x/U, point_val.UE.y/U, point_val.UE.z/U */
                                "%e\t"         /* point_val.Te [K] */
                                "%e\n",        /* c_Wpi/L */
                                (point.x / L),
                                (point.y / L),
                                (point.z / L),
                                (dgNode.NP / N),
                                (point_val.B.abs() / B),
                                (point_val.B.x / B),
                                (point_val.B.y / B),
                                (point_val.B.z / B),
                                (point_val.E.abs() / E),
                                (point_val.E.x / E),
                                (point_val.E.y / E),
                                (point_val.E.z / E),
                                divE,
                                (dgNode.UP.abs() / U),
                                (dgNode.UP.x / U),
                                (dgNode.UP.y / U),
                                (dgNode.UP.z / U),
                                (dgNode.UP.abs() / vA), // Ma
                                (point_val.UE.abs() / U),
                                (point_val.UE.x / U),
                                (point_val.UE.y / U),
                                (point_val.UE.z / U),
                                (point_val.Te),
                                (c_Wpi / L));

                        buf.append(line, len);
                    }
                }
    }

    for (const PerThread<std::string>& buf : thread_bufs)
        fwrite(buf.value.data(), 1, buf.value.size(), fout);

    fclose(fout);
}

template <class GridT, class DensGridT>
void save_grid_levels(const GridT&            grid,
                      const DensGridT&        dens_grid,
                      PlainFilter&            plain_filter,
                      index_t                 from_level,
                      index_t                 to_level,
                      const SpeciesReference& species)
{
    for (index_t lv = from_level; lv != to_level; ++lv) {
        plain_filter.set_level(lv);
        save_subgrid(grid, dens_grid, plain_filter, species);
    }
}

template <class GridT, class DensGridT>
void save_grid(const GridT& grid, const DensGridT& dens_grid, const std::string& group_name)
{
    print_tm("save_grid: " + group_name);
    using namespace PIC;

    Diagnostics group_diag = save_grid_values;

    if (group_name != "all") {
        const ParticleGroups::ParticleGroup group = ParticleGroups::get_group(group_name);
        group_diag                                = group.diag;
    }

    if (group_diag & save_grid_values) {
        const SpeciesReference species = dump_species_reference(group_name);

        UserGridFilters user_grid_filters;
        for (index_t f = 0; f != user_grid_filters.size(); ++f) {
            UserGridFilter user_grid_filter(user_grid_filters.filter_names().at(f));
            save_subgrid(grid, dens_grid, user_grid_filter, species);
        }

        const size_t m = 1;

        // A direction is written either whole -- one file per level, the volume
        // sliced -- or as the single level the case named. Naming one is what a
        // long series does: only the slice through the beam is ever read back,
        // and writing the other few hundred levels of it costs more than the
        // rest of the save step put together.
        auto save_direction = [&](PlainFilter::Plain plain, index_t size, int only_level) {
            if (only_level >= 0) {
                PlainFilter grid_filter(group_name, plain, (index_t)only_level);
                save_subgrid(grid, dens_grid, grid_filter, species);
            } else {
                PlainFilter grid_filter(group_name, plain, 0);
                save_grid_levels(grid, dens_grid, grid_filter, m, size - m, species);
            }
        };

        if (Config::save_grid_x_plains())
            save_direction(PlainFilter::X, grid.size_x(), Config::save_grid_x_plain_index());

        if (Config::save_grid_y_plains())
            save_direction(PlainFilter::Y, grid.size_y(), Config::save_grid_y_plain_index());

        if (Config::save_grid_z_plains())
            save_direction(PlainFilter::Z, grid.size_z(), Config::save_grid_z_plain_index());

        if (Config::save_whole_grid()) {
            SaveAllGrid grid_filter(group_name);
            save_subgrid(grid, dens_grid, grid_filter, species);
        }
    }
}

template <class NodeT> class GridContainer;
struct Cell;
typedef GridContainer<Cell> Grid;

void save_grid_node(const std::string& prefix, const Grid& grid);
void save_raw_grid(const Grid& grid);
