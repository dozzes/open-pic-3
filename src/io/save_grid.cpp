#include "io/save_grid.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

// ParticleGroups keeps a group's charge as Z and its mass as A, both in proton
// units (see engine_mass_mp in sim/lib/groups/init_particles.lua), so the mass
// per unit charge a dump needs is A*m_p/Z in grams.
double mass_per_charge(const ParticleGroups::ParticleGroup& group)
{
    if (!(group.charge > 0.0))
        return group.mass * PIC::Constants::mp();
    return group.mass * PIC::Constants::mp() / group.charge;
}

// The plasma's mass per unit charge: the value every declared group shares, or
// the background's when they differ.
//
// The background is the group placed on a uniform lattice, which is the only
// placement that marks its group FlowBackground, and the schema allows exactly
// one such group (sim/lib/groups/state_schema.lua). Nothing is guessed when the
// groups agree, which is every deck of one ion species -- that is, nearly all
// of them; the warning below exists for the runs that mix species, where NP
// alone does not determine a mass density and no single number can be right in
// both a proton background and a heavier cloud.
double plasma_mass_per_charge()
{
    // By id, not by name: group_names() walks a hash map, so it would make
    // "the first group" mean whichever one the hashing put in front, and the
    // fallback below would then differ between two runs of the same case.
    // The id table is in creation order, which is the order the deck declares.
    const std::vector<ParticleGroups::ParticleGroup*>& groups = ParticleGroups::groups_by_id_table();

    double background = 0.0;
    double first      = 0.0;
    bool   agree      = true;

    for (size_t i = 0; i != groups.size(); ++i) {
        if (!groups[i])
            continue;

        const double value = mass_per_charge(*groups[i]);

        if (first == 0.0)
            first = value;
        else if (std::abs(value - first) > 1e-12 * first)
            agree = false;

        if (groups[i]->boundary_kind == ParticleGroups::BoundaryKind::FlowBackground)
            background = value;
    }

    if (first == 0.0)
        return PIC::Constants::mp();

    if (agree)
        return first;

    const double chosen = (background > 0.0) ? background : first;

    static bool said = false;
    if (!said) {
        said = true;
        std::cerr << "\nWARNING: the declared particle groups do not share a mass per unit charge,\n"
                  << "         so the Ma and c_Wpi columns of the grid dumps cannot be right in\n"
                  << "         every cell: NP is the electron density and the mass density behind\n"
                  << "         it depends on which species carries it. Both columns are written\n"
                  << "         with " << chosen << " g per unit charge, the "
                  << ((background > 0.0) ? "background's" : "first declared group's")
                  << " value.\n"
                  << "         They are exact where that species carries the density and wrong by\n"
                  << "         the square root of the mass ratio inside a cloud of another.\n\n";
    }
    return chosen;
}

} // namespace

SpeciesReference dump_species_reference(const std::string& group_name)
{
    SpeciesReference species;
    species.plasma = plasma_mass_per_charge();
    species.dumped = species.plasma;

    if (group_name != ParticleGroups::all_particles_name)
        species.dumped = mass_per_charge(ParticleGroups::get_group(group_name));

    return species;
}

namespace {

// The two dumps below write one cell of memory per row, and they write it by
// index rather than by coordinate, because the numbers on a row do not share a
// location: the grid is staggered, and the cell at index (i,j,k) holds NP and
// Te at its centre, the x-components of E, UP and UE on the face at
// (i, j+1/2, k+1/2)h, their y- and z-components on the two other faces, and the
// x-component of B on the edge at (i+1/2, j, k)h with its own two siblings
// elsewhere (the centering tables in core/gather_scatter.h). One index triple
// names the cell that owns all of them and no point that any of them is at.
//
// Which is why there are no |UP|, |B| and |E| columns here any more. Until
// 2026-09-08 each was the root of the sum of the squares of three components
// taken from three points half a cell apart, so the column was not the length
// of any vector the run ever had -- it was wrong to first order in h wherever
// the field varied, which is everywhere these dumps are opened for
// (docs/audits/Code_Audit_2026-09-05.md, 3). A modulus needs all three components at
// one point, which means interpolating them there first, and that is what the
// dump written for reading already does (save_subgrid in io/save_grid.h). A
// dump written for debugging shows what is in memory; a derived number
// alongside raw components, computed by a rule the reader cannot apply to the
// columns next to it, would only invite the comparison that misleads.
const char* const raw_dump_header = "i\tj\tk\tNP\tUPx\tUPy\tUPz\tBx\tBy\tBz\tEx\tEy\tEz\tTe_K\n";

// Te is in kelvin and its column says so, for the reason the readable dump's
// does (io/save_grid.h): a file written before 2026-09-07 must not be readable
// as one written after.
void write_raw_dump_row(std::ostream& out, index_t i, index_t j, index_t k, const Grid::NodeType& c)
{
    out << i << '\t' << j << '\t' << k << '\t' << c.NP << '\t' << c.UP.x << '\t' << c.UP.y << '\t' << c.UP.z << '\t'
        << c.B.x << '\t' << c.B.y << '\t' << c.B.z << '\t' << c.E.x << '\t' << c.E.y << '\t' << c.E.z << '\t' << c.Te
        << '\n';
}

} // namespace

void save_grid_node(const std::string& prefix, const Grid& grid)
{
    using namespace PIC;

    std::string   f_name = create_out_file_name(prefix, "grd_nodes_", PIC::Config::current_time_step());
    std::ofstream ofsg(f_name.c_str());
    ofsg << raw_dump_header;

    for (index_t i = 0; i != grid.size_x(); ++i)
        for (index_t j = 0; j != grid.size_y(); ++j)
            for (index_t k = 0; k != grid.size_z(); ++k)
                write_raw_dump_row(ofsg, i, j, k, grid(i, j, k));
}

void save_raw_grid(const Grid& grid)
{
    for (index_t k = 0; k != grid.size_z(); ++k) {
        std::string   f_name = fmt::format("gridz_{}_{}.dat", k, PIC::Config::current_time_step());
        std::ofstream ofsg(f_name.c_str());
        ofsg << raw_dump_header;

        for (index_t i = 0; i != grid.size_x(); ++i)
            for (index_t j = 0; j != grid.size_y(); ++j)
                write_raw_dump_row(ofsg, i, j, k, grid(i, j, k));
    }
}
