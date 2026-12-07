// Prints the pairs of atoms closer than 3 angstroms: the heavy atoms of the first two residues of
// pentaalanine (data/pdb/ala5.pdb of the package Molecular_potential_energy). Then, with a predicate, tests
// whether two atoms of distinct residues are closer than 2 angstroms, and with a visitor, sums a
// Lennard-Jones energy over the pairs closer than 8 angstroms.

#include <SBL/GT/Fixed_radius_near_neighbors.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_grid.hpp>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

using Point = SBL::GT::T_Point_xyz<double>;

// The Lennard-Jones energy of two atoms at the squared distance d2, with the same parameters for all
// the atoms (sigma = 3.4 angstroms, epsilon = 0.1 kcal/mol)
static double LJ_term(double d2) {
    const double sigma2 = 3.4 * 3.4, epsilon = 0.1;
    const double s6 = (sigma2 / d2) * (sigma2 / d2) * (sigma2 / d2);
    return 4 * epsilon * (s6 * s6 - s6);
}

int main(void) {
    const std::vector<std::string> names = {"N1", "CA1", "CB1", "C1", "O1", "N2", "CA2", "CB2", "C2", "O2"};
    const std::vector<Point> points = {{-0.677, -1.230, -0.491}, {-0.001, 0.064, -0.491}, {-0.509, 0.856, 0.727},
                                       {1.499, -0.110, -0.491},  {2.065, -0.922, 0.251},  {2.311, 0.711, -1.400},
                                       {3.700, 0.321, -1.173},   {4.079, -0.705, -2.254}, {4.606, 1.529, -1.169},
                                       {4.515, 2.421, -2.021}};

    // The pairs (i, j), i < j, of atoms closer than 3 angstroms
    SBL::GT::T_Fixed_radius_near_neighbors_grid<double> finder;
    for (const auto &[i, j] : finder(points, 3.)) {
        const double dx = points[i].x() - points[j].x(), dy = points[i].y() - points[j].y(), dz = points[i].z() - points[j].z();
        std::cout << names[i] << " " << names[j] << " " << std::sqrt(dx * dx + dy * dy + dz * dz) << std::endl;
    }

    // The points 0, ..., 4 are the atoms of the residue 1, the points 5, ..., 9 those of the residue 2
    auto point_at = [&](std::size_t i) { return points[i]; };

    // With a predicate: is there a pair of atoms of distinct residues closer than 2 angstroms? The traversal
    // stops at the first one
    auto predicate = [](unsigned i, unsigned j, double) { return i < 5 && j >= 5; };
    const bool found = finder.any_pair(points.size(), 2., point_at, predicate);
    std::cout << "pair of distinct residues closer than 2 A: " << (found ? "yes" : "no") << std::endl;

    // With a visitor: the Lennard-Jones energy of the pairs of atoms of distinct residues closer than 8
    // angstroms, but those closer than 3 angstroms (the covalent neighbours across the peptide bond)
    double energy = 0.;
    unsigned number_of_terms = 0;
    auto visitor = [&](unsigned i, unsigned j, double d2) {
        if (i < 5 && j >= 5 && d2 >= 3. * 3.) {
            energy += LJ_term(d2);
            ++number_of_terms;
        }
    };
    finder.for_each_pair(points.size(), 8., point_at, visitor);
    std::cout << "Lennard-Jones energy between the residues: " << energy << " kcal/mol (" << number_of_terms << " pairs)" << std::endl;
    return 0;
}
