// Checks that each finder of the package Fixed_radius_near_neighbors declares what the concept
// FixedRadiusNearNeighbors requires.
// The grid is tested against the n(n-1)/2 pairs in test_fixed_radius_near_neighbors_grid.cpp, the brute
// force in test_fixed_radius_near_neighbors_brute_force.cpp.
// The kd-tree in test_fixed_radius_near_neighbors_kd_tree.cpp, the Verlet list along a sequence of
// small random displacements in test_fixed_radius_near_neighbors_Verlet_list.cpp.

#include <SBL/GT/Fixed_radius_near_neighbors.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_brute_force.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_grid.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_kd_tree.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_Verlet_list.hpp>

static_assert(SBL::GT::FixedRadiusNearNeighbors<SBL::GT::T_Fixed_radius_near_neighbors_brute_force<double>, double>);
static_assert(SBL::GT::FixedRadiusNearNeighbors<SBL::GT::T_Fixed_radius_near_neighbors_grid<double>, double>);
static_assert(SBL::GT::FixedRadiusNearNeighbors<SBL::GT::T_Fixed_radius_near_neighbors_kd_tree<double>, double>);
static_assert(SBL::GT::FixedRadiusNearNeighbors<SBL::GT::T_Fixed_radius_near_neighbors_Verlet_list<double>, double>);
static_assert(SBL::GT::FixedRadiusNearNeighbors<SBL::GT::T_Fixed_radius_near_neighbors_Verlet_list<double, SBL::GT::T_Fixed_radius_near_neighbors_kd_tree<double>>, double>);
static_assert(SBL::GT::FixedRadiusNearNeighbors<SBL::GT::T_Fixed_radius_near_neighbors_Verlet_list<double, SBL::GT::T_Fixed_radius_near_neighbors_brute_force<double>>, double>);

int main(void) {
    return 0;
}
