#include <iostream>

//Geometry
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
typedef CGAL::Exact_predicates_inexact_constructions_kernel    K;

//Biological data structures 
#include <ESBTL/molecular_system.h>
#include <ESBTL/default.h>
typedef ESBTL::Molecular_system<ESBTL::Default_system_items, 
				K::Point_3>                  Molecular_system;
typedef Molecular_system::Atom                               Atom;

//Alpha Complex
#include "CSB/Atom_representation_for_molecular_system.hpp"
#include "CSB/Alpha_complex_of_molecular_complex_traits.hpp"

using namespace CSB;
typedef T_Atom_representation_for_molecular_system<Atom>           Atom_rep;
typedef T_Alpha_complex_of_molecular_complex_traits<Atom_rep>      AKMIT;

typedef AKMIT::Alpha_complex                                       Alpha_complex;
typedef AKMIT::Construct_alpha_complex_of_molecular_complex        Construct_alpha_complex_of_molecular_complex;

int main(int argc, char *argv[]){

  if(argc < 2)
      return -1;
  
  ESBTL::PDB_line_selector       sel;
  std::vector<Molecular_system>  systems;
  ESBTL::All_atom_system_builder<Molecular_system> builder(systems,sel.max_nb_systems());
  ESBTL::read_a_pdb_file(argv[1], sel, builder, 
			 ESBTL::Accept_none_occupancy_policy< ESBTL::PDB::Line_format<> >()); 

  Alpha_complex A;
  Construct_alpha_complex_of_molecular_complex()(systems[0].get_model(1).atoms_begin(), 
						 systems[0].get_model(1).atoms_end(),
						 A, 1.4);

  std::cout << "Number of vertices in alpha-complex: " << A.number_of_vertices() << std::endl;
  
  return 0;
}

