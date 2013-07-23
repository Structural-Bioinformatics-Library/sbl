#include <iostream>

//Geometry
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
typedef CGAL::Exact_predicates_inexact_constructions_kernel    K;

//Biological data structures 
#include <ESBTL/molecular_system.h>
#include <ESBTL/default.h>
#include "AB_label_traits.hpp"
#include "Water_label_traits.hpp"
typedef ESBTL::Molecular_system<ESBTL::Default_system_items, 
				K::Point_3>                  Molecular_system;
typedef Molecular_system::Atom                               Atom;

//parsing a PDB file
typedef std::vector<Molecular_system>                        Molecular_system_vector;
typedef ESBTL::All_atom_system_builder<Molecular_system>     All_atom_system_builder;
typedef ESBTL::PDB::Line_format<>                            PDB_line_format;
typedef ESBTL::Accept_none_occupancy_policy<PDB_line_format> Accept_none_occupancy_policy;
//one predicate per primitive type
typedef ESBTL::Generic_line_selector
<AB_label_traits<>::Select_by_primitive_label,
 AB_label_traits<>::Select_by_primitive_label,
 Water_label_traits<>::Select_by_primitive_label>            ABW_line_selector;


//Interface Classification
#include "CSB/Atom_representation_for_molecular_interface.hpp"
#include "CSB/Alpha_complex_of_molecular_complex_traits.hpp"
#include "CSB/Molecular_interface_classifier.hpp"

using namespace CSB;
typedef T_Atom_representation_for_molecular_interface
<Atom, AB_label_traits<>, Water_label_traits<> >               Atom_rep;
typedef T_Alpha_complex_of_molecular_complex_traits<Atom_rep>  AKMIT;

typedef AKMIT::Construct_alpha_complex_of_molecular_complex    Construct_alpha_complex_of_molecular_complex;
typedef AKMIT::Alpha_complex                                   Alpha_complex;

typedef T_Molecular_interface_classifier<AKMIT>                Molecular_interface_classifier;

int main(int argc, char *argv[]){

  if(argc < 4)
      return -1;
  
  AB_label_traits<>::Select_by_primitive_label select_A(argv[2]);
  AB_label_traits<>::Select_by_primitive_label::add_system_index(1, AB_label_traits<>::A_TYPE);
  AB_label_traits<>::Select_by_primitive_label select_B(argv[3]);
  AB_label_traits<>::Select_by_primitive_label::add_system_index(2, AB_label_traits<>::B_TYPE);
  Water_label_traits<>::Select_by_primitive_label select_W;
  Water_label_traits<>::Select_by_primitive_label::add_system_index(3, Water_label_traits<>::W_TYPE);
  ABW_line_selector sel(select_A, select_B, select_W);
  Molecular_system_vector systems;

  All_atom_system_builder builder(systems,
				  ABW_line_selector::max_nb_systems());//+1 for extra atoms
  ESBTL::read_a_pdb_file(argv[1], sel, builder, Accept_none_occupancy_policy()); 

  //create the alpha-complex
  K::FT r = 1.4;//VdW radius
  Alpha_complex A;
  Construct_alpha_complex_of_molecular_complex()(systems.begin(), systems.end(), 1, A, r);

  //classify edges in the alpha-complex
  Molecular_interface_classifier MIC(A);
  std::cout << "number of AB edges in AB: " 
  	    << MIC.get_number_of_edges_at_bicolor_interface(AB_label_traits<>::A_TYPE,
							    AB_label_traits<>::B_TYPE) 
  	    << std::endl;
  std::cout << "number of edges in AW-BW: " 
  	    << MIC.get_number_of_edges_at_mediated_interface(AB_label_traits<>::A_TYPE,
							     AB_label_traits<>::B_TYPE,
							     Water_label_traits<>::W_TYPE) 
  	    << std::endl;
  std::cout << "number of edges in ABW: " 
  	    << MIC.get_number_of_edges_at_tricolor_interface(AB_label_traits<>::A_TYPE,
							     AB_label_traits<>::B_TYPE,
							     Water_label_traits<>::W_TYPE) 
  	    << std::endl;
  return 0;
}

