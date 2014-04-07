#include <iostream>
#include "ABS-core/CSB/Molecular_structure_classifier.hpp"

//The particle is the default atom of ESBTL. The coordinates of the
//atom are represented using double, as defined in the EPICK kernel of
//CGAL.
#include "ABS-models/Default_atom_traits.hpp"
#include "ABS-models/Particle_with_system_label_traits.hpp"

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include "ABS-models/AB_label_traits.hpp"
#include "ABS-models/Water_label_traits.hpp"
#include "ABS-models/No_label_traits.hpp"

//Instantiation of an atom with attached system's label information.
typedef T_Particle_with_system_label_traits
<Default_atom_with_epick_traits, 
 AB_label_traits, Water_label_traits, No_label_traits>              Particle_traits;
typedef CSB::T_Molecular_structure_classifier<Particle_traits>      AB_structure_classifier;
typedef AB_structure_classifier::Molecular_model_classifier         AB_model_classifier;
typedef AB_model_classifier::Alpha_complex                          Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model             Triangulation;

//Representation of a molecular system and of an atom in ESBTL
typedef Default_atom_with_epick_traits::Molecular_system Molecular_system;
typedef Default_atom_with_epick_traits::Atom             Atom;

int main(int argc, char *argv[]){

  //Input is a PDB file, followed by the two partners A and B (a
  //partner being represented by a string listing the name of the
  //chains of a protein).
  std::string file_name, partner_1, partner_2;
  if(argc < 4)
    {
      file_name = "data/3sgb.pdb";
      partner_1 = "E";
      partner_2 = "I";
    }
  else
    {
      file_name = argv[1];
      partner_1 = argv[2];
      partner_2 = argv[3];
    }

  //Instantiation of the parser of PDB file. Here, four molecular
  //systems will be constructed in this order: the first one will
  //contains all atoms in A, the second one all atoms in B, the third
  //one all the water molecules, and the fourth one all the extra
  //atoms.
  std::vector<std::string> str_systems;
  str_systems.push_back(partner_1);
  str_systems.push_back(partner_2);
  ESBTL::PDB_line_selector_chain                   sel(str_systems.begin(), str_systems.end());
  std::vector<Molecular_system>                    systems;
  ESBTL::All_atom_system_builder<Molecular_system> builder(systems,sel.max_nb_systems());
  ESBTL::read_a_pdb_file(file_name.c_str(), sel, builder, 
			 ESBTL::Accept_all_occupancy_policy< ESBTL::PDB::Line_format<> >()); 

  //Construct the alpha-complex from the atoms in the family of
  //molecular systems, with an expanded radius of 1.4 A, corresponding
  //to the Solvent Accessible Surface model. The third parameter
  //corresponds to the number of the molecular model to be used for
  //all molecular systems.
  Default_atom_with_epick_traits::Geometric_kernel::FT r = 1.4;//VdW radius;

  //classify vertices and edges in the alpha-complex
  Triangulation T;
  for(unsigned i = 0; i < systems.size(); i++)
    T.insert(systems[i].get_model(1).atoms_begin(), 
	     systems[i].get_model(1).atoms_end(), r);
  Alpha_complex A(T);
  AB_model_classifier MMC(A);
  AB_structure_classifier MSC(MMC);

  std::cout << "nb particles A: " 
	    << MSC.get_number_of_particles(AB_label_traits::A_LABEL) << std::endl;
  std::cout << "nb interface particles A with B: " 
	    << MSC.get_number_of_particles_at_interface(AB_label_traits::A_LABEL, 
							AB_label_traits::B_LABEL) << std::endl;
  std::cout << "nb mediated interface particles A with B: " 
	    << MSC.get_number_of_particles_at_interface(AB_label_traits::A_LABEL,
							AB_label_traits::B_LABEL,
							Water_label_traits::W_LABEL) << std::endl;
  std::cout << "nb contacts AB: " 
	    << MSC.get_number_of_contacts_at_interface(AB_label_traits::A_LABEL,
						       AB_label_traits::B_LABEL) << std::endl;
  std::cout << "nb mediated contacts AB: " 
	    << MSC.get_number_of_contacts_at_interface(AB_label_traits::A_LABEL,
						       AB_label_traits::B_LABEL,
						       Water_label_traits::W_LABEL) << std::endl;
  return 0;
}

