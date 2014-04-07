#include <iostream>
#include "ABS-core/CSB/Molecular_structure_classifier.hpp"

//The particle is the default atom of ESBTL. The coordinates of the
//atom are represented using double, as defined in the EPICK kernel of
//CGAL.
#include "ABS-models/Default_atom_with_epick_traits.hpp"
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
typedef AB_model_classifier::Molecular_model                        Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model             Triangulation;

#include "ABS-core/CSB/Molecular_interface_traits.hpp"

typedef CSB::T_Molecular_interface_traits<Particle_traits>          AB_interface_traits;

typedef AB_interface_traits::Bicolor_interface_connected_component  Bicolor_interface_connected_component;

//Representation of a molecular system and of an atom in ESBTL
typedef Default_atom_with_epick_traits::Molecular_system Molecular_system;
typedef Default_atom_with_epick_traits::Atom             Atom;

//serialization and archiving
#include "ABS-core/CSB/IO/Molecular_interface_data_structures_serialization_output.hpp"
#include <boost/archive/xml_oarchive.hpp>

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

  std::vector<AB_structure_classifier::Particle> particles;
  std::vector<boost::tuple<AB_structure_classifier::Particle, AB_structure_classifier::Particle> >  contacts;

  MSC.get_contacts_at_interface(AB_label_traits::A_LABEL, AB_label_traits::B_LABEL, 
				std::back_inserter(contacts));
  Bicolor_interface_connected_component interface(AB_label_traits::A_LABEL, AB_label_traits::B_LABEL,
						  contacts.begin(), contacts.end(), MSC);

  std::ofstream out("connected_component.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  CSB::T_Molecular_interface_connected_component_serialization_output
    <Bicolor_interface_connected_component> mis(interface);
  *xml << boost::serialization::make_nvp("Molecular_interface", mis);
  delete xml;
  out.close();

  return 0;
}


