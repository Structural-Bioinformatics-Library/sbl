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

#include "ABS-core/CSB/IO/Molecular_interface_data_structures_serialization_output.hpp"
#include "ABS-core/CSB/Molecular_interface_builder.hpp"

//Instantiation of an atom with attached system's label information.
typedef T_Particle_with_system_label_traits
<Default_atom_with_epick_traits, 
 AB_label_traits, Water_label_traits, No_label_traits>              Particle_traits;

typedef CSB::T_Molecular_structure_classifier<Particle_traits>      AB_structure_classifier;
typedef AB_structure_classifier::Molecular_model_classifier         AB_model_classifier;
typedef AB_model_classifier::Molecular_model                        Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model             Triangulation;


typedef CSB::T_Molecular_interface_builder<Particle_traits>         AB_interface_builder;

typedef AB_interface_builder::Bicolor_interface  Bicolor_interface;
typedef AB_interface_builder::Mediated_interface Mediated_interface;
typedef AB_interface_builder::Tricolor_interface Tricolor_interface;

//Representation of a molecular system and of an atom in ESBTL
typedef Default_atom_with_epick_traits::Molecular_system Molecular_system;
typedef Default_atom_with_epick_traits::Atom             Atom;




//serialization and archiving
#include <boost/archive/xml_oarchive.hpp>

int main(int argc, char *argv[]){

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
  std::vector<std::string> str_systems;
  str_systems.push_back(partner_1);
  str_systems.push_back(partner_2);
  ESBTL::PDB_line_selector_chain                   sel(str_systems.begin(), str_systems.end());
  std::vector<Molecular_system>                    systems;
  ESBTL::All_atom_system_builder<Molecular_system> builder(systems,sel.max_nb_systems());
  ESBTL::read_a_pdb_file(file_name.c_str(), sel, builder, 
			 ESBTL::Accept_all_occupancy_policy< ESBTL::PDB::Line_format<> >()); 

  Default_atom_with_epick_traits::Geometric_kernel::FT r = 1.4;//VdW radius;

  //classify vertices and edges in the alpha-complex
  Triangulation T;
  for(unsigned i = 0; i < systems.size(); i++)
    T.insert(systems[i].get_model(1).atoms_begin(),
	     systems[i].get_model(1).atoms_end(), r);
  Alpha_complex A(T);

  AB_model_classifier MMC(A);
  AB_structure_classifier MSC(MMC);
  AB_interface_builder MIB(MSC);
  

  Bicolor_interface bicolor = MIB.get_bicolor_interface(AB_label_traits::A_LABEL,
							AB_label_traits::B_LABEL);
  Mediated_interface mediated = MIB.get_mediated_interface(AB_label_traits::A_LABEL,
							   AB_label_traits::B_LABEL,
							   Water_label_traits::W_LABEL);
  Tricolor_interface tricolor = MIB.get_tricolor_interface(AB_label_traits::A_LABEL,
							   AB_label_traits::B_LABEL,
							   Water_label_traits::W_LABEL);
  
  std::ofstream out("interfaces.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  CSB::T_Bicolor_interface_serialization_output<Bicolor_interface> bi1(bicolor);
  CSB::T_Molecular_interface_serialization_output<Bicolor_interface> bi2(bicolor);
  CSB::T_Mediated_interface_serialization_output<Mediated_interface> mi1(mediated);
  CSB::T_Molecular_interface_serialization_output<Mediated_interface> mi2(mediated);
  CSB::T_Tricolor_interface_serialization_output<Tricolor_interface> ti1(tricolor);
  CSB::T_Molecular_interface_serialization_output<Tricolor_interface> ti2(tricolor);
  *xml << boost::serialization::make_nvp("Bicolor_interface_stats", bi1);
  *xml << boost::serialization::make_nvp("Bicolor_interface_details", bi2);
  *xml << boost::serialization::make_nvp("Mediated_interface_stats", mi1);
  *xml << boost::serialization::make_nvp("Mediated_interface_details", mi2);
  *xml << boost::serialization::make_nvp("Tricolor_interface_stats", ti1);
  *xml << boost::serialization::make_nvp("Tricolor_interface_details", ti2);
  delete xml;
  out.close();

  return 0;
}
