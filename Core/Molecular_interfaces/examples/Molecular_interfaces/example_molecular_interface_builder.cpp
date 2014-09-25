#include <iostream>
#include <SBL/CSB/Molecular_structure_classifier.hpp>

//The particle is the default atom of ESBTL. The coordinates of the
//atom are represented using double, as defined in the EPICK kernel of
//CGAL.
#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/No_label_traits.hpp>

#include <SBL/IO/Molecular_interface_data_structures_serialization_output.hpp>
#include <SBL/CSB/Molecular_interface_builder.hpp>

//Instantiation of an atom with attached system's label information.
typedef SBL::Models::T_Particle_with_system_label_traits
<SBL::Models::Default_atom_with_epick_traits, 
 SBL::Models::AB_label_traits, SBL::Models::Water_label_traits,SBL::Models:: No_label_traits>              Particle_traits;

typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits>      AB_structure_classifier;
typedef AB_structure_classifier::Molecular_model_classifier         AB_model_classifier;
typedef AB_model_classifier::Molecular_model                        Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model             Triangulation;


typedef SBL::CSB::T_Molecular_interface_builder<Particle_traits>    AB_interface_builder;

typedef AB_interface_builder::Bicolor_interface  Bicolor_interface;
typedef AB_interface_builder::Mediated_interface Mediated_interface;
typedef AB_interface_builder::Tricolor_interface Tricolor_interface;

//Representation of a molecular system and of an atom in ESBTL
typedef SBL::Models::Default_atom_with_epick_traits::Molecular_system Molecular_system;
typedef SBL::Models::Default_atom_with_epick_traits::Atom             Atom;




//serialization and archiving
#include <boost/archive/xml_oarchive.hpp>

int main(int argc, char *argv[]){

  std::string file_name, partner_1, partner_2;
  if(argc < 4) return -1;
  file_name = argv[1];
  partner_1 = argv[2];
  partner_2 = argv[3];

  std::vector<std::string> str_systems;
  str_systems.push_back(partner_1);
  str_systems.push_back(partner_2);
  ESBTL::PDB_line_selector_chain                   sel(str_systems.begin(), str_systems.end());
  std::vector<Molecular_system>                    systems;
  ESBTL::All_atom_system_builder<Molecular_system> builder(systems,sel.max_nb_systems());
  ESBTL::read_a_pdb_file(file_name.c_str(), sel, builder, 
			 ESBTL::Accept_all_occupancy_policy< ESBTL::PDB::Line_format<> >()); 

  SBL::Models::Default_atom_with_epick_traits::Geometric_kernel::FT r = 1.4;//VdW radius;

  //classify vertices and edges in the alpha-complex
  Triangulation T;
  T.set_added_radius(r);
  for(unsigned i = 0; i < systems.size(); i++)
    T.insert(systems[i].get_model(1).atoms_begin(),
	     systems[i].get_model(1).atoms_end());
  Alpha_complex A(T);

  SBL::Models::AB_label_traits::Primitive_label_classifier partner_classifier;
  SBL::Models::Water_label_traits::Primitive_label_classifier mediator_classifier;
  SBL::Models::No_label_traits::Primitive_label_classifier extra_classifier;

  AB_model_classifier MMC(A);
  AB_structure_classifier MSC(MMC, partner_classifier, mediator_classifier, extra_classifier);
  AB_interface_builder MIB(MSC);
  

  Bicolor_interface bicolor = MIB.get_bicolor_interface(SBL::Models::AB_label_traits::A_LABEL,
							SBL::Models::AB_label_traits::B_LABEL);
  Mediated_interface mediated = MIB.get_mediated_interface(SBL::Models::AB_label_traits::A_LABEL,
							   SBL::Models::AB_label_traits::B_LABEL,
							   SBL::Models::Water_label_traits::W_LABEL);
  Tricolor_interface tricolor = MIB.get_tricolor_interface(SBL::Models::AB_label_traits::A_LABEL,
							   SBL::Models::AB_label_traits::B_LABEL,
							   SBL::Models::Water_label_traits::W_LABEL);
  
  std::ofstream out("interfaces.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  SBL::CSB::T_Bicolor_interface_serialization_output<Bicolor_interface> bi1(bicolor);
  SBL::CSB::T_Molecular_interface_serialization_output<Bicolor_interface> bi2(bicolor);
  SBL::CSB::T_Mediated_interface_serialization_output<Mediated_interface> mi1(mediated);
  SBL::CSB::T_Molecular_interface_serialization_output<Mediated_interface> mi2(mediated);
  SBL::CSB::T_Tricolor_interface_serialization_output<Tricolor_interface> ti1(tricolor);
  SBL::CSB::T_Molecular_interface_serialization_output<Tricolor_interface> ti2(tricolor);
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
