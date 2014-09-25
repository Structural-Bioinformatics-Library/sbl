#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/No_label_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CSB/Molecular_structure_classifier.hpp>
#include <SBL/CSB/Molecular_interface_builder.hpp>

//serialization and archiving
#include <boost/archive/xml_oarchive.hpp>
#include <SBL/IO/Molecular_interface_data_structures_serialization_output.hpp>

typedef SBL::Models::AB_label_traits                                           Partner_label_traits;
typedef SBL::Models::Water_label_traits                                        Mediator_label_traits;
typedef SBL::Models::No_label_traits                                           Extra_label_traits;
typedef SBL::Models::Default_atom_with_epick_traits                            Particle_traits_base;

typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							 Partner_label_traits,
							 Mediator_label_traits,
							 Extra_label_traits>   Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      PDB_file_loader;

typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits>            Structure_classifier;
typedef Structure_classifier::Molecular_model_classifier                       Model_classifier;
typedef Model_classifier::Molecular_model                                      Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model                        Triangulation;

typedef SBL::CSB::T_Molecular_interface_builder<Particle_traits>               Interface_builder;

typedef Interface_builder::Bicolor_interface                                   Bicolor_interface;
typedef Interface_builder::Mediated_interface                                  Mediated_interface;
typedef Interface_builder::Tricolor_interface                                  Tricolor_interface;


int main(int argc, char *argv[])
{

  if(argc < 4) return -1;
  
  PDB_file_loader loader;
  loader.set_loaded_water(true);
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  Particle_traits::FT r = 1.4;//VdW radius;

  //classify vertices and edges in the alpha-complex
  Triangulation T;
  T.set_added_radius(loader.get_radius_of_water_probe());
  T.insert(loader.get_data().get_model(loader.get_model_number()).atoms_begin(),
	   loader.get_data().get_model(loader.get_model_number()).atoms_end());
  Alpha_complex A(T);

  Partner_label_traits::Primitive_label_classifier  partner_classifier;
  partner_classifier.add_partner(argv[2]);
  partner_classifier.add_partner(argv[3]);
  Mediator_label_traits::Primitive_label_classifier mediator_classifier;
  Extra_label_traits::Primitive_label_classifier    extra_classifier;

  Model_classifier     model_classifier(A);
  Structure_classifier structure_classifier(model_classifier, partner_classifier, mediator_classifier, extra_classifier);
  Interface_builder    interface_builder(structure_classifier);
  

  Bicolor_interface bicolor = 
    interface_builder.get_bicolor_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL);
  Mediated_interface mediated =
    interface_builder.get_mediated_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL, Mediator_label_traits::W_LABEL);
  Tricolor_interface tricolor = 
    interface_builder.get_tricolor_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL, Mediator_label_traits::W_LABEL);
  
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
