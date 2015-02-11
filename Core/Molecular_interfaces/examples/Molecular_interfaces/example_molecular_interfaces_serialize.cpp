#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/No_label_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

#include <SBL/CSB/Molecular_structure_classifier.hpp>
#include <SBL/CSB/Molecular_interfaces_builder.hpp>

//serialization and archiving
#include <boost/archive/xml_oarchive.hpp>
#include <SBL/IO/Molecular_interfaces_oserialization.hpp>

typedef SBL::Models::AB_label_traits                                           Partner_label_traits;
typedef SBL::Models::Water_label_traits                                        Mediator_label_traits;
typedef SBL::Models::No_label_traits                                           Extra_label_traits;
typedef SBL::Models::Default_annotated_atom_with_epick_traits                  Particle_traits_base;

typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							 Partner_label_traits,
							 Mediator_label_traits,
							 Extra_label_traits>   Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      PDB_file_loader;
typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits>            Structure_classifier;
typedef Structure_classifier::Molecular_model_classifier                       Model_classifier;
typedef Model_classifier::Molecular_model                                      Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model                        Triangulation;

typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits>               Interfaces_builder;

typedef Interfaces_builder::Bicolor_interface                                   Bicolor_interface;
typedef Interfaces_builder::Mediated_interface                                  Mediated_interface;
typedef Interfaces_builder::Tricolor_interface                                  Tricolor_interface;


int main(int argc, char *argv[])
{

  if(argc < 4) return -1;
  
  PDB_file_loader loader;
  loader.set_loaded_water(true);
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Annotates the loaded atoms.
  Annotations_loader annotator;
  std::vector<Particle_traits::Particle_base> atoms(loader.get_data().get_model(loader.get_model_number()).atoms_begin(),
						    loader.get_data().get_model(loader.get_model_number()).atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Construct the alpha-complex from the atoms in the first molecular
  //system, with an expanded radius of 1.4 A, corresponding to the
  //Solvent Accessible Surface model.
  Triangulation T;
  T.set_added_radius(loader.get_radius_of_water_probe());
  T.insert(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  Partner_label_traits::Primitive_label_classifier  partner_classifier;
  partner_classifier.add_partner(argv[2]);
  partner_classifier.add_partner(argv[3]);
  Mediator_label_traits::Primitive_label_classifier mediator_classifier;
  Extra_label_traits::Primitive_label_classifier    extra_classifier;

  Model_classifier     model_classifier(A);
  Structure_classifier structure_classifier(model_classifier, partner_classifier, mediator_classifier, extra_classifier);
  Interfaces_builder    interfaces_builder(structure_classifier);  

  Bicolor_interface bicolor = 
    interfaces_builder.get_bicolor_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL);
  Mediated_interface mediated =
    interfaces_builder.get_mediated_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL, Mediator_label_traits::W_LABEL);
  Tricolor_interface tricolor = 
    interfaces_builder.get_tricolor_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL, Mediator_label_traits::W_LABEL);
  
  std::ofstream out("interfaces.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  SBL::CSB::T_Bicolor_interface_oserialization<Bicolor_interface> bi1(bicolor);
  SBL::CSB::T_Molecular_interface_oserialization<Bicolor_interface> bi2(bicolor);
  SBL::CSB::T_Mediated_interface_oserialization<Mediated_interface> mi1(mediated);
  SBL::CSB::T_Molecular_interface_oserialization<Mediated_interface> mi2(mediated);
  SBL::CSB::T_Tricolor_interface_oserialization<Tricolor_interface> ti1(tricolor);
  SBL::CSB::T_Molecular_interface_oserialization<Tricolor_interface> ti2(tricolor);
  if(!bicolor.is_empty())
    {
      *xml << boost::serialization::make_nvp("Bicolor_interface_stats", bi1);
      *xml << boost::serialization::make_nvp("Bicolor_interface_details", bi2);
    }
  if(!mediated.is_empty())
    {
      *xml << boost::serialization::make_nvp("Mediated_interface_stats", mi1);
      *xml << boost::serialization::make_nvp("Mediated_interface_details", mi2);
    }
  if(!tricolor.is_empty())
    {
      *xml << boost::serialization::make_nvp("Tricolor_interface_stats", ti1);
      *xml << boost::serialization::make_nvp("Tricolor_interface_details", ti2);
    }
  delete xml;
  out.close();

  return 0;
}
