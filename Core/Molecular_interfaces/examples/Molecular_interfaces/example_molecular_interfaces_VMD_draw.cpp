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

//VMD drawing
#include <SBL/IO/VMD_drawer.hpp>
//draw the particles at the interface
#include <SBL/IO/Molecular_interfaces_molecular_draw.hpp>
//draw the Voronoi interface using knowledges on the alpha-complex
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>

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
  
  Tricolor_interface tricolor =  interfaces_builder.get_tricolor_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL, Mediator_label_traits::W_LABEL);
  
  std::ofstream out("interface.vmd");
   SBL::IO::VMD_drawer drawer(out);
  drawer.set_cloning(true);
  drawer.set_added_radius(loader.get_radius_of_water_probe());
  drawer << std::make_pair("ABW Interface", tricolor);
  std::vector<std::pair<const Alpha_complex*, Alpha_complex::Edge> > contacts;
  for(Tricolor_interface::Contacts_iterator it = tricolor.contacts_begin(); it != tricolor.contacts_end(); it++)
    {
      typename Alpha_complex::Cell_handle c;
      int i, j;
      A.is_edge((*it).get<0>(), (*it).get<1>(), c, i, j);
      contacts.push_back(std::make_pair(&A, Alpha_complex::Edge(c, i, j)));
    }
  std::vector<std::pair<const Alpha_complex*, Alpha_complex::Facet> > frontier;
  for(Tricolor_interface::Frontier_iterator it = tricolor.frontier_begin(); it != tricolor.frontier_end(); it++)
    {
      typename Alpha_complex::Cell_handle c;
      int i, j, k;
      A.is_facet((*it).get<0>(), (*it).get<1>(), (*it).get<2>(), c, i, j, k);
      frontier.push_back(std::make_pair(&A, Alpha_complex::Facet(c,  6 - (i + j + k))));
    }
  drawer.add_new_representation();
  drawer.set_graphics_color("green");
  drawer << std::make_pair(contacts.begin(), contacts.end());
  drawer.set_graphics_color("gray");
  drawer << std::make_pair(frontier.begin(), frontier.end());
      
  return 0;
}
