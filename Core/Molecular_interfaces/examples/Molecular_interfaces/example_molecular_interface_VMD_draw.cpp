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

//VMD drawing
#include <SBL/IO/VMD_drawer.hpp>
#include <SBL/IO/Molecular_interface_data_structures_VMD_draw.hpp>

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
  
  Tricolor_interface tricolor =  interface_builder.get_tricolor_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL, Mediator_label_traits::W_LABEL);
  
  vmd_out = new std::ofstream(f_name_vmd.c_str());
  drawer = new SBL::IO::VMD_drawer(*vmd_out);
  drawer->set_cloning(true);
  drawer->set_added_radius(CGAL::to_double(this->get_structure_classifier()->get_model_classifier().get_geometric_model().get_added_radius()));
  std::string vmd_label =
    Partner_labels_traits::to_string(interface.get_first_partner()) + 
    Partner_labels_traits::to_string(interface.get_second_partner()) + 
    " Interface";
  drawer << std::make_pair(vmd_label.c_str(), interface);
		      
  std::list<std::pair<const Alpha_complex*, typename Alpha_complex::Edge> > contacts;
  for(typename Bicolor_interface::Contacts_iterator it = interface.contacts_begin(); it != interface.contacts_end(); it++)
    {
  typename Alpha_complex::Cell_handle c;
  int i, j;
  this->get_structure_classifier()->get_model_classifier().get_geometric_model().is_edge((*it).get<0>(), (*it).get<1>(), c, i, j);
  contacts.push_back(std::make_pair(&this->get_structure_classifier()->get_model_classifier().get_geometric_model(),
    typename Alpha_complex::Edge(c, i, j)));
}

  std::list<std::pair<const Alpha_complex*, typename Alpha_complex::Facet> > frontier;
  for(typename Bicolor_interface::Frontier_iterator it = interface.frontier_begin(); it != interface.frontier_end(); it++)
    {
  typename Alpha_complex::Cell_handle c;
  int i, j ,k;
  this->get_structure_classifier()->get_model_classifier().get_geometric_model().is_facet((*it).get<0>(), (*it).get<1>(), (*it).get<2>(), c, i, j, k);
  frontier.push_back(std::make_pair(&this->get_structure_classifier()->get_model_classifier().get_geometric_model(),
    typename Alpha_complex::Facet(c, 6 - (i + j + k))));
}
      
  drawer.add_new_representation();
  drawer.set_graphics_color("green");
  drawer << std::make_pair(contacts.begin(), contacts.end());
      
  drawer.set_graphics_color("gray");
  drawer << std::make_pair(frontier.begin(), frontier.end());
  return 0;
}
