//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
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

//Load the labels
#include <SBL/IO/Primitive_labels_loader.hpp>

#include <SBL/CSB/Molecular_structure_classifier.hpp>
#include <SBL/CSB/Molecular_interfaces_builder.hpp>

//Boundary
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/Modules/Modules_collection.hpp>

//Traits and Modules
class Traits
{
public:
  typedef SBL::Models::AB_label_traits                                            Partner_label_traits;
  typedef SBL::Models::Water_label_traits                                         Mediator_label_traits;
  typedef SBL::Models::No_label_traits                                            Extra_label_traits;
  typedef SBL::IO::T_Primitive_labels_loader<Partner_label_traits, 
						 Mediator_label_traits,
						 Extra_label_traits>              Labels_loader;

  typedef SBL::Models::Atom_with_flat_info_and_annotations_traits_epick                   Particle_traits_base;
  typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							   Partner_label_traits,
							   Mediator_label_traits,
							   Extra_label_traits>    Particle_traits;

  typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
  typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
  typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       Molecular_geometry_loader;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_type>                             Particles_container;

  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Molecular_geometric_model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_geometric_model_classifier>  Molecular_structure_classifier;
  typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits, 
						   Molecular_geometric_model_classifier>    Molecular_interfaces_builder;

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>      Union_of_balls_boundary_3;

  class Is_in_patch
  {
  public:
    Partner_label_traits::Label    m_label;
    Partner_label_traits::Label    m_label_other;
    std::set<Molecular_structure_classifier::Particle_vertex_handle_with_order> m_interface;
    inline Is_in_patch(Molecular_structure_classifier* classifier = NULL,
		       Partner_label_traits::Label label = Partner_label_traits::Label(), 
		       Partner_label_traits::Label label_other = Partner_label_traits::Label())
      : m_label(label),
	m_label_other(label_other)
    {
      if(classifier != NULL)
	this->build(*classifier, label, label_other);
    }
    inline void build(Molecular_structure_classifier& classifier, Partner_label_traits::Label label, Partner_label_traits::Label label_other)
    {
      classifier.get_particles_at_interface(label, label_other,
					    std::inserter(this->m_interface, this->m_interface.begin()));
      for(unsigned i = 1; i <= Mediator_label_traits::get_number_of_primitive_labels(); i++)
	classifier.get_particles_at_interface(label, label_other, Mediator_label_traits::Label(i),
					      std::inserter(this->m_interface, this->m_interface.begin()));
    }
    
    inline bool operator()(Union_of_balls_boundary_3::Face_handle face)const
    {return this->m_interface.find(face->get_dual_simplex()) != this->m_interface.end();}
    
  };//end class Is_in_patch
};//end class Traits


typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>                         Alpha_complex_module;
typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>                           Structure_classifier_module;

class Set_individual_particles_container_for_alpha_complex
{
public:
  void operator()(Alpha_complex_module& alpha_complex_module, const std::vector<Traits::Alpha_complex::Particle_vertex_handle>& particles)const
  {
    alpha_complex_module.get_triangulation().clear();
      alpha_complex_module.get_particles() = new Alpha_complex_module::Particles_container();
      for(unsigned i = 0; i < particles.size(); i++)
      {
	Traits::Alpha_complex::Vertex_handle v = alpha_complex_module.get_triangulation().insert(*particles[i]);
	v->set_partner_label(particles[i]->get_partner_label());
      }    
    Traits::Partner_label_traits::Label root = particles[0]->get_partner_label();
    while(Traits::Partner_label_traits::get_parent_of(root) != root)
      root = Traits::Partner_label_traits::get_parent_of(root);
    alpha_complex_module.set_module_instance_name(Traits::Partner_label_traits::to_string(root));
  }
};

typedef SBL::Modules::T_Modules_collection<Alpha_complex_module,
					   Set_individual_particles_container_for_alpha_complex> Alpha_complex_modules_collection;


typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                                Boundary_module;

class Set_individual_alpha_complex_for_boundary
{
public:
  void operator()(Boundary_module& boundary_module, Traits::Alpha_complex* alpha_complex)const
  {
    boundary_module.get_alpha_complex() = alpha_complex;

    Traits::Partner_label_traits::Label root = alpha_complex->finite_vertices_begin()->get_partner_label();
    while(Traits::Partner_label_traits::get_parent_of(root) != root)
      root = Traits::Partner_label_traits::get_parent_of(root);
    boundary_module.set_module_instance_name(Traits::Partner_label_traits::to_string(root));
  }
};

  typedef SBL::Modules::T_Modules_collection<Boundary_module,
					     Set_individual_alpha_complex_for_boundary> Boundary_modules_collection;

typedef SBL::Modules::T_Module_conjunction<Structure_classifier_module, 
					   Boundary_modules_collection>                         Structure_classifier_and_boundary_module;
typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>                 Shelling_patch_module;

  struct Individual_shelling_patch_input
  {
    Traits::Union_of_balls_boundary_3*      boundary;
    Traits::Molecular_structure_classifier* classifier;
    Traits::Partner_label_traits::Label    first_partner_label;
    Traits::Partner_label_traits::Label    second_partner_label;
  };

class Set_individual_boundary_for_shelling
{
public:
  void operator()(Shelling_patch_module& shelling_module, Individual_shelling_patch_input& individual_input)const
  {
    shelling_module.get_is_in_patch() = new Traits::Is_in_patch(individual_input.classifier, 
								individual_input.first_partner_label,
								individual_input.second_partner_label);
    shelling_module.get_boundary() = individual_input.boundary;
    shelling_module.set_module_instance_name(Traits::Partner_label_traits::to_string(individual_input.first_partner_label) + 
					     Traits::Partner_label_traits::to_string(individual_input.second_partner_label));
  }
};

  typedef SBL::Modules::T_Modules_collection<Shelling_patch_module,
					     Set_individual_boundary_for_shelling> Shelling_patch_modules_collection;

//Joints
void set_alpha_complex_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& acomplex = (Alpha_complex_module&)module_in;
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_out;


  classifier_module.get_molecular_model() = &acomplex.get_alpha_complex();
}

void set_particles_for_acomplex_of_partner(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_in;
  Alpha_complex_modules_collection& alpha_complex_modules = (Alpha_complex_modules_collection&)module_out;


  std::list<std::vector<Traits::Alpha_complex::Particle_vertex_handle> > all_particles;

  SBL::CSB::T_Hierarchical_labels_forest<Traits::Partner_label_traits> forest;
  for(SBL::CSB::T_Hierarchical_labels_forest<Traits::Partner_label_traits>::Root_labels_iterator 
	it = forest.root_labels_begin(); it!= forest.root_labels_end(); it++)
    {
      all_particles.push_back(std::vector<Traits::Alpha_complex::Particle_vertex_handle>());
      classifier_module.get_classifier().get_particles(*it, std::back_inserter(all_particles.back()));
    }
  alpha_complex_modules.set_individual_inputs(all_particles.begin(), all_particles.end());
}

void set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_modules_collection& alpha_complex_modules = (Alpha_complex_modules_collection&)module_in;
  Boundary_modules_collection& boundary_modules = (Boundary_modules_collection&)module_out;

  std::vector<Traits::Alpha_complex*> alpha_complexes;
  for(unsigned i = 0; i < alpha_complex_modules.get_number_of_modules(); i++)
    alpha_complexes.push_back(&alpha_complex_modules.get_module(i)->get_alpha_complex());
  boundary_modules.set_individual_inputs(alpha_complexes.begin(), alpha_complexes.end());
}

void set_is_in_patch_for_shelling_of_partner(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_and_boundary_module& and_module = (Structure_classifier_and_boundary_module&)module_in;
  Shelling_patch_modules_collection& shelling_modules = (Shelling_patch_modules_collection&)module_out;

  std::list<Individual_shelling_patch_input> individual_inputs;

  for(unsigned i = 0; i < and_module.get_conjunction_2()->get_number_of_modules(); i++)
    for(unsigned j = 0; j < and_module.get_conjunction_2()->get_number_of_modules(); j++)
      if(i != j)
	{
	  individual_inputs.push_back(Individual_shelling_patch_input());
	  individual_inputs.back().boundary = &and_module.get_conjunction_2()->get_module(i)->get_boundary();
	  individual_inputs.back().classifier = &and_module.get_conjunction_1()->get_classifier();

	  Traits::Partner_label_traits::Label root_i = and_module.get_conjunction_2()->get_module(i)->get_boundary().get_alpha_complex().finite_vertices_begin()->get_partner_label();
	  while(Traits::Partner_label_traits::get_parent_of(root_i) != root_i)
	    root_i = Traits::Partner_label_traits::get_parent_of(root_i);
	  individual_inputs.back().first_partner_label = root_i;

	  Traits::Partner_label_traits::Label root_j = and_module.get_conjunction_2()->get_module(j)->get_boundary().get_alpha_complex().finite_vertices_begin()->get_partner_label();
	  while(Traits::Partner_label_traits::get_parent_of(root_j) != root_j)
	    root_j = Traits::Partner_label_traits::get_parent_of(root_j);
	  individual_inputs.back().second_partner_label = root_j;	    
	}
  shelling_modules.set_individual_inputs(individual_inputs.begin(), individual_inputs.end()); 
}

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  Traits::Annotations_loader* annotator = workflow.register_loader<Traits::Annotations_loader>("Annotations Loader");
  Traits::Molecular_geometry_loader* molecule_loader = workflow.register_loader<Traits::Molecular_geometry_loader>("Molecule File Loader");
  Traits::Labels_loader* labels_loader = workflow.register_loader<Traits::Labels_loader>("Labels Loader");

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_vertex = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.set_start_module(alpha_complex_vertex);

  SBL::Modules::Module_based_workflow::Vertex structure_classifier_vertex = workflow.register_module<Structure_classifier_module>("Structure Classifier");
  workflow.make_module_flow(alpha_complex_vertex, structure_classifier_vertex, &set_alpha_complex_for_structure_classifier, "alpha-complex and labels");

  SBL::Modules::Module_based_workflow::Vertex acomplexps = workflow.register_module<Alpha_complex_modules_collection>("Alpha Complex (loop over root partner labels)");
  workflow.make_module_flow(structure_classifier_vertex, acomplexps, &set_particles_for_acomplex_of_partner, "root partners");

  SBL::Modules::Module_based_workflow::Vertex boundaryps = workflow.register_module<Boundary_modules_collection>("Boundary of Partner (loop over alpha-complexes)");
  workflow.make_module_flow(acomplexps, boundaryps, &set_acomplex_for_boundary, "alpha-complex of partner");

  SBL::Modules::Module_based_workflow::Vertex classifier_and_boundary = workflow.make_conjunction<Structure_classifier_module, Boundary_modules_collection>(structure_classifier_vertex, boundaryps);
    
  SBL::Modules::Module_based_workflow::Vertex shellingps = workflow.register_module<Shelling_patch_modules_collection>("Shelling of Patch at Interface (loop over pairs of boundaries)");
  workflow.make_module_flow(classifier_and_boundary, shellingps, &set_is_in_patch_for_shelling_of_partner, "boundary and interfaces");

  workflow.set_end_module(shellingps);

  workflow.parse_command_line(argc, argv);
  workflow.load();

  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)workflow.get_module(alpha_complex_vertex);

  alpha_complex_module.get_particles() = new Alpha_complex_module::Particles_container();
  std::copy(molecule_loader->get_geometric_model().get_model(molecule_loader->get_model_number()).atoms_begin(),
	    molecule_loader->get_geometric_model().get_model(molecule_loader->get_model_number()).atoms_end(),
	    std::back_inserter(*alpha_complex_module.get_particles()));
  for(unsigned i = 0; i < alpha_complex_module.get_particles()->size(); i++)
    (*annotator)((*alpha_complex_module.get_particles())[i]); 

  Structure_classifier_module& classifier_module = (Structure_classifier_module&)workflow.get_module(structure_classifier_vertex);
  classifier_module.get_partner_classifier()  = &labels_loader->get_partner_classifier();
  classifier_module.get_mediator_classifier() = &labels_loader->get_mediator_classifier();
  classifier_module.get_extra_classifier()    = &labels_loader->get_extra_classifier();

  workflow.start();

  return 0;
}


