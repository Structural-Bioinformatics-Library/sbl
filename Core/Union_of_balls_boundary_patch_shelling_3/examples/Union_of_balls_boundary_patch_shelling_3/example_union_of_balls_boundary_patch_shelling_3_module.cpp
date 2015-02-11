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

//Load the labels
#include <SBL/Models/Primitive_labels_loader.hpp>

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
#include <SBL/Models/System_labels_loop_specifier.hpp>
#include <SBL/Models/Bicolor_interface_labels_loop_specifier.hpp>

//Traits and Modules
class Traits
{
public:
  typedef SBL::Models::AB_label_traits                                            Partner_label_traits;
  typedef SBL::Models::Water_label_traits                                         Mediator_label_traits;
  typedef SBL::Models::No_label_traits                                            Extra_label_traits;
  typedef SBL::Models::T_Primitive_labels_loader<Partner_label_traits, 
						 Mediator_label_traits,
						 Extra_label_traits>              Labels_loader;

  typedef SBL::Models::Default_annotated_atom_with_epick_traits                   Particle_traits_base;
  typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							   Partner_label_traits,
							   Mediator_label_traits,
							   Extra_label_traits>    Particle_traits;

  typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
  typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
  typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       File_loader;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_base>                             Particles_container;

  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_model_classifier>  Molecular_structure_classifier;
  typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits, 
						   Molecular_model_classifier>    Molecular_interfaces_builder;

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>      Union_of_balls_boundary_3;

  class Is_in_patch
  {
  public:
    Partner_label_traits::Label    m_label;
    Partner_label_traits::Label    m_label_other;
    std::set<Molecular_structure_classifier::Particle_handle_with_order> m_interface;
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
typedef SBL::Modules::T_Module_conjunction<Traits::File_loader, Traits::Annotations_loader>     Molecule_and_annotations_module;
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;
typedef SBL::Modules::T_Module_conjunction<Alpha_complex_module, Traits::Labels_loader>         Alpha_complex_and_labels_module;
typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>           Structure_classifier_module;
typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                Boundary_module;
typedef SBL::Modules::T_Module_conjunction<Structure_classifier_module, Boundary_module>        Structure_classifier_and_boundary_module;
typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Shelling_patch_module;

//Joints
void set_annotated_particles(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Molecule_and_annotations_module& and_module = (Molecule_and_annotations_module&)module_in;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;
  
  std::copy(and_module.get_conjunction_1()->get_data().get_model(and_module.get_conjunction_1()->get_model_number()).atoms_begin(),
	    and_module.get_conjunction_1()->get_data().get_model(and_module.get_conjunction_1()->get_model_number()).atoms_end(),
	    std::back_inserter(alpha_complex_module.get_particles()));
  
  alpha_complex_module.get_triangulation().set_added_radius(and_module.get_conjunction_1()->get_radius_of_water_probe());    

  for(unsigned i = 0; i < alpha_complex_module.get_particles().size(); i++)
    (*and_module.get_conjunction_2())(alpha_complex_module.get_particles()[i]);
}

void set_alpha_complex_and_labels_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_and_labels_module& and_module = (Alpha_complex_and_labels_module&)module_in;
  Structure_classifier_module& structure_classifier_module = (Structure_classifier_module&)module_out;

  structure_classifier_module.get_molecular_model() = &and_module.get_conjunction_1()->get_alpha_complex();
  structure_classifier_module.get_partner_classifier() = &and_module.get_conjunction_2()->get_partner_classifier();
  structure_classifier_module.get_mediator_classifier() = &and_module.get_conjunction_2()->get_mediator_classifier();
  structure_classifier_module.get_extra_classifier() = &and_module.get_conjunction_2()->get_extra_classifier();
}

void set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  Boundary_module& boundary_module = (Boundary_module&)module_out;
  
  boundary_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
}

class Set_particles_for_acomplex_of_partner : public SBL::Models::T_System_labels_loop_specifier<Alpha_complex_module, Traits::Partner_label_traits>
{
public:
  inline void update_module(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_in;
    Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;
    
    alpha_complex_module.get_triangulation().set_added_radius
      (classifier_module.get_classifier().get_model_classifier().get_geometric_model().get_added_radius());
    
    std::vector<Traits::Alpha_complex::Vertex_handle> particles;
    classifier_module.get_classifier().get_particles(this->get_system_label(), std::back_inserter(particles));
    for(unsigned i = 0; i < particles.size(); i++)
      {
	Traits::Alpha_complex::Vertex_handle v = alpha_complex_module.get_triangulation().insert(*particles[i]);
	v->set_partner_label(particles[i]->get_partner_label());
      }    
  }
};//end class Set_particles_for_acomplex_of_partner

class Set_is_in_patch_for_shelling_of_partner : public: SBL::Models::T_Bicolor_interface_labels_loop_specifier<Shelling_patch_module, Traits::Partner_label_traits>
{ 
public:
  inline void update_module(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    Structure_classifier_and_boundary_module& and_module = (Structure_classifier_and_boundary_module&)module_in;
    Shelling_patch_module& shelling_module = (Shelling_patch_module&)module_out;
    
    shelling_module.get_is_in_patch() = new Traits::Is_in_patch(&and_module.get_conjunction_1()->get_classifier(), 
								this->get_first_partner_label(),
								this->get_second_partner_label()); 
    shelling_module.get_boundary() = &and_module.get_conjunction_2()->get_boundary();   
  }
};//end Set_is_in_patch_for_shelling_of_partner

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  SBL::Modules::Module_based_workflow::Vertex file_loader = workflow.register_loader<Traits::File_loader>("File Loader");
  SBL::Modules::Module_based_workflow::Vertex annotations_loader = workflow.register_loader<Traits::Annotations_loader>("Annotations Loader");
  SBL::Modules::Module_based_workflow::Vertex file_and_annotations = workflow.make_conjunction<Traits::File_loader, Traits::Annotations_loader>(file_loader, annotations_loader);

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_module = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.make_module_flow(file_and_annotations, alpha_complex_module, &set_annotated_particles, "annotated particles");

  SBL::Modules::Module_based_workflow::Vertex labels_loader = workflow.register_loader<Traits::Labels_loader>("Labels Loader");

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_and_labels = workflow.make_conjunction<Alpha_complex_module, Traits::Labels_loader>(alpha_complex_module, labels_loader);

  SBL::Modules::Module_based_workflow::Vertex sclassifier = workflow.register_module<Structure_classifier_module>("Structure Classifier");
  workflow.make_module_flow(alpha_complex_and_labels, sclassifier, &set_alpha_complex_and_labels_for_structure_classifier, "alpha-complex and labels");

  SBL::Modules::Module_based_workflow::Vertex acomplexp = workflow.copy_module(acomplex, "Alpha Complex of Partner");
  workflow.make_module_loop_flow(sclassifier, acomplexp, Set_particles_for_acomplex_of_partner(), "root partners");

  SBL::Modules::Module_based_workflow::Vertex boundaryp = workflow.register_module<Boundary_module>("Boundary of Partner");
  workflow.make_module_flow(acomplexp, boundaryp, &set_acomplex_for_boundary, "alpha-complex of partner");
  
  SBL::Modules::Module_based_workflow::Vertex sclassifier_and_boundary = workflow.make_conjunction<Structure_classifier_module, Boundary_module>(sclassifier, boundaryp);
  
  
  SBL::Modules::Module_based_workflow::Vertex shellingp = workflow.register_module<Shelling_patch_module>("Shelling of Patch at Interface");
  workflow.make_module_loop_flow(sclassifier_and_boundary, shellingp, Set_is_in_patch_for_shelling_of_partner(), "interfaces and boundary of partner");

  workflow.set_end_module(shellingp);

  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}


