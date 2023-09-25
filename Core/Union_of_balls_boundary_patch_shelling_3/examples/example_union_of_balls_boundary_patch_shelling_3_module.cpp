//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

//Load a PDB file
#include <SBL/IO/Molecular_system_loader.hpp>

//Load the labels
#include <SBL/IO/Primitive_labels_loader.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_patch_shelling_3.hpp>

//Module
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_view.hpp>
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>

typedef SBL::Models::AB_label_traits                                            Partner_label_traits;
typedef SBL::Models::Water_label_traits                                         Mediator_label_traits;
typedef SBL::Models::Extra_label_traits                                         Extra_label_traits;
typedef SBL::IO::T_Primitive_labels_loader<Partner_label_traits, 
					   Mediator_label_traits,
					   Extra_label_traits>                  Labels_loader;

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>             Particle_traits_base;
typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							 Partner_label_traits,
							 Mediator_label_traits,
							 Extra_label_traits>    Particle_traits;

typedef Particle_traits::Annotator_default                                      Particle_annotator;

typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system> Molecular_system_loader;

typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex
<Alpha_complex>                                                                 Molecular_geometric_model_classifier;
typedef SBL::CSB::T_Molecular_structure_classifier
<Particle_traits, Molecular_geometric_model_classifier>                         Molecular_structure_classifier;

//Module Traits
class Module_traits
{
public:

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>    Union_of_balls_boundary_3;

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
};//end class Module_traits

typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Module_traits> Shelling_patch_module;

int main(int argc, char *argv[]){
  if(argc < 4)
    return -1;

  //Loads the user-defined specifications for labels
  Labels_loader labels_loader;
  labels_loader.get_partner_classifier().add_partner(argv[2]);
  labels_loader.get_partner_classifier().add_partner(argv[3]);
  labels_loader.load(true, std::cout);
  
  //Loads a PDB file.
  //Loads a PDB file.
  Molecular_system_loader loader;
  loader.set_loaded_file_paths({argv[1]});
  bool b = loader.load(true, std::cout);

  if(!b) {return -1;}

  if(loader.get_molecular_systems().size() < 1) {return -1;}

  std::shared_ptr<Molecular_system_loader::Molecular_system> ms = loader.get_molecular_systems()[0];

  if(ms->models().size() < 1) {return -1;}

  Molecular_system_loader::Molecular_system::Model& model = (ms->models().begin())->second;

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(model.atoms_begin(),
						    model.atoms_end());

  //Constructs the alpha-complex from the atoms in the first molecular
  //system, builds the boundary of the union of the atoms, and builds
  //the structure classifier.
  Alpha_complex::Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);
  Module_traits::Union_of_balls_boundary_3 B(A);
  Molecular_structure_classifier structure_classifier(A, labels_loader.get_partner_classifier(), 
						      labels_loader.get_mediator_classifier(), labels_loader.get_extra_classifier());

  Molecular_structure_classifier::Partner_labels_forest forest;
  for(Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator it = forest.root_labels_begin(); it != forest.root_labels_end(); it++)
    for(Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator jt = forest.root_labels_begin(); jt != forest.root_labels_end(); jt++)
      if(it != jt)
	{
	  Shelling_patch_module shelling_patch_module;
	  Module_traits::Is_in_patch is_in_patch(&structure_classifier, *it, *jt);
	  shelling_patch_module.get_boundary() = &B;
	  shelling_patch_module.get_is_in_patch()= &is_in_patch;
	  shelling_patch_module.run(true, std::cout);
	  shelling_patch_module.statistics(std::cout);
	}

  return 0;
}


