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
//Load the labels
#include <SBL/Models/Primitive_labels_loader.hpp>

//Alpha-complex
#include <SBL/Modules/Alpha_complex_of_molecular_model.hpp>

//Classification
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#include <SBL/CSB/Molecular_interfaces_builder.hpp>

//Boundary and shelling
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3.hpp>

typedef SBL::Models::AB_label_traits                                            Partner_label_traits;
typedef SBL::Models::Water_label_traits                                         Mediator_label_traits;
typedef SBL::Models::No_label_traits                                            Extra_label_traits;
typedef SBL::Models::T_Primitive_labels_loader<Partner_label_traits, 
					       Mediator_label_traits,
					       Extra_label_traits>              Labels_loader;

typedef SBL::Models::Default_atom_with_epick_traits                             Particle_traits_base;
typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							 Partner_label_traits,
							 Mediator_label_traits,
							 Extra_label_traits>    Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       File_loader;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
typedef std::vector<Particle_traits::Particle_base>                             Particles_container;

typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						   Molecular_model_classifier>  Molecular_structure_classifier;
typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits, 
						 Molecular_model_classifier>    Molecular_interfaces_builder;

typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>      Union_of_balls_boundary_3;

struct Is_in_patch
{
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
    
};//end struct Is_in_patch

int main(int argc, char *argv[]){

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

  for(unsigned i =  1; i <= Partner_label_traits::get_number_of_primitive_labels(); i++)
    {
      Partner_label_traits::

    }


  return 0;
}
