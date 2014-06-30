#ifndef _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_


/**
\file Space_filling_model_interface_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_interface.

   \author Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/Models/Primitive_labels_loader.hpp>
#endif

//Requirements for modules

#ifndef _SBL_CSB_ALPHA_COMPLEX8OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#endif

#ifndef _SBL_MODULES_BURIED_SURFACE_AREA_WITH_LABELS_MODULE_HPP_
#include <SBL/Modules/Buried_surface_area_with_labels_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_INTERFACE_BUILDER_MODULE_HPP_
#include <SBL/Modules/Molecular_interface_builder_module.hpp>
#endif

//List of classes
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_interface_traits;

template <class Traits> struct T_Alpha_complex_input;
template <class Traits> struct T_Structure_classifier_input;
template <class Traits> struct T_BSA_input;
template <class Traits> struct T_Interface_builder_input;

/**
   \addPackageComponent{Space_filling_model_interface, T_Space_filling_model_interface_traits
   ,
   Traits class defining the types used in the package,

   \tparam ParticleTraitsBase Base traits class defining the types related to a particle (see \refPackage{ParticleTraits}).

   \tparam PartnerLabelsTraits Traits class defining the partners' labels (see \refPackage{MolecularSystemLabelsTraits}).

   \tparam MediatorLabelsTraits Traits class defining the mediators' labels (see \refPackage{MolecularSystemLabelsTraits}).

   \tparam ParticlesBuilder Functor creating the particles (atoms or pseudo-atoms) from a range of atoms (see \refPackage{ParticleTraits}).
 }
*/
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_interface_traits
{
     
  //File loader for PDB files.
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraitsBase::Molecular_system>                                 File_loader;

  //Loader for primitive labels.
  typedef SBL::Models::T_Primitive_labels_loader
  <PartnerLabelsTraits, MediatorLabelsTraits>                                     Labels_loader;

  typedef ParticlesBuilder                                                        Particles_builder;

  //Output of Partner_label_traits_module
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits>                 Particle_traits;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_model_classifier>  Molecular_structure_classifier;

};//end traits class 

///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of Alpha_complex_of_molecular_model module
template <class Traits>
struct T_Alpha_complex_input : public SBL::Modules::Module_input
{ 
  typename Traits::File_loader*                             file_loader_ptr;    
  typename Traits::Alpha_complex::Triangulation             triangulation;
  std::list<typename Traits::Particle_traits::Atom>         particles;

  inline T_Alpha_complex_input(typename Traits::File_loader& file_loader)
    : file_loader_ptr(&file_loader)
  {
  }

  inline typename std::list<typename Traits::Particle_traits::Atom>::const_iterator particles_begin(void)const{return this->particles.begin();}

  inline typename std::list<typename Traits::Particle_traits::Atom>::const_iterator particles_end(void)const{return this->particles.end();}

  inline typename Traits::Alpha_complex::Triangulation& get_triangulation(void){return this->triangulation;}
  
  //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
  inline void build(void)
  {
    assert(file_loader_ptr != NULL);
    assert(this->file_loader_ptr->get_data().has_model(this->file_loader_ptr->get_model_number()));
    this->triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
    typename Traits::Particles_builder()(this->file_loader_ptr->get_data().get_model(this->file_loader_ptr->get_model_number()),
					 std::back_inserter(this->particles));
  }
};//end struct Module_input

///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  Molecular_structure_classifier module
template <class Traits>
struct T_Structure_classifier_input : public SBL::Modules::Module_input
{
  SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>* alpha_complex_module_ptr;
  typename Traits::Labels_loader*        labels_loader_ptr;
  inline T_Structure_classifier_input(std::pair<typename Traits::Labels_loader*, SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>*> entry)
    : alpha_complex_module_ptr(entry.second),
      labels_loader_ptr(entry.first)
  {
    assert(entry.first != NULL && entry.second != NULL);
  }

  inline typename Traits::Alpha_complex& get_model(void) {return this->alpha_complex_module_ptr->get_alpha_complex();}

  inline typename Traits::Labels_loader::Primitive_partner_classifier& get_partner_classifier(void) {return this->labels_loader_ptr->get_partner_classifier();}

  inline typename Traits::Labels_loader::Primitive_mediator_classifier& get_mediator_classifier(void) {return this->labels_loader_ptr->get_mediator_classifier();}

  inline typename Traits::Labels_loader::Primitive_extra_classifier& get_extra_classifier(void) {return this->labels_loader_ptr->get_extra_classifier();}

};//end struct Module_input

///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of BSA_module
template <class Traits>
struct T_BSA_input : public SBL::Modules::Module_input
{ 
  SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>* alpha_complex_module_ptr;
    inline T_BSA_input(SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>& alpha_complex_module)
      : alpha_complex_module_ptr(&alpha_complex_module)
    {
    }
    
  typename Traits::Alpha_complex& get_alpha_complex(void){return alpha_complex_module_ptr->get_alpha_complex();}
};



///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of the interface builder module
template <class Traits>
struct T_Interface_builder_input : public SBL::Modules::Module_input
{ 
  SBL::Modules::T_Molecular_structure_classifier_module<T_Structure_classifier_input<Traits>, Traits>* structure_classifier_module_ptr;
    inline T_Interface_builder_input(SBL::Modules::T_Molecular_structure_classifier_module<T_Structure_classifier_input<Traits>, Traits>& structure_classifier_module)
      : structure_classifier_module_ptr(&structure_classifier_module)
    {
    }
    
  typename Traits::Molecular_structure_classifier& get_structure_classifier(void){return structure_classifier_module_ptr->get_classifier();}

};


#endif
