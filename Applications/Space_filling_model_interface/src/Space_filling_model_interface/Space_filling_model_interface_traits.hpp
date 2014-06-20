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

template <class Traits> struct T_Alpha_complex_module;
template <class Traits> struct T_Structure_classifier_module;
template <class Traits> struct T_BSA_module;
template <class Traits> struct T_Interface_builder_module;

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
  typedef typename Particle_traits::Atom                                          Alpha_complex_point;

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
struct T_Alpha_complex_module : public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::particles
    //-- Base::triangulation

    typedef typename SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input Base;
    typename Traits::File_loader*                             file_loader_ptr;    

    inline Module_input(typename Traits::File_loader& file_loader)
      : Base(),
	file_loader_ptr(&file_loader)
    {
    }
    
    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    inline void build(void)
    {
      assert(file_loader_ptr != NULL);
      assert(this->file_loader_ptr->get_data().has_model(this->file_loader_ptr->get_model_number()));
      typename Traits::Particles_builder()(this->file_loader_ptr->get_data().get_model(this->file_loader_ptr->get_model_number()),
					   std::back_inserter(Base::particles));
      Base::triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
    }
  };//end struct Module_input
};


///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  Molecular_structure_classifier module
template <class Traits>
struct T_Structure_classifier_module : public SBL::Modules::T_Molecular_structure_classifier_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Molecular_structure_classifier_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::partner_classifier
    //-- Base::mediator_classifier
    //-- Base::extra_classifier
    //-- Base::model

    typedef typename SBL::Modules::T_Molecular_structure_classifier_module<Traits>::Module_input Base;
    T_Alpha_complex_module<Traits>* alpha_complex_module_ptr;
    typename Traits::Labels_loader*        labels_loader_ptr;
    inline Module_input(std::pair<typename Traits::Labels_loader*, T_Alpha_complex_module<Traits>*> entry)
      : Base(),
	alpha_complex_module_ptr(entry.second),
	labels_loader_ptr(entry.first)
    {
      assert(entry.first != NULL && entry.second != NULL);
    }
    inline void build(void)
    {
      Base::partner_classifier = &this->labels_loader_ptr->get_partner_classifier();
      Base::mediator_classifier = &this->labels_loader_ptr->get_mediator_classifier();
      Base::extra_classifier = &this->labels_loader_ptr->get_extra_classifier();
      Base::model = &this->alpha_complex_module_ptr->get_alpha_complex();
    }
  };//end struct Module_input
};



///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of BSA_module
template <class Traits>
struct T_BSA_module : public SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::alpha_complex

    typedef typename SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>::Module_input Base;

    T_Alpha_complex_module<Traits>* alpha_complex_module_ptr;
    inline Module_input(T_Alpha_complex_module<Traits>& alpha_complex_module)
      : Base(),
	alpha_complex_module_ptr(&alpha_complex_module)
    {
    }
    
    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    inline void build(void)
    {
      assert(alpha_complex_module_ptr != NULL);
      Base::alpha_complex = &alpha_complex_module_ptr->get_alpha_complex();
    }
  };//end struct Module_input
};



///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of the interface builder module
template <class Traits>
struct T_Interface_builder_module : public SBL::Modules::T_Molecular_interface_builder_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Molecular_interface_builder_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::structure_classifier

    typedef typename SBL::Modules::T_Molecular_interface_builder_module<Traits>::Module_input Base;

    T_Structure_classifier_module<Traits>* structure_classifier_module_ptr;
    inline Module_input(T_Structure_classifier_module<Traits>& structure_classifier_module)
      : Base(),
	structure_classifier_module_ptr(&structure_classifier_module)
    {
    }
    
    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    inline void build(void)
    {
      assert(structure_classifier_module_ptr != NULL);
      Base::structure_classifier = &structure_classifier_module_ptr->get_classifier();
    }
  };//end struct Module_input
};


#endif
