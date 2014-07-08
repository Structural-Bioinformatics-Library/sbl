#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_traits.hpp

   \brief Traits class defining the types for encoding the shelling diagram of the binding patches at the interface between two partners.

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

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_HPP_
#include <SBL/GT/Union_of_balls_boundary_patch_shelling_3.hpp>
#endif

#ifndef _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#define _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#include <boost/iterator/indirect_iterator.hpp>
#endif

//Output

#ifndef _SBL_IO_HIERARCHICAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

//List of classes
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits;

/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_traits
   ,
   Traits class defining the types used in the package,

   \tparam ParticleTraitsBase Traits class defining a particle (see \refPackage{ParticleTraits}).

   \tparam PartnerLabelsTraits Traits class defining the partners' labels (see \refPackage{MolecularSystemLabelsTraits}).
   }
*/
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits
{
     
  //File loader for PDB files.
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraitsBase::Molecular_system>                                 File_loader;

  //Loader for primitive labels.
  typedef SBL::Models::T_Primitive_labels_loader
  <PartnerLabelsTraits, MediatorLabelsTraits>                                     Labels_loader;

  typedef ParticlesBuilder                                                        Particles_builder;

  typedef PartnerLabelsTraits                                                     Partner_labels_traits;

  //Output of Partner_label_traits_module
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits>                 Particle_traits;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef typename std::vector<typename Particle_traits::Atom>                    Particles_container;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_model_classifier>  Molecular_structure_classifier;

  //Requirements for Partner_boundaries_module
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>     Union_of_balls_boundary_3;

  //Requirements of Partner_shellers_module
  struct Is_in_patch;

  //! @}
  
};//end struct T_Space_filling_model_shelling_diagram_surface_encoding_traits


template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits, ParticlesBuilder>::
  Is_in_patch
{
private:
  
  typename PartnerLabelsTraits::Label    m_label;
  
  typename PartnerLabelsTraits::Label    m_label_other;
  
  std::set<typename Molecular_structure_classifier::Particle_handle_with_order> m_interface;

public:

  inline Is_in_patch(Molecular_structure_classifier* classifier = NULL,
		     typename PartnerLabelsTraits::Label label = typename PartnerLabelsTraits::Label(), 
		     typename PartnerLabelsTraits::Label label_other = typename PartnerLabelsTraits::Label())
    : m_label(label),
      m_label_other(label_other)
  {
    if(classifier != NULL)
      this->build(*classifier, label, label_other);
  }

  inline void build(Molecular_structure_classifier& classifier,
		    typename PartnerLabelsTraits::Label label,
		    typename PartnerLabelsTraits::Label label_other)
  {
    classifier.get_particles_at_interface(label, label_other,
					  std::inserter(this->m_interface, this->m_interface.begin()));
    for(unsigned i = 1; i < MediatorLabelsTraits::get_number_of_primitive_labels(); i++)
      classifier.get_particles_at_interface(label, label_other, typename MediatorLabelsTraits::Label(i),
					    std::inserter(this->m_interface, this->m_interface.begin()));
  }
  
  inline bool operator()(typename Union_of_balls_boundary_3::Face_handle face)const
  {
    return this->m_interface.find(face->get_dual_simplex()) != this->m_interface.end();
  }
  
};//end struct Is_in_patch

#endif
