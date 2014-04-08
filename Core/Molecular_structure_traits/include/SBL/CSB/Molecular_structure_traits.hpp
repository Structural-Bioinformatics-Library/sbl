#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_TRAITS_HPP_
#define _SBL_CSB_MOLECULAR_STRUCTURE_TRAITS_HPP_

/**
   \file Molecular_structure_traits.hpp
   \brief Traits class defining constant-size objects, constructions and predicates used for Molecular systems.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 2\n
 
   <b>Dependency list</b> :

   \li ABS-core/CSB/Alpha_complex_of_molecular_model_traits.hpp

   \li ABS-core/CSB/Hierarchical_labels_forest.hpp

   <b>External Dependency list</b> :

   \li boost/serialization

   \li CGAL
*/

#ifndef _SBL_CSB_HIERARCHICAL_LABELS_FOREST_HPP_
#include <SBL/CSB/Hierarchical_labels_forest.hpp>
#endif

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace CSB
  {

    template <class ParticleWithSystemLabelTraits,
	      class MolecularModel>      struct T_Molecular_structure_traits;
    
    /**
       \addPackageComponent{Molecular_structure_traits,

       \struct T_Molecular_structure_traits

       \tparam ParticleWithSystemLabelTraits Model of \refPackage{ParticleTraits} with system's labels information.

       \tparam MolecularStructure Geometric model of a molecule where particles have a system's label.
       }
    */
    template <class ParticleWithSystemLabelTraits,
	      class MolecularStructure = 
	      CSB::T_Alpha_complex_of_molecular_model<ParticleWithSystemLabelTraits> 
	      >
    struct T_Molecular_structure_traits
    {

    public:

      typedef T_Molecular_structure_traits
      <ParticleWithSystemLabelTraits, MolecularStructure>         Self;

    public:

      typedef typename ParticleWithSystemLabelTraits::
      Partner_labels_traits                                       Partner_labels_traits;

      typedef T_Hierarchical_labels_forest
      <Partner_labels_traits>                                     Partner_labels_forest;

      typedef  typename ParticleWithSystemLabelTraits::
      Mediator_labels_traits                                      Mediator_labels_traits;

      typedef T_Hierarchical_labels_forest
      <Mediator_labels_traits>                                    Mediator_labels_forest;

      typedef  typename ParticleWithSystemLabelTraits::
      Extra_labels_traits                                         Extra_labels_traits;

      typedef T_Hierarchical_labels_forest
      <Extra_labels_traits>                                       Extra_labels_forest;

      typedef MolecularStructure                                  Molecular_structure;

      typedef typename MolecularStructure::Particle               Particle;

      typedef typename MolecularStructure::Particle_handle        Particle_handle;

      //! @}

    };//end struct T_Molecular_structure_traits

  }//end namespace CSB

}//end namespace SBL

#endif
