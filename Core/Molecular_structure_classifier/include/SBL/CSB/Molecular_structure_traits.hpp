// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_TRAITS_HPP_
#define _SBL_CSB_MOLECULAR_STRUCTURE_TRAITS_HPP_

/**
   \file Molecular_structure_traits.hpp
   \brief Traits class defining constant-size objects, constructions and predicates used for Molecular systems.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 2\n
 
   <b>Dependency list</b> :

   \li SBL/CSB/Alpha_complex_of_molecular_model_traits.hpp

   \li SBL/CSB/Hierarchical_labels_forest.hpp

   <b>External Dependency list</b> :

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

namespace SBL
{

  namespace CSB
  {

    template <class ParticleWithSystemLabelTraits,
	      class MolecularModel>      class T_Molecular_structure_traits;
    
    /**
       \sbl_add_package_main_class{Molecular_structure_classifier, T_Molecular_structure_traits,
       Traits clas defining types used for the Molecular Structure Classifier,

       \tparam ParticleWithSystemLabelTraits Model of \sbl_ref_package{ParticleTraits} with system's labels information.

       \tparam MolecularStructure Geometric model of a molecule where particles have a system's label.
       }
    */
    template <class ParticleWithSystemLabelTraits,
	      class MolecularStructure = 
	      CSB::T_Alpha_complex_of_molecular_model<ParticleWithSystemLabelTraits> 
	      >
    class T_Molecular_structure_traits
    {

    public:

      typedef T_Molecular_structure_traits
      <ParticleWithSystemLabelTraits, MolecularStructure>         Self;

    public:

      typedef ParticleWithSystemLabelTraits                       Particle_traits;

      typedef typename Particle_traits::Particle_type             Particle_type;

      //! \copydoc SBL::Models::T_Particle_with_system_label_traits::Partner_labels_traits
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

      //! Geometric representation of a molecule where particles have a label.
      typedef MolecularStructure                                  Molecular_structure;

      typedef typename MolecularStructure::Particle_vertex        Particle_vertex;

      typedef typename MolecularStructure::Particle_vertex_handle Particle_vertex_handle;
      
      typedef typename GT::template T_Triangulation_extension_3<Molecular_structure>::Vertex_handle_with_order   Particle_vertex_handle_with_order;


      typedef boost::tuple<Particle_vertex_handle, Particle_vertex_handle>      Contact;

      typedef boost::tuple<Particle_vertex_handle_with_order, Particle_vertex_handle_with_order> Contact_with_order;

      //! @}

    };//end class T_Molecular_structure_traits

  }//end namespace CSB

}//end namespace SBL

#endif
