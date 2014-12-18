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
#ifndef _SBL_CSB_MOLECULAR_INTERFACES_TRAITS_HPP_
#define _SBL_CSB_MOLECULAR_INTERFACES_TRAITS_HPP_

/**
   \file Molecular_interfaces_traits.hpp
   \brief Traits class defining the data structures encoding the Voronoi interfaces.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 3\n
 
   <b>Dependency list</b> :

   \li SBL/CSB/Molecular_interface_data_structure_base.hpp

   \li SBL/CSB/Bicolor_interface_data_structure.hpp

   \li SBL/CSB/Mediated_interface_data_structure.hpp

   \li SBL/CSB/Tricolor_interface_data_structure.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL

   \li boost/iterator

   \li boost/graph
*/

#ifndef _SBL_CSB_MOLECULAR_INTERFACE_DATA_STRUCTURE_BASE_HPP_
#include <SBL/CSB/Molecular_interface_data_structure_base.hpp>
#endif

#ifndef _SBL_CSB_BICOLOR_INTERFACE_DATA_STRUCTURE_HPP_
#include <SBL/CSB/Bicolor_interface_data_structure.hpp>
#endif

#ifndef _SBL_CSB_MEDIATED_INTERFACE_DATA_STRUCTURE_HPP_
#include <SBL/CSB/Mediated_interface_data_structure.hpp>
#endif

#ifndef _SBL_CSB_TRICOLOR_INTERFACE_DATA_STRUCTURE_HPP_
#include <SBL/CSB/Tricolor_interface_data_structure.hpp>
#endif

namespace SBL
{

  namespace CSB
  {


    //List of classes
    template <class ParticleWithSystemLabelTraits, class MolecularModel> 
    class T_Molecular_interfaces_traits;
    
    /**
       \addPackageComponent{Molecular_interfaces,

       \class T_Molecular_interfaces_traits

       \brief Traits class defining the different kind of molecular interfaces.

       \tparam ParticleWithSystemLabelTraits Traits class defining a particle with its system's label.

       \tparam MolecularModel Geometric model of a molecular structure.
       }
    */
    template<class ParticleWithSystemLabelTraits, 
	     class MolecularModel =
	     CSB::T_Alpha_complex_of_molecular_model<ParticleWithSystemLabelTraits>
	     >
    class T_Molecular_interfaces_traits
    {
      
    public:

      typedef T_Molecular_interfaces_traits<ParticleWithSystemLabelTraits, 
					   MolecularModel>                Self;

      //! \internal
      //! \name Internal Public Types
      //! @{

    public:

      //! \internal
      //! \brief Wrapper for a connected component of any kind of interface.
      typedef T_Molecular_interface_connected_component_data_structure
      <ParticleWithSystemLabelTraits, MolecularModel>                  Molecular_interface_connected_component_data_structure;

      typedef T_Bicolor_interface_data_structure_base
      <Molecular_interface_connected_component_data_structure>         Bicolor_interface_connected_component;

      typedef T_Mediated_interface_data_structure_base
      <Molecular_interface_connected_component_data_structure>         Mediated_interface_connected_component;

      typedef T_Tricolor_interface_data_structure_base
      <Molecular_interface_connected_component_data_structure>         Tricolor_interface_connected_component;

      //! \internal
      //! \brief Base wrapper for a molecular interface.
      typedef T_Molecular_interface_data_structure_base
      <Bicolor_interface_connected_component>                          Bicolor_interface_base;

      //! \internal
      //! \brief Base wrapper for a molecular interface.
      typedef T_Molecular_interface_data_structure_base
      <Mediated_interface_connected_component>                         Mediated_interface_base;

      //! \internal
      //! \brief Base wrapper for a molecular interface.
      typedef T_Molecular_interface_data_structure_base
      <Tricolor_interface_connected_component>                         Tricolor_interface_base;

      //! @}
      //! \name Public Types
      //! @{

    public:

      //! Representation of a bicolor interface.
      typedef T_Bicolor_interface_data_structure_base
      <Bicolor_interface_base>                                         Bicolor_interface;

      //! Representation of a mediated interface.
      typedef T_Mediated_interface_data_structure_base
      <Mediated_interface_base>                                        Mediated_interface;

      //! Representation of a tricolor interface.
      typedef T_Tricolor_interface_data_structure_base
      <Tricolor_interface_base>                                        Tricolor_interface;

      //! @}
            
    };// end class T_Molecular_interfaces_traits

  }//end namespace CSB

}//end namespace SBL

#endif
