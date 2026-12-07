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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_CSB_PARTICLE_INFO_TRAITS_HPP_
#define _SBL_CSB_PARTICLE_INFO_TRAITS_HPP_

/**
   \file Particle_info_traits.hpp
   \brief Base traits class for accessing operations on a ParticleInfo model
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 


   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

namespace SBL
{

  namespace CSB
  {

    template <class ParticleTraits> class T_Particle_info_traits;
    
    /*!
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Particle_info_traits,
       Concept for manipulating particle info attached to a covalent structure.,
       \details Concept for manipulating particle info attached to a covalent structure.
       \tparam ParticleTraits Information to attached to the particle (default is a simple string). It should be comparable (less operator) and streamable.
       }
    */
    template <class ParticleTraits>
    class T_Particle_info_traits
    {
    };
    
  }//end namespace CSB

}//end namespace SBL

#endif
