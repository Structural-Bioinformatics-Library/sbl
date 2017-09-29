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
#ifndef _SBL_CSB_GET_PARTICLE_DEFAULT_HPP_
#define _SBL_CSB_GET_PARTICLE_DEFAULT_HPP_

/** \file Get_particle_default.hpp
   \brief Model of Distance for defining a distance between conformations.
   \author T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes 
    template <class Conformation, class ParticleRep>
    class T_Get_particle_default;

    /**
       \sbl_add_package_main_class{Molecular_distances, T_Get_particle_default,
       Model of Distance for defining distance between two conformations,

       NT: should be (double\, float\, or even complex)


       }
    */
    template <class Conformation, class ParticleRep>
    class T_Get_particle_default
    {

    public:
    
      typedef T_Get_particle_default<Conformation, ParticleRep>   Self;

      //a Point_3 from CGAL
      typedef ParticleRep                                         Particle_rep;

      typedef SBL::Models::T_Conformation_traits<Conformation>    Conformation_traits;

      typedef typename Conformation_traits::FT                    FT;
      
    public: 

      inline ParticleRep operator()(const Conformation& p, std::size_t i)const;
  
    };//end class T_Get_particle_default

    //Implementation
  
    template <class Conformation, class ParticleRep>
    ParticleRep
    T_Get_particle_default<Conformation, ParticleRep>::
    operator()(const Conformation& p, std::size_t i)const
    {
      std::size_t dim = Conformation_traits::dimension(p);
      assert(dim % 3 == 0);
      assert(i < dim / 3);
    
      return ParticleRep(Conformation_traits::at(p, i*3),
			 Conformation_traits::at(p, i*3+1),
			 Conformation_traits::at(p, i*3+2));
    }
    
  }//end namespace CSB
  
}//end namespace SBL



#endif
