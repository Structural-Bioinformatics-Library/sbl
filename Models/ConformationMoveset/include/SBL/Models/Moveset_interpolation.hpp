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
// Author(s)     : Christine Roth
//                 Frédéric Cazals
//                 Tom Dreyfus
//                 
// Contact       : sbl-contact@inria.fr
//

#ifndef _SBL_MODELS_MOVESET_INTERPOLATION_HPP_
#define _SBL_MODELS_MOVESET_INTERPOLATION_HPP_


/**
   \file Moveset_interpolation.hpp

   \brief Moveset of the conformation by interpolation between two conformations.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/


#ifndef _SBL_MODELS_MOVESET_GLOBAL_HPP_
#include <SBL/Models/Moveset_global.hpp>
#endif

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace Models
  {
    /**
       \sbl_add_package_main_class{ConformationMoveset, T_Moveset_interpolation,
       Moveset of the conformation by interpolation between two conformations,
       \details Moveset of the conformation by interpolation between two conformations

       \tparam ConformationType Type of the conformation from which a moveset is realized.

       \tparam Distance Functor returning the distance between two conformations.
       }
    */
    /**[concept-conformation-moveset]*/
    template <class ConformationType, class Distance>
    class T_Moveset_interpolation
    {

    public:

      typedef T_Moveset_interpolation<ConformationType, Distance> Self;

      typedef SBL::Models::T_Conformation_traits<ConformationType>                                     Conformation_traits;
      typedef typename Conformation_traits::FT                                                     FT;

      typedef T_Moveset_global<ConformationType>                  Moveset_global;
      
    private:
      
      Distance                                m_distance;

      Moveset_global                          m_moveset_global;

      const ConformationType*                 m_ref;
            
    public:

      T_Moveset_interpolation(void)
	: m_distance(),
	  m_moveset_global(),
	  m_ref(NULL)
      {
      }

      inline void set_reference_conformation(const ConformationType& ref)
      {
	this->m_ref = &ref;
      }
      
      inline ConformationType* operator()(const FT& delta, const ConformationType& C)
      {
	//If there is no reference, we can extend in any direction                                                                       
	//because we have only the input conformation.
	if(this->m_ref == NULL)
	  return this->m_moveset_global(delta, C);

	FT distance = this->m_distance(C, *this->m_ref);
	assert(distance > 0);
	std::vector<FT> coords;
	for(std::size_t i = 0; i < Conformation_traits::dimension(C); i++)
	  coords.push_back(Conformation_traits::at(C, i) + (Conformation_traits::at(*this->m_ref, i) - Conformation_traits::at(C, i)) / (distance / delta));
	ConformationType* interp = new ConformationType();
	Conformation_traits::build(coords.size(), coords.begin(), coords.end(), *interp);
	return interp;
      }
    };
    /**[concept-conformation-moveset]*/

  }//end namespace Models

}//end namespace SBL

#endif
