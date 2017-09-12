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

#ifndef _SBL_MODELS_MOVESET_GLOBAL_HPP_
#define _SBL_MODELS_MOVESET_GLOBAL_HPP_


/**
   \file Moveset_global.hpp

   \brief Moveset of the conformation as a whole.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/


#ifndef _BOOST_RANDOM_HPP_
#define _BOOST_RANDOM_HPP_
#include <boost/random.hpp>
#endif

#ifndef _BOOST_GENERATOR_ITERATOR_HPP_
#define _BOOST_GENERATOR_ITERATOR_HPP_
#include <boost/generator_iterator.hpp>
#endif

#ifndef _BOOST_MATH_DISTRIBUTIONS_NORMAL_HPP_
#define _BOOST_MATH_DISTRIBUTIONS_NORMAL_HPP_
#include <boost/math/distributions/normal.hpp>
#endif

#ifndef _BOOST_DATE_TIME_POSIX_TIME_POSIX_TIME_HPP_
#define _BOOST_DATE_TIME_POSIX_TIME_POSIX_TIME_HPP_
#include <boost/date_time/posix_time/posix_time.hpp>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace Models
  {

    /**
       \sbl_add_package_main_class{ConformationMoveset, T_Moveset_global,
       Moveset of the conformation as a whole.,

       \details Moveset of the conformation as a whole.

       \tparam ConformationType Type of the conformation from which a moveset is realized.
       }
    */
    template<class ConformationType>
    class T_Moveset_global
    {

    public:

      typedef T_Moveset_global<ConformationType> Self;

      typedef SBL::Models::T_Conformation_traits<ConformationType>                                     Conformation_traits;
      typedef typename Conformation_traits::FT                                                     FT;

      typedef boost::mt19937                     RNG_type;
      
    private:
      
      RNG_type                                m_rng;
      
      boost::normal_distribution<>            m_distribution_normal;

      boost::variate_generator<RNG_type, boost::normal_distribution<> > m_dice_normal;
      
    public:

      T_Moveset_global(void)
	: m_rng(std::time(NULL)),
	  m_distribution_normal(),
	  m_dice_normal(boost::variate_generator<RNG_type, boost::normal_distribution<> >(this->m_rng, this->m_distribution_normal))
      {
      }
      
      inline ConformationType* operator()(const FT& delta, const ConformationType& C)
      {
	std::vector<FT> coordinates;
	this->make_uniform_displace_on_sphere(delta, C, std::back_inserter(coordinates));
	ConformationType* c = new ConformationType();
	Conformation_traits::build(coordinates.size(), coordinates.begin(), coordinates.end(), *c);
	return c;
      }

    private:
 
      template <class OutputIterator>
      inline OutputIterator make_uniform_displace_on_sphere(const FT& delta, const ConformationType& C, OutputIterator out)
      {
	std::vector<FT> displaces;
	for(std::size_t i = 0; i < Conformation_traits::dimension(C); i++)
	  displaces.push_back(this->m_dice_normal());

	FT squared_norm = 0;
	for(std::size_t i = 0; i < Conformation_traits::dimension(C); i++)
	  squared_norm += displaces[i]*displaces[i];
      
	FT norm = CGAL::sqrt(squared_norm);

	for(std::size_t i = 0; i < Conformation_traits::dimension(C); i++)
	  *out = Conformation_traits::at(C,i) + delta * displaces[i]/norm;
	
	return out;
      }
    };

  }//end namespace Models

}//end namespace SBL

#endif
