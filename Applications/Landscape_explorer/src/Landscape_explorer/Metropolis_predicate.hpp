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

#ifndef _SBL_CSB_METROPOLIS_PREDICATE_HPP_
#define _SBL_CSB_METROPOLIS_PREDICATE_HPP_

/**
   \file Metropolis_predicate.hpp

   \brief Metropolis based predicate.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _BOOST_FORMAT_HPP_
#define _BOOST_FORMAT_HPP_
#include <boost/format.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_RANDOM_HPP_
#define _BOOST_RANDOM_HPP_
#include <boost/random.hpp>
#endif

#ifndef _BOOST_GENERATOR_ITERATOR_HPP_
#define _BOOST_GENERATOR_ITERATOR_HPP_
#include <boost/generator_iterator.hpp>
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif

namespace SBL
{

  namespace CSB
  {
    
    //List of classes
    template <class FT> class T_Metropolis_predicate;

    /**
       \sbl_add_package_internal_class{Landscape_explorer,

       \class T_Metropolis_predicate

       \brief Metropolis based predicate.

       \details Metropolis based predicate.

       \tparam FT Number type used in the test (default is double).
       }
    */
    template <class FT = double>
    class T_Metropolis_predicate
    {

      //Types

    public:

      typedef T_Metropolis_predicate<FT>                 Self;
      
      typedef boost::mt19937                             RNG_type;

      //Attributes
      //! \name Attributes
      //! @{
    private:

      //Parameters

      //Boltzmann constant for acceptance rate in metropolis test.
      FT                          m_Boltz_K;
      
      FT                          m_T;

      //Internal

      //Random Number Generator
      RNG_type                    m_rng;

      //Distribution for the random numbers
      boost::uniform_real<>       m_distribution;

      //Dice to roll random numbers
      boost::variate_generator
      <RNG_type,
       boost::uniform_real<> >    m_dice;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Metropolis_predicate(const FT& Boltz_K = 1., const FT& T = 0);
      
      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      inline bool operator()(const FT& x, bool is_random_dice = true);

      //! @}
      //! \name Internal
      //! @{

    private:

      //Return the Metropolis criterion between 0 (never accept) and 1 (always accept).
      inline FT compute_Metropolis_criterion(const FT& x)const;

      //Generate a random number in [0, 1] and compare it to the Metropolis criterion.
      inline bool accept_Metropolis_criterion(const FT& x, bool is_random_dice);

      //! @}

    };//end class T_Metropolis_predicate

    //Implementation

    template <class FT>
    T_Metropolis_predicate<FT>::T_Metropolis_predicate(const FT& Boltz_K, const FT& T)
      : m_Boltz_K(Boltz_K),
	m_T(T),
	m_rng(std::time(NULL)),
	m_distribution(boost::uniform_real<>(0,1)),
	m_dice(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution))
    {
    }

    template <class FT>
    bool
    T_Metropolis_predicate<FT>::
    operator()(const FT& x, bool is_random_dice)
    {
      //If the input value is not strictely positive,  accept, otherwise we test.
      return !(0 < x) || this->accept_Metropolis_criterion(x, is_random_dice);
    }

    template <class FT>
    FT
    T_Metropolis_predicate<FT>::
    compute_Metropolis_criterion(const FT& x)const
    {
      assert(0 < x);
      
      FT expo = x / (this->m_Boltz_K*this->m_T);
      FT metro = std::exp(-expo);
      assert(metro >= 0 && metro <= 1);
      return metro;
    }

    template <class FT>
    bool
    T_Metropolis_predicate<FT>::
    accept_Metropolis_criterion(const FT& x, bool is_random_dice)
    {
      FT dice = 0.5;
      if(is_random_dice)
	dice = this->m_dice();
      return this->compute_Metropolis_criterion(x) > dice;
    }
  
  }//end namespace CSB

}//end namespace SBL

#endif
