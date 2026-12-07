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
#ifndef _SBL_MODELS_WATER_LABEL_TRAITS_HPP_
#define _SBL_MODELS_WATER_LABEL_TRAITS_HPP_

/** \file Water_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for the water mediator's label.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None\n
*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

namespace SBL
{

  namespace Models
  {

    /**
       \sbl_add_package_main_class{MolecularSystemLabelsTraits, Water_label_traits,
       Traits class defining mediators' labels for water.,
       Traits class defining mediators' labels for water.
       }
    */
    struct Water_label_traits
    {

      //! \brief Enumerate one label for the water.
      enum Label
	{
	  W_LABEL = 1
	};

      //! \brief Count the number of labels, that is always 1.
      inline static unsigned get_number_of_labels(void)
      {
	return 1;
      }

      //! \brief Count the number of primitive labels, that is always 1. 
      inline static unsigned get_number_of_primitive_labels(void)
      {
	return 1;
      }


      //! \brief Since there is only one label, return the label itself.  
      inline static Label get_parent_of(Label label)
      {
	Label l = label;
	switch(label)
	  {
	  case W_LABEL : l = W_LABEL;break;
	  default     :assert(false);
	  }
	return l;
      }

      //! \brief Return a string representing the label.
      static std::string to_string(Label label)
      {
	std::string s;
	switch(label)
	  {
	  case W_LABEL : s = "W";break;
	  default     :assert(false);
	  }
	return s;
      }

      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is a boolean checking that the input particle is a mediator.
      //! The second member is the corresponding primitive label.
      struct Primitive_label_classifier
      {

	inline bool set_options(boost::program_options::options_description& options)const
	{
	  return false;
	}

	inline bool check_options(std::string& message)const
	{
	  return true;
	}

	inline std::string get_output_prefix(void)const
	{
	  return "";
	}

	inline bool load(unsigned verbose, std::ostream& out)
	{
	  return true;
	}

	template <class Particle>
	std::pair<bool, Label> operator()(const Particle& p)const
	{
	  if(p.residue_name().compare("HOH") == 0 && p.is_hetatm())
	    return std::make_pair(true, W_LABEL);
	  else
	    return std::make_pair(false, W_LABEL);
	}
      };

    };

  }//end namespace Models

}//end namespace SBL

#endif
