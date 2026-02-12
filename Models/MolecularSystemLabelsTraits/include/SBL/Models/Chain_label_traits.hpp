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
#ifndef _SBL_MODELS_CHAIN_LABEL_TRAITS_HPP_
#define _SBL_MODELS_CHAIN_LABEL_TRAITS_HPP_

/** \file Chain_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for molecular complexes defined in a file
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

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

namespace SBL
{

  namespace Models
  {

    /**
       \sbl_add_package_internal_class{MolecularSystemLabelsTraits, 
       \class T_Chain_label_traits

       \brief Model of MolecularSystemLabelTraits for chains.

       \details ...       
       }
    */
    template <class Dummy = void>
    class T_Chain_label_traits
    {

    public:

      typedef T_Chain_label_traits<Dummy>  Self;

      typedef unsigned                      Label;

    private:

      static std::vector<std::string>         s_strings;

      static std::map<std::string, Label>     s_registered_chains;
  
    public:

      inline static unsigned get_number_of_labels(void)
      {
	return Self::s_strings.size();
      }

      inline static unsigned get_number_of_primitive_labels(void)
      {
	return Self::s_strings.size();
      }
  
      inline static Label get_parent_of(Label label)
      {
	return label;
      }

      //! \brief Return the string representation of the labels.
      static std::string to_string(Label label)
      {
	assert(0 < label && label <=  Self::get_number_of_labels());
	return Self::s_strings[label - 1];
      }

      //! \brief Return the chain specification for the given label.
      //! \details For Chain_label_traits, the label itself is the chain identifier.
      static std::string get_chains_spec(Label label)
      {
	return to_string(label);
      }

      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is a boolean checking that the input particle is a partner.
      //! The second member is the corresponding primitive label.
      struct Primitive_label_classifier
      {

      public:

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
	inline std::pair<bool, Label> operator()(const Particle& p)const
	{
	  if(SBL::CSB::is_fake_particle(p) || !SBL::CSB::is_atom_particle(p))
	    return std::make_pair(false, 0);
	
	  std::ostringstream chain_id;
	  chain_id << p.chain_identifier();
	  unsigned n = Self::s_registered_chains.size() + 1;
	  if(Self::s_registered_chains.find(chain_id.str()) == Self::s_registered_chains.end())
	    {
	      Self::s_registered_chains.insert(std::make_pair(chain_id.str(), n));
	      Self::s_strings.push_back(chain_id.str());
	    }
	  else
	    n = Self::s_registered_chains[chain_id.str()];

	  return std::make_pair(true, n);
	}

      };//end class Primitive_label_classifier
  
    };//end class Chain_label_traits

    template <class Dummy>
    std::vector<std::string> 
    T_Chain_label_traits<Dummy>::s_strings;

    template <class Dummy>
    std::map<std::string, typename T_Chain_label_traits<Dummy>::Label> 
    T_Chain_label_traits<Dummy>::s_registered_chains;


    /**
       \sbl_add_package_main_class{MolecularSystemLabelsTraits, Chain_label_traits,
       Model of MolecularSystemLabelTraits for chains.,

       \details ...       
       }
    */
    class Chain_label_traits : public T_Chain_label_traits<>
    {
    };

  }//end namespace Models

}//end namespace SBL

#endif
