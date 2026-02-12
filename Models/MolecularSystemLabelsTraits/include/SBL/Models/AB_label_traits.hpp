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
#ifndef _SBL_MODELS_AB_LABEL_TRAITS_HPP_
#define _SBL_MODELS_AB_LABEL_TRAITS_HPP_

/** \file AB_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for binary molecular complexes A and B.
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

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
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
       \sbl_add_package_main_class{MolecularSystemLabelsTraits, AB_label_traits,
       Traits class defining partners' labels for binary molecular complexes A and B.,
       Traits class defining partners' labels for binary molecular complexes A and B.
       }
    */
    template <class Dummy = void>
    struct T_AB_label_traits
    {

      typedef T_AB_label_traits<Dummy> Self; 

      //! \brief Enumerate the two possible labels A and B.
      enum Label
	{
	  A_LABEL = 1,
	  B_LABEL = 2
	};

      //! \brief Count the number of labels, that is always 2.
      inline static unsigned get_number_of_labels(void)
      {
	return 2;
      }

      //! \brief Count the number of primitive labels, that is always 2.
      inline static unsigned get_number_of_primitive_labels(void)
      {
	return 2;
      }
  
      //! \brief All labels being primitives, return the input label itself.
      inline static Label get_parent_of(Label label)
      {
	Label l = label;
	switch(label)
	  {
	  case A_LABEL : l = A_LABEL;break;
	  case B_LABEL : l = B_LABEL;break;
	  default     :assert(false);
	  }
	return l;
      }

      //! \brief Return the string representation of the labels.
      static std::string to_string(Label label)
      {
	std::string s;
	switch(label)
	  {
	  case A_LABEL : s = "A";break;
	  case B_LABEL : s = "B";break;
	  default     :assert(false);
	  }
	return s;
      }

      //! \brief Return the chain specification (PDB chain identifiers) for the given label.
      //! \details For AB_label_traits, A_LABEL maps to the first partner's chains
      //! and B_LABEL maps to the second partner's chains, as provided via -P options.
      //! Forwards to Primitive_label_classifier::get_chains_spec.
      static std::string get_chains_spec(Label label)
      {
	return Primitive_label_classifier::get_chains_spec(label);
      }

      //! \brief Functor returning a pair classifying a particle.
      //! \details The first member is a boolean checking that the input particle is a partner.
      //! The second member is the corresponding primitive label.
      struct Primitive_label_classifier
      {

      private:

	static std::vector<std::string>                    s_partners;

      public:

	//! \brief Return the chain spec (PDB chain identifiers) for the given label.
	static std::string get_chains_spec(Label label)
	{
	  switch(label)
	    {
	    case A_LABEL : return s_partners.size() > 0 ? s_partners[0] : to_string(label);
	    case B_LABEL : return s_partners.size() > 1 ? s_partners[1] : to_string(label);
	    default     : assert(false); return "";
	    }
	}

	inline void add_partner(const std::string& partner)
	{
	  Primitive_label_classifier::s_partners.push_back(partner);
	}

      public:

	inline bool set_options(boost::program_options::options_description& options)const
	{
	  options.add_options()
	    ("partners,P",boost::program_options::value<std::vector<std::string> >(&Primitive_label_classifier::s_partners),"Specifying one of the two partners (AB): regexp  [A-Z]+");
	  return true;
	}

	inline bool check_options(std::string& message)const
	{
	  if(Primitive_label_classifier::s_partners.size() != 2)
	    {
	      std::ostringstream oss;
	      oss << "Invalid number of partners: should be 2 but is " << Primitive_label_classifier::s_partners.size();
	      message = oss.str();
	      return false;
	    }
	  return true;
	}

	inline std::string get_output_prefix(void)const
	{
	  std::string prefix;
	  for(unsigned i = 0; i < Primitive_label_classifier::s_partners.size(); i++)
	    prefix += "_P_" + Primitive_label_classifier::s_partners[i] + "_";
	  prefix += "_";
	  return prefix;
	}

	inline bool load(unsigned verbose, std::ostream& out)
	{
	  if(verbose)
	    {
	      out << "Attribution of labels:" << std::endl;
	      out << "-- chains in partner A:";
	      for(unsigned i = 0; i < Primitive_label_classifier::s_partners[0].size(); i++)
		out << " " << Primitive_label_classifier::s_partners[0].at(i);
	      out << std::endl;
	      
	      out << "-- chains in partner B:";
	      for(unsigned i = 0; i < Primitive_label_classifier::s_partners[1].size(); i++)
		out << " " << Primitive_label_classifier::s_partners[1].at(i);
	      out << std::endl;
	    }
	  return true;
	}

	template <class Particle>
	inline std::pair<bool, Label> operator()(const Particle& p)const
	{
	  assert(Primitive_label_classifier::s_partners.size() == 2);
	  if(p.residue_name().compare("HOH") == 0)
	    return std::make_pair(false, A_LABEL);
	    
	  if(Primitive_label_classifier::s_partners[0].find_first_of(p.chain_identifier()) != std::string::npos)
	    return std::make_pair(true, A_LABEL);
	  else if(Primitive_label_classifier::s_partners[1].find_first_of(p.chain_identifier()) != std::string::npos)
	    return std::make_pair(true, B_LABEL);
	  else
	    return std::make_pair(false, A_LABEL);
	}
      };

 
    };

    template <class Dummy>
    std::vector<std::string> T_AB_label_traits<Dummy>::Primitive_label_classifier::s_partners;

    struct AB_label_traits : public T_AB_label_traits<>{};

  }//end namespace Models

}//end namespace SBL

#endif
