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
#ifndef _SBL_MODELS_IGAg_LABEL_TRAITS_HPP_
#define _SBL_MODELS_IGAg_LABEL_TRAITS_HPP_

/** \file IGAg_label_traits.hpp
    \brief Model of MolecularSystemLabelTraits for immunoglobulin (IG) hierarchical partners' labels with its antigen (Ag).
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
       \sbl_add_package_main_class{MolecularSystemLabelsTraits, IGAg_label_traits,
       Traits class defining  hierarchical partners' labels for immunoglobulin (IG) with an antigen (Ag).,
       Traits class defining  hierarchical partners' labels for immunoglobulin (IG) with an antigen (Ag).
       }
    */
    template <class Dummy = void>
    struct T_IGAg_label_traits
    {

      typedef T_IGAg_label_traits<Dummy> Self;

      //! \brief Enumerate the hierarchical labels in a IG-Ag complex.
      enum Label
	{
	  L_LABEL = 1,
	  H_LABEL = 2,
	  AG_LABEL = 3,
	  IG_LABEL = 4
	};

      //! \brief Count the number of labels, that is always 8.
      inline static unsigned get_number_of_labels(void)
      {
	return 4;
      }

      //! \brief Count the number of primitive labels, that is always 5.
      inline static unsigned get_number_of_primitive_labels(void)
      {
	return 3;
      }

      //! \brief IG and Ag are the roots of the hierarchy, and H1, L1, H2, L2 and Ag are the leaves of the hierarchy. 
      inline static Label get_parent_of(Label label)
      {
	Label l = label;
	switch(label)
	  {
	  case L_LABEL  : l = IG_LABEL;break;
	  case H_LABEL  : l = IG_LABEL;break;
	  case AG_LABEL : l = AG_LABEL;break;
	  case IG_LABEL : l = IG_LABEL;break;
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
	  case L_LABEL  : s = "L";break;
	  case H_LABEL  : s = "H";break;
	  case AG_LABEL : s = "Ag";break;
	  case IG_LABEL : s = "IG";break;
	  default     :assert(false);
	  }
	return s;
      }

      //! \brief Return the chain specification (PDB chain identifiers) for the given label.
      //! \details For IGAg_label_traits, L_LABEL maps to the light chains, H_LABEL to heavy chains,
      //! AG_LABEL to antigen chains, IG_LABEL to the union of light + heavy chains.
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

	static std::string                                 s_igL;

	static std::string                                 s_igH;

	static std::string                                 s_ag;

      public:

	//! \brief Return the chain spec (PDB chain identifiers) for the given label.
	static std::string get_chains_spec(Label label)
	{
	  switch(label)
	    {
	    case L_LABEL  : return s_igL;
	    case H_LABEL  : return s_igH;
	    case AG_LABEL : return s_ag;
	    case IG_LABEL : return s_igL + s_igH;
	    default       : assert(false); return "";
	    }
	}

	inline bool set_options(boost::program_options::options_description& options)const
	{
	  options.add_options()
	    ("igL",boost::program_options::value<std::string>(&Primitive_label_classifier::s_igL),"Specifying the light chains of IG: regexp  [A-Z]+")
	    ("igH",boost::program_options::value<std::string>(&Primitive_label_classifier::s_igH),"Specifying the heavy chains of IG: regexp  [A-Z]+")
	    ("ag",boost::program_options::value<std::string>(&Primitive_label_classifier::s_ag),"Specifying Ag: regexp  [A-Z]+");
	  return true;
	}

	inline bool check_options(std::string& message)const
	{
	  if(Primitive_label_classifier::s_igL.compare("") == 0)
	    {
	      message = "Error: you have to specify the light chains of IG.";
	      return false;
	    }
	  else if(Primitive_label_classifier::s_igH.compare("") == 0)
	    {
	      message = "Error: you have to specify the heavy chains of IG.";
	      return false;
	    }
	  else if(Primitive_label_classifier::s_ag.compare("") == 0)
	    {
	      message = "Error: you have to specify Ag.";
	      return false;
	    }
	  return true;
	}

	inline std::string get_output_prefix(void)const
	{
	  std::string prefix;
	  prefix += "_igL_" + Primitive_label_classifier::s_igL + "_";
	  prefix += "_igH_" + Primitive_label_classifier::s_igH + "_";
	  prefix += "_ag_" + Primitive_label_classifier::s_ag + "_";
	  return prefix;
	}

	inline bool load(unsigned verbose, std::ostream& out)
	{
	  if(verbose)
	    {
	      out << "Attribution of labels:" << std::endl;
	      out << "-- chains in light chains of IG:";
	      for(unsigned i = 0; i < Primitive_label_classifier::s_igL.size(); i++)
		out << " " << Primitive_label_classifier::s_igL.at(i);
	      out << std::endl;
	      out << "-- chains in heavy chains of IG:";
	      for(unsigned i = 0; i < Primitive_label_classifier::s_igH.size(); i++)
		out << " " << Primitive_label_classifier::s_igH.at(i);
	      out << std::endl;
	      out << "-- chains in AG:";
	      for(unsigned i = 0; i < Primitive_label_classifier::s_ag.size(); i++)
		out << " " << Primitive_label_classifier::s_ag.at(i);
	      out << std::endl;
	    }
	  return true;
	}

	template <class Particle>
	std::pair<bool, Label> operator()(const Particle& p)const
	{
	  if(p.is_hetatm())
	    return std::make_pair(false, L_LABEL);
	    
	  if(Primitive_label_classifier::s_igL.find_first_of(p.chain_identifier()) != std::string::npos)
	    return std::make_pair(true, L_LABEL);
	  else if(Primitive_label_classifier::s_igH.find_first_of(p.chain_identifier()) != std::string::npos)
	    return std::make_pair(true, H_LABEL);
	  else if(Primitive_label_classifier::s_ag.find_first_of(p.chain_identifier()) != std::string::npos)
	    return std::make_pair(true, AG_LABEL);
	  else
	    return std::make_pair(false, L_LABEL);
	}
      };
  
    };

    template <class Dummy>
    std::string T_IGAg_label_traits<Dummy>::Primitive_label_classifier::s_ag = "";

    template <class Dummy>
    std::string T_IGAg_label_traits<Dummy>::Primitive_label_classifier::s_igL = "";

    template <class Dummy>
    std::string T_IGAg_label_traits<Dummy>::Primitive_label_classifier::s_igH = "";

    struct IGAg_label_traits : public T_IGAg_label_traits<>{};

  }//end namespace Models

}//end namespace SBL

#endif
