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
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _EXPLORATION_ALGORITHM_BASINS_HOPPING_HYBRIDIZED_HPP_
#define _EXPLORATION_ALGORITHM_BASINS_HOPPING_HYBRIDIZED_HPP_

/**
\file Exploration_algorithm_basins_hopping_hybridized.hpp

   \brief Model of exploration algorithm for hybridizing basins hopping with another exploration algorithm.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _EXPLORATION_ALGORITHM_BASINS_HOPPING_HPP_
#include "Exploration_algorithm_basins_hopping.hpp"
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

#include <iostream>
#include <fstream>

//List of classes
template <class SampleSelectorBH, class SampleSelectorHybridizer>
class T_Sample_selector_hybrid_for_BH;


/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Sample_selector_hybrid_for_BH

   \brief Model of selector engine for hybridizing basins hopping.

   \details It alternates the selection between two selectors\, one
   from basins hopping\, and one from another algorithm. The number of
   successive selections of each selectors is parametrizable. By
   default\, the selector will make 100 selections from basins hopping
   selector for 1 selection from the other selector.

   \tparam SampleSelectorBH Base selector engine from basins hopping algorithm -- see class T_Sample_selector_for_BH.

   \tparam SampleSelectorHybridizer Selector engine from another algorithm than basins hopping.
   }
*/
template <class SampleSelectorBH, class SampleSelectorHybridizer>
class T_Sample_selector_hybrid_for_BH
{
public:
  
  typedef T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer> Self;
  
  enum Selector_hybrid_mode
    {
      SELECTOR_MAIN,
      SELECTOR_HYBRID
    };
  
  typedef SBL::Models::T_Conformation_traits<typename SampleSelectorBH::EL_sample_type>                                     Conformation_traits;         
  
private:
  
  static Selector_hybrid_mode s_selector_hybrid_mode;
  
  static std::string   s_init_filename;  
  
  static unsigned      s_nb_main_selector;
  
  static unsigned      s_nb_hybrid_selector;  
  
  unsigned             m_nb_insertion_after_switch;
  
  SampleSelectorBH m_main_selector;
  
  SampleSelectorHybridizer m_hybrid_selector;
  
public:
  
  inline T_Sample_selector_hybrid_for_BH(void)
    : m_nb_insertion_after_switch(0),
      m_main_selector(),
      m_hybrid_selector()
  {
  }

  template <class ExplorationAlgorithm>
  void update(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    this->m_main_selector.update(explorer, s);
    this->m_hybrid_selector.update(explorer, s);

    this->m_nb_insertion_after_switch++;
    switch(Self::s_selector_hybrid_mode)
      {
      case SELECTOR_MAIN   :
	if(Self::s_nb_main_selector == this->m_nb_insertion_after_switch)
	  {
	    this->m_nb_insertion_after_switch = 0;
	    Self::s_selector_hybrid_mode = SELECTOR_HYBRID;
	  }
	break;
      case SELECTOR_HYBRID :
	if(Self::s_nb_hybrid_selector == this->m_nb_insertion_after_switch)
	  {
	    this->m_nb_insertion_after_switch = 0;
	    Self::s_selector_hybrid_mode = SELECTOR_MAIN;
	  }
	break;                  
      }   

  }
  
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("init-sample", boost::program_options::value<std::string>(&Self::s_init_filename), "File listing the initial samples.")
      ("nb-main-selector", boost::program_options::value<unsigned>(&Self::s_nb_main_selector)->default_value(100), "Number of consecutive selections with the main selector.")
      ("nb-hybrid-selector", boost::program_options::value<unsigned>(&Self::s_nb_hybrid_selector)->default_value(1), "Number of consecutive selections with the hybrid selector.");
  }
  
  bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_nb_main_selector == 0)
      {
	oss << "Error: Number of consecutive selections of main selector cannot be 0 !";
	message = oss.str();
	return false;
      }
    if(Self::s_nb_hybrid_selector == 0)
      {
	oss << "Error: Number of consecutive selections of hybrid selector cannot be 0 !";
	message = oss.str();
	return false;
      }                    
    if(Self::s_init_filename.compare("") != 0)
      {
	try
	  {
	    std::ifstream in(Self::s_init_filename.c_str(), std::ios_base::in);
	    
	    if(in.is_open() == 0)
	      {
		std::ostringstream oss;
		oss << "Error: cannot open this init file with a sample: " << Self::s_init_filename;
		message = oss.str();
		return false;
	      }
	    else
	      in.close();
	  }
	catch(std::exception e)
	  {
	    std::ostringstream oss;
	    oss << "Error: cannot open this init file with a sample: " << Self::s_init_filename;
	    message = oss.str();
	    return false;
	  }
      }

      return true;
    }

    std::string get_output_prefix(void)const
    {
      std::ostringstream oss;
      oss << "_init_file_" << boost::filesystem::path(Self::s_init_filename).stem().string() << "_";
      oss << "_main_select_" << Self::s_nb_main_selector << "_";
      if(Self::s_nb_hybrid_selector > 1)
	oss << "_hybrid_select_" << Self::s_nb_hybrid_selector << "_";

      std::string prefix = oss.str();
      while(prefix.find_first_of('.') != std::string::npos)
	prefix.replace(prefix.find_first_of('.'), 1, "dot");

      return prefix;
    }             

  template <class ExplorationAlgorithm, class ExplorationParameters>
  typename ExplorationAlgorithm::EL_sample_rep operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)
  {
    typename ExplorationAlgorithm::EL_sample_rep s;

    if(explorer.get_number_of_samples() == 0)
      {
	//if no file provided, the other selectors manage this case
	if(Self::s_init_filename.compare("") != 0)
	  this->load_init_point(explorer, parameters);
      }   
      
    switch(Self::s_selector_hybrid_mode)
      {
      case SELECTOR_MAIN   : s = this->m_main_selector(explorer, parameters); break;
      case SELECTOR_HYBRID : s = this->m_hybrid_selector(explorer, parameters); break;
      }             
    
    return s;
  }

  inline typename SampleSelectorBH::EL_sample_type* get_last_generated_sample(void)
  {
    switch(Self::s_selector_hybrid_mode)
      {
      case SELECTOR_MAIN   : return this->m_main_selector.get_last_generated_sample(); break;
      case SELECTOR_HYBRID : return this->m_hybrid_selector.get_last_generated_sample(); break;
      default              : assert(false);
      }

    return NULL;
  }
  
  template <class ExplorationParameters>
  inline bool is_existing(ExplorationParameters& parameters, typename SampleSelectorBH::EL_sample_type* s)
  {
    return this->m_main_selector.is_existing(parameters, s) || this->m_hybrid_selector.is_existing(parameters, s);
  }
  
private:
  
  template <class ExplorationAlgorithm, class ExplorationParameters>
  void load_init_point(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)const
    {
      std::string filename = Self::s_init_filename;
      std::ifstream in(filename.c_str());
      assert(in.is_open());
      typename SampleSelectorBH::EL_sample_type* s = new typename SampleSelectorBH::EL_sample_type();
      in >> *s;
      in.close();
      if(Conformation_traits::dimension(*s) == 0)
	delete s;
      else
	{
	  explorer.insert(parameters, s);
	}
    }
};


template <class SampleSelectorBH, class SampleSelectorHybridizer> 
std::string T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::s_init_filename = "";

template <class SampleSelectorBH, class SampleSelectorHybridizer>
typename T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::Selector_hybrid_mode
T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::
s_selector_hybrid_mode = T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::SELECTOR_MAIN;

template <class SampleSelectorBH, class SampleSelectorHybridizer>
unsigned T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::s_nb_main_selector = 100;

template <class SampleSelectorBH, class SampleSelectorHybridizer>
unsigned T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::s_nb_hybrid_selector = 1;  

#endif
