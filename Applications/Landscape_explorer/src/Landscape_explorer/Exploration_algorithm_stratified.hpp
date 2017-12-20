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

#ifndef _EXPLORATION_ALGORITHM_STRATIFIED_HPP_
#define _EXPLORATION_ALGORITHM_STRATIFIED_HPP_

/**
\file Exploration_algorithm_stratified.hpp

   \brief Model of exploration algorithm for stratified algorithms.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

//List of classes
template <class SampleSelectorBase>
class T_Sample_selector_for_stratified;


/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Sample_selector_for_stratified

   \brief Model of selector engine with several layers of selectors.

   \details Each layer corresponds to an interval of energy in which\,
   depending on the input parameters\, the selection is picked. 

   \todo NOT YET FINISHED

   \tparam SampleSelectorBase Base selector engine used for each layer.
   }
*/
template <class SampleSelectorBase>
class T_Sample_selector_for_stratified
{

public:

  typedef T_Sample_selector_for_stratified<SampleSelectorBase> Self;

  typedef SampleSelectorBase::EL_sample_type                   EL_sample_type;
  
private:
  
  static std::string              s_init_filename;
  
  std::vector<SampleSelectorBase> m_selectors;
  
  unsigned                        m_current_layer;
    
  public:

  inline T_Sample_selector_for_stratified(void)
    : m_current_layer(0)
  {
  }

  inline ~T_Sample_selector_for_stratified(void)
  {
  }
  
  template <class ExplorationAlgorithm>
  void update(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    unsigned i = this->get_layer(explorer.get_sample(s));
    while(i >= this->m_selectors.size())
      this->m_selectors.push_back(SampleSelectorBase());
    this->m_selectors[i].insert(explorer.get_sample(s));
  }
    
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("init-sample", boost::program_options::value<std::string>(&Self::s_init_filename), "File listing the initial samples.");
  }
    
  bool check_options(std::string& message)const
  {
    std::ostringstream oss;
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
	    return false;	  
	  }
      }
    
    return true;
  }
    
  std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    oss << "_init_file_" << boost::filesystem::path(Self::s_init_filename).stem().string() << "_";
    return oss.str();
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters>
  typename ExplorationAlgorithm::EL_sample_rep operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)
  {
    if(explorer.get_number_of_samples() == 0)
      {
	if(Self::s_init_filename.compare("") != 0)
	  this->load_init_point(explorer, parameters);
	else
	  {
	    EL_sample_type* g = new EL_sample_type(this->m_generator());
	    g->set_height();
	    explorer.insert(parameters, g);
	  }
      }

      this->m_last_generated_sample = new EL_sample_type(this->m_generator());
      this->m_last_generated_sample->set_height();
      typename ExplorationAlgorithm::EL_sample_rep s = parameters.get_sample_rep(this->find_nearest_sample(this->get_last_generated_sample()));
      explorer.set_selection(s);
      return s;
    }


  inline EL_sample_type* get_last_generated_sample(void)
  {
    return this->m_last_generated_sample;
  }                                 
     
  inline EL_sample_type* find_nearest_sample(EL_sample_type* s)
  {
    return this->m_search_engine(s, true);
  }

private:
  
  template <class ExplorationAlgorithm, class ExplorationParameters>
  inline unsigned get_layer(EL_sample_type* s)const
  {
    //s->get_height();
    return 0;
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters>
  void load_init_point(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)const
  {
    std::ifstream in(Self::s_init_filename.c_str());
    // while(!in.eof())
    //   {
	EL_sample_type* s = new EL_sample_type();
	in >> *s;
	if(in.eof() || s->dimension() == 0)
	  delete s;
	else
	  {
	    s->set_height();
	    explorer.insert(parameters, s);
	  }
      // }
    in.close();
  }
};

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine>
std::string T_Sample_selector_for_stratified<ELSampleType, SampleRandomGenerator, SearchEngine>::s_init_filename = "";




















//TODO: how to initialize the stratified: number of layers, parameters for each layer ?
//Two solutions: either creating parameters for each layer here, either creating a special parameters class with vectors of parameters.
//The number of layers can be set after the parameters, e.g at the first insertion

template <class ExplorationAlgorithmBase, class Quencher>
class T_Exploration_algorithm_stratified
{
public:

  typedef T_Exploration_algorithm_stratified<ExplorationAlgorithmBase, Quencher> Self;

  typedef typename ExplorationAlgorithmBase::EL_sample_type         EL_sample_type;

  typedef typename ExplorationAlgorithmBase::EL_sample_rep          EL_sample_rep;

  typedef typename ExplorationAlgorithmBase::FT                     FT;

  typedef std::vector<ExplorationAlgorithmBase*>                    Landscape_explorers_stratified;

  class Sample_selector
  {
  };

private:

  Landscape_explorers_stratified m_explorers;

  Quencher                       m_quencher;
  
  unsigned                       m_current_layer;

  Sample_selector                m_selector;
  
public:
  
  inline T_Exploration_algorithm_stratified(void)
    : m_current_layer(0)
  {
  }
  
  inline ~T_Exploration_algorithm_stratified(void)
  {
    for(unsigned i = 0; i < this->m_explorers.size(); i++)
      delete this->m_explorers[i];
    this->m_explorers.clear();
  }
  
private:

  template <class ExplorationParameters>
  inline unsigned get_layer_of(ExplorationParameters& parameters, EL_sample_type* s)const
  {
    //get the layer for which the height of s is in the range
    return parameters.get_layer_for_height(s->get_height());
  }

  template <class ExplorationParameters>
  inline void change_layer(ExplorationParameters& parameters)
  {
    this->m_current_layer = parameters.get_current_layer();
  }
  
  inline ExplorationAlgorithmBase& get_explorer(void)
  {
    return *this->m_explorers[this->m_current_layer];
  }
  
public:

  inline Sample_selector& get_selector(void)
  {
    return this->m_selector;
  }

  inline EL_sample_rep get_selection(void)const
  {
    return this->get_explorer().get_selection();
  }
  inline void set_selection(EL_sample_rep s)
  {
    this->get_explorer().set_selection(s);
  }                    
  inline unsigned get_number_of_samples(void)const
  {
    unsigned n = 0;
    for(unsigned i = 0; i < this->m_explorers.size(); i++)
      n += this->m_explorers[i]->get_number_of_samples();
    return n;
  }
  inline EL_sample_rep get_last_sample(void)const
  {
    return this->get_explorer().get_last_sample();
  }
  inline EL_sample_type* get_sample(EL_sample_rep s)
  {
    return this->get_explorer().get_sample(s);
  }
  inline unsigned get_number_of_connected_components(void)const
  {
    unsigned cc = 0;
    for(unsigned i = 0; i < this->m_explorers.size(); i++)
      if(this->m_explorers[i].get_number_of_connected_components() > cc)
	cc = this->m_explorers[i].get_number_of_connected_components();
    return cc;
  }
  template <class ExplorationParameters>
  inline bool insert(ExplorationParameters& parameters, EL_sample_type* s)
  {
    while(parameters.get_number_of_layers() > this->m_explorers.size())
      this->m_explorers.push_back(new ExplorationAlgorithmBase());
    
    unsigned layer = this->get_layer_of(parameters, s);
    this->m_explorers[layer].insert(parameters, s);
    
    EL_sample_rep p = this->m_explorers[layer].get_last_sample();
    std::pair<bool, EL_sample_type*> q = this->m_quencher(this->m_explorers[layer].get_sample(p));
    if(q.first)
      {
	layer = this->get_layer_of(parameters, q.second);
	this->m_explorers[layer].insert(parameters, q.second);
      }

    this->change_layer(parameters);
    return q.first;
  }

  template <class OutputIterator>
  inline OutputIterator get_samples(OutputIterator out)const
  {
    for(unsigned i = 0; i < this->m_explorers.size(); i++)
      out = this->get_samples(out);
    return out;
  }

  template <class OutputIterator>
  inline OutputIterator get_minima(OutputIterator out)const
  {
    for(unsigned i = 0; i < this->m_explorers.size(); i++)
      out = this->get_minima(out);
    return out;
  }                      

};

#endif
