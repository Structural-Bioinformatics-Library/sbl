#ifndef _LANDSCAPE_EXPLORER_STRATIFIED_HPP_
#define _LANDSCAPE_EXPLORER_STRATIFIED_HPP_

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

//TODO: how to initialize the stratified: number of layers, parameters for each layer ?
//Two solutions: either creating parameters for each layer here, either creating a special parameters class with vectors of parameters.
//The number of layers can be set after the parameters, e.g at the first insertion

template <class LandscapeExplorerBase, class Quencher>
class T_Landscape_explorer_stratified
{
public:

  typedef T_Landscape_explorer_stratified<LandscapeExplorerBase, Quencher> Self;

  typedef typename LandscapeExplorerBase::EL_sample_type         EL_sample_type;

  typedef typename LandscapeExplorerBase::EL_sample_rep          EL_sample_rep;

  typedef typename LandscapeExplorerBase::FT                     FT;

  typedef std::vector<LandscapeExplorerBase*>                    Landscape_explorers_stratified;

  class Sample_selector
  {
  };

private:

  Landscape_explorers_stratified m_explorers;

  Quencher                       m_quencher;
  
  unsigned                       m_current_layer;

  Sample_selector                m_selector;
  
public:
  
  inline T_Landscape_explorer_stratified(void)
    : m_current_layer(0)
  {
  }
  
  inline ~T_Landscape_explorer_stratified(void)
  {
    for(unsigned i = 0; i < this->m_explorers.size(); i++)
      delete this->m_explorers[i];
    this->m_explorers.clear();
  }
  
private:

  template <class Parameters>
  inline unsigned get_layer_of(Parameters& parameters, EL_sample_type* s)const
  {
    //get the layer for which the height of s is in the range
    return parameters.get_layer_for_height(s->get_height());
  }

  template <class Parameters>
  inline void change_layer(Parameters& parameters)
  {
    this->m_current_layer = parameters.get_current_layer();
  }
  
  inline LandscapeExplorerBase& get_explorer(void)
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
  template <class Parameters>
  inline void insert(Parameters& parameters, EL_sample_type* s)
  {
    while(parameters.get_number_of_layers() > this->m_explorers.size())
      this->m_explorers.push_back(new LandscapeExplorerBase());
    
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
