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

#ifndef _EXPLORATION_ALGORITHM_TRRT_HPP_
#define _EXPLORATION_ALGORITHM_TRRT_HPP_

/**
\file Exploration_algorithm_TRRT.hpp

   \brief Model of exploration algorithm for TRRT.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif


#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include<boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#define _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#include <boost/graph/connected_components.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif


//List of classes
template <class ELSampleType, class SampleSelector, class SampleExtender>
class T_Exploration_algorithm_TRRT;
template <class ELSampleType, class SampleRandomGenerator, class SearchEngine>
class T_Sample_selector_for_TRRT;
template <class ELSampleType>
class T_Sample_extender_for_TRRT;

/**
   \sbl_add_package_internal_class{Landscape_explorer,
   \class T_Exploration_algorithm_TRRT

   \brief  Model of exploration algorithm for TRRT.

   \details It implements the Rapid Random Tree algorithm as an
   exploration algorithm. It maintains a database of conformations
   using a graph representation and a Union-Find data structure. When
   a conformation is about to be inserted\, the selector engine first
   checks if it already exists: if not\, it is inserted in both data
   structures. Then\, if there is a selection (i.e the algorithm is
   not initializing the database)\, the selection and the new inserted
   conformation are linked. 

   This engine allows also the graph to be a forest (when initialized
   with several conformations). In this particular case\, the selector
   engine find the nearest neighbor in the database of the new
   inserted conformation: if these two conformations are not in the
   same connected component\, they are linked.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representationas a D-dimensional point).

   \tparam SampleSelector Selector engine used with the base TRRT algorithm -- see T_Sample_selector_for_TRRT .

   \tparam SampleExtender Extender engine used with the base TRRT algorithm -- see T_Sample_extender_for_TRRT .
   }
*/
template <class ELSampleType, class SampleSelector, class SampleExtender>
class T_Exploration_algorithm_TRRT
{
public:

  typedef T_Exploration_algorithm_TRRT<ELSampleType, SampleSelector, SampleExtender> Self;

  typedef SampleSelector                                    Sample_selector;

  typedef SampleExtender                                    Sample_extender;
  
  typedef ELSampleType                                      EL_sample_type;
  typedef SBL::Models::T_Conformation_traits<ELSampleType>                                     Conformation_traits;
  typedef typename Conformation_traits::FT                                                     FT;

  typedef boost::adjacency_list<boost::vecS,
				boost::vecS,
				boost::undirectedS,
				EL_sample_type*>            Tree;

  typedef boost::graph_traits<Tree>                         Tree_traits;
  
  typedef typename Tree_traits::vertex_descriptor           EL_sample_rep;

  typedef std::map<EL_sample_type*, EL_sample_rep>          EL_sample_type_to_rep_map;

  typedef SBL::CADS::Union_find_default                     Union_find;

private:
  
  Tree            m_tree;

  bool            m_has_selection;

  EL_sample_rep   m_selection;

  Union_find      m_ufe;

  Sample_selector m_selector;

  Sample_extender m_sample_extender;

  // std::ofstream   m_out_graph;
  
public:
  
  inline T_Exploration_algorithm_TRRT(void)
    : m_has_selection(false)//  ,
      // m_out_graph("trrt_graph.txt")
  {
  }
  
  inline ~T_Exploration_algorithm_TRRT(void)
  {
  }

  inline Sample_selector& get_selector(void)
  {
    return this->m_selector;
  }
  
  inline EL_sample_rep get_selection(void)const
  {
    return this->m_selection;
  }
  
  inline void set_selection(EL_sample_rep s)
  {
    this->m_has_selection = true;
    this->m_selection = s;
  }

  inline EL_sample_type* get_last_generated_sample(void)
  {
    return this->m_selector.get_last_generated_sample();
  }

  inline Sample_extender& get_extender(void)
  {
    return this->m_sample_extender;
  }       
  
  inline unsigned get_number_of_samples(void)const
  {
    return boost::num_vertices(this->m_tree);
  }
  inline EL_sample_type* get_sample(EL_sample_rep s)
  {
    return this->m_tree[s];
  }
  inline EL_sample_rep get_last_sample(void)const
  {
    return boost::num_vertices(this->m_tree) - 1;
  }
  inline EL_sample_type* get_last_minimum(void)
  {
    return NULL;
  }

  inline unsigned get_number_of_connected_components(void)const
  {
    return this->m_ufe.get_number_of_independent_sets();
  }
  
  template <class ExplorationParameters>
  inline bool  insert(ExplorationParameters& parameters, EL_sample_type* s)
  {
    if(this->get_number_of_samples() > 0 && this->get_selector().is_existing(parameters, s))
      return false;

    EL_sample_rep u = boost::add_vertex(s, this->m_tree);
    this->m_ufe.make_set();

    if(this->m_has_selection)
      {
	boost::add_edge(this->get_selection(), u, this->m_tree);
	this->m_tree[this->get_selection()];
	this->m_ufe.union_sets(this->m_ufe[u], this->m_ufe[this->get_selection()]);
	
	EL_sample_rep v = parameters.get_sample_rep(this->get_selector().find_nearest_sample(s));
	if(v != this->get_selection())
	  {
	    boost::add_edge(v, u, this->m_tree);
	    this->m_ufe.union_sets(this->m_ufe[u], this->m_ufe[v]);
	  }
      }


    parameters.update_after_insertion(*this, this->get_last_sample());
    return true;
  }

  template <class OutputIterator>
  inline OutputIterator get_samples(OutputIterator out)const
  {
    for(typename Tree_traits::vertex_iterator it = boost::vertices(this->m_tree).first; it != boost::vertices(this->m_tree).second; it++)
      *out = this->m_tree[*it];
    return out;
  }

  template <class OutputIterator>
  inline OutputIterator get_minima(OutputIterator out)const
  {
    return out;
  }
};


/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Sample_selector_for_TRRT

   \brief Model of selector engine for TRRT.

   \details It generates a random conformation and look for its
   nearest neighbor in the algorithm database. The nearest neighbor is
   found using a spatial search engine. Note that queries on the
   spatial search engine are on conformations that are not inserted in
   the algorithm database. However\, conformations found by the spatial
   search engine are always in the algorithm database. Thus\, the
   representation of a conformation in the algorithm database cannot
   be used for spatial search. To overcome this situation\, the
   parameters class T_Exploration_parameters_with_sample_map provides
   a map from sample types to sample representations in the algorithm
   database : this parameters class has to be used when this selector
   is used.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representationas a D-dimensional point).

   \tparam SampleRandomGenerator Functor building a new random conformation .

   \tparam SearchEngine Spatial search engine for finding the nearest neighbor of a given conformation -- see \sbl_ref_package{Spatial_search} .
   }
*/
template <class ELSampleType, class SampleRandomGenerator, class SearchEngine>
class T_Sample_selector_for_TRRT
{

public:

  typedef T_Sample_selector_for_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine> Self;

  typedef ELSampleType                                                                   EL_sample_type;

  typedef SBL::Models::T_Conformation_traits<ELSampleType>                                     Conformation_traits;
  typedef typename Conformation_traits::FT                                                     FT;
  
private:
  
  static std::string s_init_filename;
  
  EL_sample_type* m_last_generated_sample;
  
  SampleRandomGenerator m_generator;

  SearchEngine   m_search_engine;
    
  public:

  inline T_Sample_selector_for_TRRT(void)
    : m_last_generated_sample(NULL)
  {
  }

  inline ~T_Sample_selector_for_TRRT(void)
  {
    if(this->m_last_generated_sample != NULL)
      delete this->m_last_generated_sample;
  }
  
  template <class ExplorationAlgorithm>
  void update(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    this->m_search_engine.insert(explorer.get_sample(s));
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
	    explorer.insert(parameters, g);
	  }
      }

    if(this->m_last_generated_sample != NULL)
      delete this->m_last_generated_sample;

    this->m_last_generated_sample = new EL_sample_type(this->m_generator());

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
  
  template <class ExplorationParameters>
  inline bool is_existing(ExplorationParameters& parameters, ELSampleType* s)
  {
    if(this->m_search_engine.get_number_of_points() == 0)
      return false;

    ELSampleType* t = this->find_nearest_sample(s);
    if(t == s)
      return true;
    else
      {
	return parameters.are_identical(s, t);
      }
  }

private:
  
  template <class ExplorationAlgorithm, class ExplorationParameters>
  void load_init_point(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)const
  {
    std::ifstream in(Self::s_init_filename.c_str());
    // bool is_corrupted = false;
    std::size_t dim = 0;
    // while(!in.eof() && !is_corrupted)
    //   {
	EL_sample_type* s = new EL_sample_type();
	in >> *s;
	if(dim == 0)
	  {
	    dim = Conformation_traits::dimension(*s);
	  }
	if(dim == 0)
	  {
	    // is_corrupted = true;
	    delete s;
	  }
	else
	  {
	    explorer.insert(parameters, s);
	  }
      // }
    in.close();
  }
};

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine>
std::string T_Sample_selector_for_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine>::s_init_filename = "";


/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Sample_extender_for_TRRT

   \brief Model of extender engine for TRRT.

   \details It is a default model that simply returns the input moveset.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representationas a D-dimensional point).
   }
*/
template <class ELSampleType>
class T_Sample_extender_for_TRRT
{
public:
  
  typedef T_Sample_extender_for_TRRT<ELSampleType> Self;
    
public:
  
  void add_options(boost::program_options::options_description& options)const
  {
  }
  
  bool check_options(std::string& message)const
  {
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    return "";
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters, class Moveset>
  typename ExplorationAlgorithm::EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, Moveset& moveset)
  {
    return moveset(parameters.get_displace_delta(explorer), *explorer.get_sample(explorer.get_selection()));
  }
 
};//end class T_Sample_extender_for_TRRT

#endif
