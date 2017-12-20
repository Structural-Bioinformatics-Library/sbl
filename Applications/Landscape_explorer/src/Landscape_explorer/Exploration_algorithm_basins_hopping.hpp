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

#ifndef _EXPLORATION_ALGORITHM_BASINS_HOPPING_HPP_
#define _EXPLORATION_ALGORITHM_BASINS_HOPPING_HPP_

/**
\file Exploration_algorithm_basins_hopping.hpp

   \brief Model of exploration algorithm for basins hopping.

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

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

//List of classes
template <class ELSampleType, class SampleSelector, class SampleExtender>
class T_Exploration_algorithm_basins_hopping;
template <class ELSampleType, class SampleRandomGenerator>
class T_Sample_selector_for_BH;
template <class ELSampleType, class Quencher>
class T_Sample_extender_for_BH;


/**
   \sbl_add_package_internal_class{Landscape_explorer,
   \class T_Exploration_algorithm_basins_hopping

   \brief  Model of exploration algorithm for basins hopping.

   \details It implements the basins hopping algorithm as an
   exploration algorithm. It maintains a database of conformations
   using a simple vector. When a conformation is about to be
   inserted\, the selector engine first checks if it already exists:
   if not\, it is inserted in the vector. Note that due to the
   extender engine of basins hopping\, all conformations that are
   inserted are minima.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representation as a D-dimensional point).

   \tparam SampleSelector Selector engine used with the base TRRT algorithm -- see T_Sample_selector_for_BH .

   \tparam SampleExtender Extender engine used with the base TRRT algorithm -- see T_Sample_extender_for_BH .
   }
*/
template <class ELSampleType, class SampleSelector, class SampleExtender>
class T_Exploration_algorithm_basins_hopping
{
public:

  typedef T_Exploration_algorithm_basins_hopping<ELSampleType, SampleSelector, SampleExtender> Self;

  typedef SampleSelector                                                                       Sample_selector;

  typedef SampleExtender                                                                       Sample_extender;

  typedef ELSampleType                                                                         EL_sample_type;

  typedef SBL::Models::T_Conformation_traits<ELSampleType>                                     Conformation_traits;
  typedef typename Conformation_traits::FT                                                     FT;

  typedef std::vector<EL_sample_type*>                                                         Samples_container;

  typedef unsigned                                                                             EL_sample_rep;

private:
  
  Samples_container m_samples;

  bool              m_has_selection;
  
  EL_sample_rep     m_selection;

  Sample_selector   m_sample_selector;

  Sample_extender   m_sample_extender;

  // std::ofstream   m_out_graph;
  
public:
  
  inline T_Exploration_algorithm_basins_hopping(void)
    : m_has_selection(false)// ,
      // m_out_graph("bh_graph.txt")
  {
  }

  inline Sample_selector& get_selector(void)
  {
    return this->m_sample_selector;
  }

  inline EL_sample_type* get_last_generated_sample(void)
  {
    return this->m_sample_selector.get_last_generated_sample();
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

  inline Sample_extender& get_extender(void)
  {
    return this->m_sample_extender;
  }       

  inline unsigned get_number_of_samples(void)const
  {
    return this->m_samples.size();
  }
  inline EL_sample_rep get_last_sample(void)const
  {
    return this->m_samples.size() - 1;
  }
  inline EL_sample_type* get_last_minimum(void)
  {
    return this->get_sample(this->get_last_sample());
  }                
  inline EL_sample_type* get_sample(EL_sample_rep s)
  {
    return this->m_samples[s];
  }
  inline unsigned get_number_of_connected_components(void)const
  {
    return 1;
  }

  template <class ExplorationParameters>
  inline bool insert(ExplorationParameters& parameters, EL_sample_type* s)
  {
    if(this->m_sample_selector.is_existing(parameters, s))
      return false;

    // if(!this->m_samples.empty())
    //   {
    // 	EL_sample_type* t = this->m_samples.back();
    // 	// this->m_out_graph << (*s)[0] << " " << (*s)[1] << " " << s->get_height() << " " << (*t)[0] << " " << (*t)[1] << " " << t->get_height() << std::endl;
    //   }
    this->m_samples.push_back(s);
    parameters.update_after_insertion(*this, this->get_last_sample());
    return true;
  }

  template <class OutputIterator>
  inline OutputIterator get_samples(OutputIterator out)const
  {
    return out;
  }

  template <class OutputIterator>
  inline OutputIterator get_minima(OutputIterator out)const
  {
    return std::copy(this->m_samples.begin(), this->m_samples.end(), out);
  }

};

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Sample_selector_for_BH

   \brief Model of selector engine for BH.

   \details It simply selects the last inserted conformation in the
   algorithm database. If no one\, it loads conformations from a file
   (if any)\, or generates a random conformation and inserts it in the
   algorithm database.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representation as a D-dimensional point).

   \tparam SampleRandomGenerator Functor building a new random conformation .
   }
*/
template <class ELSampleType, class SampleRandomGenerator>
class T_Sample_selector_for_BH
{
public:
  
  typedef T_Sample_selector_for_BH<ELSampleType, SampleRandomGenerator> Self;

  typedef ELSampleType EL_sample_type;

  typedef SBL::Models::T_Conformation_traits<ELSampleType>                                     Conformation_traits;
  typedef typename Conformation_traits::FT                                                     FT;
private:
  
  static std::string                              s_init_filename;
  
  SampleRandomGenerator                           m_generator;
  
public:
    
  template <class ExplorationAlgorithm>
  void update(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
  }
    
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("init-sample", boost::program_options::value<std::string>(&Self::s_init_filename), "File listing one initial sample.");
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

    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "dot");
    
    return prefix;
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
	    ELSampleType* g = new ELSampleType(this->m_generator());
	    explorer.insert(parameters, g);
	  }
      }

    explorer.set_selection(explorer.get_last_sample());
    return explorer.get_last_sample();
  }


    //requirement but no last generated: return NULL
    inline ELSampleType* get_last_generated_sample(void)
    {
      return NULL;
    }    
  
  template <class ExplorationParameters>
  inline bool is_existing(ExplorationParameters& parameters, ELSampleType* s)
  {    
    return false;
  }
    
  private:
    
  template <class ExplorationAlgorithm, class ExplorationParameters>
  void load_init_point(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)const
  {
    std::ifstream in(Self::s_init_filename.c_str());
    ELSampleType* s = new ELSampleType();
    in >> *s;
    in.close();
    explorer.insert(parameters, s);
  }
};

template <class ELSampleType, class SampleRandomGenerator>
std::string T_Sample_selector_for_BH<ELSampleType, SampleRandomGenerator>::s_init_filename = "";

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Sample_extender_for_BH

   \brief Model of extender engine for BH.

   \details It uses an adaptive strategy for extending a selected
   conformation w.r.t a given moveset:

   \li a selected sample is extended according to the input moveset\,

   \li the extended sample is quenched\,

   \li this procedure is repeated while the quench failed or the quenched conformation is similar to the selected sample.

   The displace delta used by the moveset is adapted such that the
   algorithm reaches an input target probability to create a correct
   quenched extension.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representation as a D-dimensional point).

   \tparam Quencher Minimizer functor finding the quenched conformations -- see \sbl_ref_package{Real_value_function_minimizer} .
   }
*/
template <class ELSampleType, class Quencher>
class T_Sample_extender_for_BH
{
public:
  
  typedef T_Sample_extender_for_BH<ELSampleType, Quencher> Self;

  typedef ELSampleType                                     EL_sample_type;

  typedef SBL::Models::T_Conformation_traits<ELSampleType>                                     Conformation_traits;
  typedef typename Conformation_traits::FT                                                     FT;
  
private:

  Quencher              m_quencher;

  unsigned              m_nb_attempts;

  unsigned              m_nb_fails_delta;

  static unsigned       s_adaptive_displace_delta;

  static FT             s_target_proba_displace_delta;
  
public:
  
  inline T_Sample_extender_for_BH(void)
    : m_nb_attempts(0),
      m_nb_fails_delta(0)
  {
  }
    
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("adaptive-displace-delta", boost::program_options::value<unsigned>(&Self::s_adaptive_displace_delta)->default_value(5), "Adapt the step size each N fails to extend (default is 5).")
      ("target-proba-displace-delta", boost::program_options::value<FT>(&Self::s_target_proba_displace_delta)->default_value(0.8, "0.8"), "Probability to change the step size each N fails to extend.");
  }
  
  bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_target_proba_displace_delta < 0 || Self::s_target_proba_displace_delta > 1)
      {
	oss << "Error: probability of changing step size should be in [0, 1] but is set to " << Self::s_target_proba_displace_delta << " !";
	message = oss.str();
	return false;
      }
    
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    
    if(Self::s_adaptive_displace_delta > 0)
      oss << "_displace_delta_" << Self::s_adaptive_displace_delta << "_";
    if(Self::s_target_proba_displace_delta != 0.8)
      oss << "_target_proba_displace_delta_" << Self::s_target_proba_displace_delta << "_";

    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "dot");
    
    return prefix;
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters, class Moveset>
  typename ExplorationAlgorithm::EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, Moveset& moveset)
  {    
    std::pair<bool, EL_sample_type*> q;
    q.first = false;
                           
    while(!q.first)
      {
	EL_sample_type* e = moveset(parameters.get_displace_delta(explorer), *explorer.get_sample(explorer.get_selection()));
	q = this->m_quencher(e);
	
	this->m_nb_attempts++;
	      
	if(!q.first)
	  continue;

	if(CGAL::abs(Conformation_traits::get_height(*explorer.get_sample(explorer.get_selection())) - Conformation_traits::get_height(*q.second)) < parameters.get_epsilon_height(explorer))
	  //if(parameters.are_identical(explorer.get_sample(explorer.get_selection()), q.second))
	  {
	    q.first = false;
	    delete q.second;
	    this->m_nb_fails_delta++;
	    parameters.set_displace_delta(explorer, this->get_new_displace_delta(explorer, parameters));
	  }
	
      }       

    return q.second;
  }

private:

  template <class ExplorationAlgorithm, class ExplorationParameters>
  inline FT get_new_displace_delta(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)
  {
    if(this->m_nb_attempts % Self::s_adaptive_displace_delta == 0)
      {
	FT proba = 1 - (double)this->m_nb_fails_delta / (double) this->m_nb_attempts;
	if(proba < Self::s_target_proba_displace_delta)
	  return parameters.get_displace_delta(explorer) / parameters.get_lambda_D(explorer);
	else
	  return parameters.get_displace_delta(explorer) * parameters.get_lambda_D(explorer);
      }
    return parameters.get_displace_delta(explorer);
  }
 
};//end class T_Sample_extender_for_BH

template <class ELSampleType, class Quencher>
unsigned
T_Sample_extender_for_BH<ELSampleType, Quencher>::s_adaptive_displace_delta = 30;
    
template <class ELSampleType, class Quencher>
typename T_Sample_extender_for_BH<ELSampleType, Quencher>::FT
T_Sample_extender_for_BH<ELSampleType, Quencher>::s_target_proba_displace_delta = 0.8;

#endif
