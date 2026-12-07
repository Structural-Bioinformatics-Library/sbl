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

#ifndef _CONFORMATIONAL_ENSEMBLE_SYMMETRIC_DIFFERENCE_MODULE_HPP_
#define _CONFORMATIONAL_ENSEMBLE_SYMMETRIC_DIFFERENCE_MODULE_HPP_

/**
   \file Conformational_ensemble_symmetric_difference_module.hpp

   \brief Module for comparing two conformation ensembles w.r.t an input distance between conformations.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/


#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/timer/progress_display.hpp>
#endif

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Conformational_ensemble_symmetric_difference_module;

    /**
       \sbl_add_package_internal_class{Conformational_ensemble_comparison, 

       \class T_Conformational_ensemble_symmetric_difference_module

       \brief  Module for comparing two conformation ensembles w.r.t an input distance between conformations.

       \details  Module for comparing two conformation ensembles w.r.t an input distance between conformations.

       \tparam ModuleTraits Traits class defining the type Bipartite_graph representing the correspondence between two conformational ensembles.
       }

    */
    template<class ModuleTraits>
    class T_Conformational_ensemble_symmetric_difference_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>        Self;

      typedef SBL::Modules::Module_base                                                  Base;

      typedef typename ModuleTraits::Bipartite_graph                                     Bipartite_graph;
        
      //! \name Attributes
      //! @{

    private:

      Bipartite_graph*                          m_bipartite;

      //! Output matches
      std::set<std::pair<unsigned, unsigned> >  m_matches;
      
      //! Parameter controlling the error on the matching of two conformations.
      static double                             s_epsilon;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Conformational_ensemble_symmetric_difference_module(void);

      inline T_Conformational_ensemble_symmetric_difference_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline Bipartite_graph*& get_bipartite_graph(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:
      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void) const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{    
    
    public:

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Serialization
      //! @{    
    
    public:

      //! @}
      //! \name Internal Methods
      //! @{    
    
    private:

      template <class OutputIterator>
      inline OutputIterator collect_common_conformations(OutputIterator out, unsigned verbose, std::ostream& log);

      //! @}

    };//end T_Conformational_ensemble_symmetric_difference_module

    //Implementation

    template<class ModuleTraits>
    double T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::s_epsilon = 0.00001;
  
    template<class ModuleTraits>
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    T_Conformational_ensemble_symmetric_difference_module(void)  
      : Base(),
	m_bipartite(NULL)
    {
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    T_Conformational_ensemble_symmetric_difference_module(const Self& other)  
      : Base(),
	m_bipartite(other.m_bipartite)
    {
    }
  
    template<class ModuleTraits>
    typename T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::Bipartite_graph*&
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_bipartite_graph(void)
    {
      return this->m_bipartite;
    }
  
    template<class ModuleTraits>
    boost::program_options::options_description
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Symmetric Difference");
      options.add_options()
	("identity-threshold", boost::program_options::value<double>(&Self::s_epsilon)->default_value(0.00001, "0.00001"), "Threshold below which two conformations are considered identical for the considered distance (e.g. least-RMSD).");
      return options;
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      assert(this->m_bipartite != NULL);
      this->m_matches.clear();

      this->collect_common_conformations(std::inserter(this->m_matches, this->m_matches.begin()), verbose, out);
    }
  
    template<class ModuleTraits>
    bool
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      std::set<unsigned> first_indices;
      std::set<unsigned> second_indices;
      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	{
	  first_indices.insert(it->first);
	  second_indices.insert(it->second);
	}

      out << "-- " << std::min(first_indices.size(), second_indices.size()) << " common conformations."<< std::endl;
      out << "-- " << first_indices.size() << " conformations in first found in second ensemble."<< std::endl;
      out << "-- " << second_indices.size() << " conformations in second found in first ensemble."<< std::endl;      
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>*
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }
  
    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_name(void)const
    {
      return "Conformational_ensemble_comparison";
    }

    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }    
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "_common_conformations.txt").c_str());

      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	out << (*it).first << " " << (*it).second << std::endl;
      out.close();
      
    }

    template<class ModuleTraits>
    template <class OutputIterator>
    OutputIterator 
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    collect_common_conformations(OutputIterator out, unsigned verbose, std::ostream& log)
    {            
      for(typename boost::graph_traits<Bipartite_graph>::edge_iterator it = boost::edges(*this->m_bipartite).first; it != boost::edges(*this->m_bipartite).second; it++)
	if(boost::get(boost::edge_weight, *this->m_bipartite, *it) < Self::s_epsilon)
	  {
	    if((*this->m_bipartite)[boost::source(*it, *this->m_bipartite)] == boost::source(*it, *this->m_bipartite))
	      *out = std::make_pair((*this->m_bipartite)[boost::source(*it, *this->m_bipartite)], (*this->m_bipartite)[boost::target(*it, *this->m_bipartite)]);
	    else
	      *out = std::make_pair((*this->m_bipartite)[boost::target(*it, *this->m_bipartite)], (*this->m_bipartite)[boost::source(*it, *this->m_bipartite)]);
	  }
	
      return out;

    }
        
  }//end namespace Modules
  
}//end namespace SBL



#endif
