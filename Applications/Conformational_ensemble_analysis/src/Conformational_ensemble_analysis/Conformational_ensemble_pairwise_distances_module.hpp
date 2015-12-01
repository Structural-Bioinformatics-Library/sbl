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

#ifndef _CONFORMATIONAL_ENSEMBLE_PAIRWISE_DISTANCES_MODULE_HPP_
#define _CONFORMATIONAL_ENSEMBLE_PAIRWISE_DISTANCES_MODULE_HPP_

/**
   \file Conformational_ensemble_pairwise_distances_module.hpp

   \brief Module for computing all the pairwise distances of an input conformational ensemble

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/progress.hpp>
#endif

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Conformational_ensemble_pairwise_distances_module;


    /**
       \sbl_add_package_internal_class{Conformational_ensemble_analysis, 

       \class T_Conformational_ensemble_pairwise_distances_module

       \brief Module for computing all the pairwise distances of an input conformational ensemble.

       \details Module for computing all the pairwise distances of an input conformational ensemble.

       \tparam ModuleTraits Traits class defining the Conformation type.
       }

    */
    template<class ModuleTraits>
    class T_Conformational_ensemble_pairwise_distances_module : public SBL::Modules::Module_base
    {

    public:

      typedef T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>        Self;

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Distance                                          Distance;

      typedef typename Distance::Point                                                 Conformation;

      typedef typename Distance::FT                                                    FT;
      
      //Attributes

    private:
  
      //Input type: the conformational ensemble
      std::vector<Conformation>*  m_ensemble;
  
      //Output type: the pairwise distances
      std::vector<std::vector<FT> > m_distances;

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Conformational_ensemble_pairwise_distances_module(void);

      inline T_Conformational_ensemble_pairwise_distances_module(const Self& other);

      inline ~T_Conformational_ensemble_pairwise_distances_module(void);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline std::vector<Conformation>*& get_conformational_ensemble(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      inline const std::vector<std::vector<FT> >& get_pairwise_distances(void)const;

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{    
    
    public:

      inline void report(const std::string& prefix);

      //! @}

    };//end T_Conformational_ensemble_pairwise_distances_module

    //Implementation
    
    template<class ModuleTraits>
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    T_Conformational_ensemble_pairwise_distances_module(void)  
      : Base(), 
	m_ensemble(NULL)
    {
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    T_Conformational_ensemble_pairwise_distances_module(const Self& other)  
      : Base(), 
	m_ensemble(NULL)
    {
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    ~T_Conformational_ensemble_pairwise_distances_module(void)
    {
      if(this->m_ensemble != NULL)
	delete this->m_ensemble;
    }

    template<class ModuleTraits>
    std::vector<typename T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::Conformation>*&
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    get_conformational_ensemble(void)
    {
      return this->m_ensemble;
    }  

    template<class ModuleTraits>
    const std::vector<std::vector<typename T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::FT> >&
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    get_pairwise_distances(void)const
    {
      return this->m_distances;
    }  

    template<class ModuleTraits>
    void
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      assert(this->m_ensemble != NULL);
      boost::progress_display* show_progress = NULL;
      if(verbose)
	show_progress = new boost::progress_display(this->m_ensemble->size()*(this->m_ensemble->size()+1)/2, out);

      this->m_distances.clear();
      this->m_distances.resize(this->m_ensemble->size(), std::vector<FT>());
      for(unsigned i = 0; i < this->m_distances.size(); i++)
	this->m_distances[i].resize(this->m_ensemble->size(), 0);
		
      Distance distance;

      for(unsigned i = 0; i < this->m_ensemble->size(); i++)
	for(unsigned j = i+1; j < this->m_ensemble->size(); j++)
	  {
	    this->m_distances[i][j] = distance((*this->m_ensemble)[i], (*this->m_ensemble)[j]);
	    this->m_distances[j][i] = this->m_distances[i][j];
	    if(verbose)
	      ++(*show_progress);
	  }
      
      if(verbose)
	delete show_progress;
    }

    template<class ModuleTraits>
    bool
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_ensemble != NULL;
    }

    template<class ModuleTraits>
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>*
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    get_name(void)const
    {
      return "Conformational_ensemble_analysis";
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
    
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_pairwise_distances_module<ModuleTraits>::
    report(const  std::string& prefix)
    {
      std::ofstream out((prefix + "._pairwise_distances.txt").c_str());

      for(unsigned i = 0; i < this->m_distances.size(); i++)
	{
	  for(unsigned j = 0; j < this->m_distances.size(); j++)
	    out << this->m_distances[i][j] << " ";
	  out << std::endl;
	}

      out.close();
    }


  }//end namespace Modules
  
}//end namespace SBL



#endif
