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

#ifndef _POINT_CLOUD_HAUSDORFF_DISTANCE_D_MODULE_HPP_
#define _POINT_CLOUD_HAUSDORFF_DISTANCE_D_MODULE_HPP_

/**
   \file Point_cloud_hausdorff_distance_d_module.hpp

   \brief Module computing the Hausdorff distance between conformations of two ensembles.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Point_cloud_hausdorff_distance_d_module;

    /**
       \sbl_add_package_internal_class{Conformational_ensemble_comparison, 

       \class T_Point_cloud_hausdorff_distance_d_module

       \brief  Module computing the Hausdorff distance between conformations of two ensembles.

       \details Module computing the Hausdorff distance between conformations of two ensembles.

       \tparam ModuleTraits Traits class defining the type Bipartite_graph representing the correspondence between two conformational ensembles.
       }

    */
    template<class ModuleTraits>
    class T_Point_cloud_hausdorff_distance_d_module: public SBL::Modules::Module_base
    {

    public:
      
      typedef T_Point_cloud_hausdorff_distance_d_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                               Base;

      typedef typename ModuleTraits::Bipartite_graph                  Bipartite_graph;

    private:

      typedef typename ModuleTraits::Distance::FT                     FT;

      //! \name Attributes
      //! @{

    private:

      Bipartite_graph*           m_bipartite;
  
      std::vector<FT>            m_distances_from_source;

      std::vector<FT>            m_distances_from_target;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      inline T_Point_cloud_hausdorff_distance_d_module(void);

      inline T_Point_cloud_hausdorff_distance_d_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline Bipartite_graph*& get_bipartite_graph(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void) const override;

      //! @}
      //! \name Internal Methods
      //! @{

    private:

    inline void compute_Hausdorff(unsigned verbose, std::ostream& log);

      //! @}

    };//end T_Point_cloud_hausdorff_distance_d_module

    //Implementation

    template<class ModuleTraits>
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    T_Point_cloud_hausdorff_distance_d_module(void)  
      : Base(),
	m_bipartite(NULL)
    {
    }

    template<class ModuleTraits>
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    T_Point_cloud_hausdorff_distance_d_module(const Self& other)  
      : Base(),
	m_bipartite(other.m_bipartite)
    {
    }
    
    template<class ModuleTraits>
    typename T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::Bipartite_graph*&
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    get_bipartite_graph(void)
    {
      return this->m_bipartite;
    }
    
    template<class ModuleTraits>
    void
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {    
      this->m_distances_from_source.clear();
      this->m_distances_from_target.clear();
      
      this->compute_Hausdorff(verbose, out);
    }
  
    template<class ModuleTraits>
    bool
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    is_runnable(void)const
    {    
      return this->m_bipartite != NULL;
    }
  
    template<class ModuleTraits>
    void
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      FT mean = 0;
      for(unsigned i = 0; i < this->m_distances_from_source.size(); i++)
	mean += this->m_distances_from_source[i];
      
      out << "Haudorff Distance statistics..." << std::endl;
      out << "-- One way :" << std::endl;
      out << "                    min / mean / max: " << this->m_distances_from_source.front()
	  << " " << mean / this->m_distances_from_source.size()
	  << " " << this->m_distances_from_source.back() << std::endl;
      out << "                    one sided Hausdorff distance: " << this->m_distances_from_source.back() << std::endl;

      mean = 0;
      for(unsigned i = 0; i < this->m_distances_from_target.size(); i++)
	mean += this->m_distances_from_source[i];
      
      out << "-- Opposite way :" << std::endl;
      out << "                    min / mean / max: " << this->m_distances_from_target.front()
	  << " " <<  mean / this->m_distances_from_target.size()       
	  << " " << this->m_distances_from_target.back() << std::endl;
      out << "                    one sided Hausdorff distance: " << this->m_distances_from_target.back() << std::endl;
      
      out << "-- Hausdorff distance: " << std::min(this->m_distances_from_source.back(),
						   this->m_distances_from_target.back()) << std::endl;  
    }
  
    template<class ModuleTraits>
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>*
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    clone(void)const
    {    
      return new Self(*this);
    }
  
    template<class ModuleTraits>
    std::string
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    get_name(void)const
    {    
      return "Conformational_ensemble_comparison";
    }
    
    template<class ModuleTraits>
    std::string
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return "";
    }    
  
    template<class ModuleTraits>
    void
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    compute_Hausdorff(unsigned verbose, std::ostream& log)
    {      
      for(typename boost::graph_traits<Bipartite_graph>::edge_iterator it = boost::edges(*this->m_bipartite).first; it != boost::edges(*this->m_bipartite).second; it++)
	if((*this->m_bipartite)[boost::source(*it, *this->m_bipartite)] == boost::source(*it, *this->m_bipartite))
	  this->m_distances_from_source.push_back(boost::get(boost::edge_weight, *this->m_bipartite, *it));
	else 
	  this->m_distances_from_target.push_back(boost::get(boost::edge_weight, *this->m_bipartite, *it));

      std::sort(this->m_distances_from_source.begin(), this->m_distances_from_source.end());
      std::sort(this->m_distances_from_target.begin(), this->m_distances_from_target.end());
    }

    
  }//end namespace Modules
  
}//end namespace SBL


#endif
