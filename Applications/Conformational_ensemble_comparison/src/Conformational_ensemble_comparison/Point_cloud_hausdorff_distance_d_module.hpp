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

       \tparam ModuleTraits Trais class defining the type Conformation representing a sample point\, and the type Distance that is a functor computing the distance between two conformations.
       }

    */
    template<class ModuleTraits>
    class T_Point_cloud_hausdorff_distance_d_module: public SBL::Modules::Module_base
    {

    public:
      
      typedef T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>                  Self;

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Conformation                                      Conformation;

      typedef typename ModuleTraits::Distance                                          Distance;

    private:

      typedef typename Distance::FT                                                    FT;

      //! \name Attributes
      //! @{

    private:

      std::vector<Conformation>* m_source;

      std::vector<Conformation>* m_target;
  
      static bool                s_one_sided;
  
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

      inline std::vector<Conformation>*& get_source(void);

      inline std::vector<Conformation>*& get_target(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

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

      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Internal Methods
      //! @{

    private:

    template<class InputIterator1, class InputIterator2>
    inline void compute_Hausdorff(InputIterator1 begin_1, InputIterator1 end_1,
				  InputIterator2 begin_2, InputIterator2 end_2,
				  bool is_first_side);

      //! @}

    };//end T_Point_cloud_hausdorff_distance_d_module

    //Implementation

    template<class ModuleTraits>
    bool T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::s_one_sided = false;

    template<class ModuleTraits>
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    T_Point_cloud_hausdorff_distance_d_module(void)  
      : Base(),
	m_source(NULL),
	m_target(NULL)
    {
    }

    template<class ModuleTraits>
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    T_Point_cloud_hausdorff_distance_d_module(const Self& other)  
      : Base(),
	m_source(NULL),
	m_target(NULL)
    {
    }

    template<class ModuleTraits>
    boost::program_options::options_description
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Hausdorff Distance for Point Clouds");

      options.add_options()
	("one-sided-hausdorff", boost::program_options::value<bool>(&Self::s_one_sided), "Compute only the one sided Hausdorff Distance");

      return options;
    }
    
    template<class ModuleTraits>
    std::vector<typename T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::Conformation>*&
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    get_source(void)
    {
      return this->m_source;
    }   
    
    template<class ModuleTraits>
    std::vector<typename T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::Conformation>*&
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    get_target(void)
    {
      return this->m_target;
    }    
  
    template<class ModuleTraits>
    void
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {    
      this->m_distances_from_source.clear();
      if(Self::s_one_sided)
	this->m_distances_from_target.clear();
      
      this->compute_Hausdorff(this->m_source->begin(), this->m_source->end(), this->m_target->begin(), this->m_target->end(), true);
      
      if(!Self::s_one_sided)
	this->compute_Hausdorff(this->m_target->begin(), this->m_target->end(), this->m_source->begin(), this->m_source->end(), false);
    }
  
    template<class ModuleTraits>
    bool
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    is_runnable(void)const
    {    
      return this->m_source != NULL && this->m_target != NULL;
    }
  
    template<class ModuleTraits>
    void
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Haudorff Distance statistics..." << std::endl;

      out << "-- One way :" << std::endl;
      out << "             min / median / max: " << this->m_distances_from_source.front()
	  << " " << this->m_distances_from_source[this->m_distances_from_source.size()/2]
	  << " " << this->m_distances_from_source.back() << std::endl;
      out << "             one sided Hausdorff distance: " << this->m_distances_from_source.back() << std::endl;

      if(!Self::s_one_sided)
	{
	  out << "-- Opposite way :" << std::endl;
	  out << "                  min / median / max: " << this->m_distances_from_target.front()
	      << " " << this->m_distances_from_target[this->m_distances_from_target.size()/2]
	      << " " << this->m_distances_from_target.back() << std::endl;
	  out << "                  one sided Hausdorff distance: " << this->m_distances_from_target.back() << std::endl;
	  out << "-- Hausdorff distance: " << std::min(this->m_distances_from_source.back(),
						       this->m_distances_from_target.back()) << std::endl;  
	}
	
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
      return "SBL::Modules::T_Point_cloud_hausdorff_distance_d_module";
    }
    
    template<class ModuleTraits>
    std::string
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      if(Self::s_one_sided)
	return "_one_sided_hausdorff_";
      else
	return "";
    }    
  
    template<class ModuleTraits>
    template<class InputIterator1, class InputIterator2>
    void
    T_Point_cloud_hausdorff_distance_d_module<ModuleTraits>::
    compute_Hausdorff(InputIterator1 begin_1, InputIterator1 end_1,
		      InputIterator2 begin_2, InputIterator2 end_2,
		      bool is_first_side)
    {
      for(InputIterator1 it1 = begin_1; it1 != end_1; it1++)
	{
	  FT min = 0;
	  for(InputIterator2 it2 = begin_2; it2 != end_2; it2++)
	    {
	      FT dist = Distance()(*it1, *it2);
	      if(it2 == begin_2 || min > dist)
		min = dist;
	    }
	  if(is_first_side)
	    this->m_distances_from_source.push_back(min);
	  else
	    this->m_distances_from_target.push_back(min);
	}
      
      if(is_first_side)
	std::sort(this->m_distances_from_source.begin(),
		  this->m_distances_from_source.end());
      else
	std::sort(this->m_distances_from_target.begin(),
		  this->m_distances_from_target.end());
    }

    
  }//end namespace Modules
  
}//end namespace SBL


#endif
