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
// Author(s)     : Christine Roth
//                 Frédéric Cazals
//                 Tom Dreyfus
//                 
// Contact       : sbl-contact@inria.fr
//

#ifndef _SAMPLE_EXTENDER_FOR_MOLECULES_HPP_
#define _SAMPLE_EXTENDER_FOR_MOLECULES_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <boost/format.hpp>

#include <boost/serialization/nvp.hpp>

#include <SBL/Models/Sample_manipulators.hpp>

#include <BLN/MC_toolbox.hpp>

#include <boost/random.hpp>

#include <boost/generator_iterator.hpp>

#include <limits>


namespace SBL
{

  namespace Models
  {
    
    //List of classes
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    class T_Sample_extender_for_molecules;

    enum Sample_extender_mode
      {
	EXTENDER_ATOMIC,
        EXTENDER_INTERPOLATION,
	EXTENDER_GLOBAL
      };
  }
}

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::Models::Sample_extender_mode& extender_mode)
  {
    std::string s;
    in >> s;
    if(s.compare("atomic") == 0)
      extender_mode = SBL::Models::EXTENDER_ATOMIC;
    else if(s.compare("interpolation") == 0)
      extender_mode = SBL::Models::EXTENDER_INTERPOLATION;
    else if(s.compare("global") == 0)
      extender_mode = SBL::Models::EXTENDER_GLOBAL;
    else
      {
        assert(false);
      }
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::Models::Sample_extender_mode& extender_mode)
  {
    switch(extender_mode)
      {
      case SBL::Models::EXTENDER_ATOMIC : out << "atomic"; break;
      case SBL::Models::EXTENDER_INTERPOLATION : out << "interpolation"; break;
      case SBL::Models::EXTENDER_GLOBAL : out << "global"; break;
      default : assert(false);
      }
    return out;
  }
}


namespace SBL
{
  namespace Models
  {

    /**
       \sbl_add_package_main_class{Landscape_explorer, T_Sample_extender_for_molecules,
       Module generating a sample by extension to a given one
       Requirements are...

       }
    */
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    class T_Sample_extender_for_molecules
    {

      //Types

    public:

      typedef T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance> Self;
      
      typedef typename LandscapeExplorerDataStructure::EL_sample_type EL_sample_type;

      typedef typename LandscapeExplorerDataStructure::EL_sample_rep  EL_sample_rep;

      typedef typename LandscapeExplorerDataStructure::FT             FT;

      //Attributes

    private:

      std::vector<EL_sample_type*>            m_extended_samples;

      Distance                                m_distance;

      MC_toolbox                              m_mc_toolbox;

      //Parameters

      static Sample_extender_mode       s_extender_mode;

      static bool                       s_adaptative_stepsize;

    public:

      inline ~T_Sample_extender_for_molecules(void);

      inline EL_sample_type* operator()(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);

      inline void add_options(boost::program_options::options_description& options)const;

    private:

      inline EL_sample_type* get_moveset_atomic(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);

      inline EL_sample_type* get_moveset_interpolation(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);

      inline EL_sample_type* get_moveset_global(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);

      inline EL_sample_type* get_moveset(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);

      //! @}

    };//end class T_Sample_extender_for_molecules

    //Immplementation

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    Sample_extender_mode 
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::s_extender_mode = EXTENDER_ATOMIC;

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    bool
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::s_adaptative_stepsize = false;

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    ~T_Sample_extender_for_molecules(void)
    {
      while(this->m_extended_samples.empty())
	{
	  delete this->m_extended_samples.back();
	  this->m_extended_samples.pop_back();
	}
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    operator()(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      return this->get_moveset(landscape, parameters, s);
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    void
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    add_options(boost::program_options::options_description& options)const
    {
      options.add_options()
	("extender-mode", boost::program_options::value<Sample_extender_mode>(&Self::s_extender_mode)->default_value(EXTENDER_ATOMIC), "Extender mode:\n   -- atomic\n   -- interpolation\n   -- global")
	("adaptative-stepsize", boost::program_options::value<bool>(&Self::s_adaptative_stepsize)->default_value(false)->implicit_value(true), "Adapt the step size when fail to extend.");
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_moveset_atomic(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      FT p_arr[landscape.get_sample(s)->dimension()];

      for(unsigned i = 0; i < landscape.get_sample(s)->dimension(); i++)
	p_arr[i] = (*landscape.get_sample(s))[i];

      this->m_mc_toolbox.uniform_displace(parameters.get_displace_delta(landscape), p_arr, landscape.get_sample(s)->dimension()/3);

      //reconvert to match constructor of point_d                                                           
      std::vector<FT> coords;
      for(unsigned i = 0; i < landscape.get_sample(s)->dimension(); i++) 
	coords.push_back(p_arr[i]) ;

      this->m_extended_samples.push_back(new EL_sample_type(coords.size(), coords.begin() ,coords.end()));
      return this->m_extended_samples.back();
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_moveset_interpolation(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      //for the first iteration, there is no last generated sample,                                                                      
      //but it is not necessary since we can extend in any direction                                                                       
      //because we have only the initial point. We have to treat this                                                                      
      //special case.
      EL_sample_type* direction;
      if(this->m_extended_samples.empty())
	direction = this->get_moveset_global(landscape, parameters, s);
      else
	{
	  // direction = this->get_last_generated_sample_for_selection(????);
	}

      FT distance = this->m_distance(landscape.get_sample(s), direction);
      assert(distance > 0);
      typename CGAL::Cartesian_d<FT>::Vector_d v = (direction->get_point() - landscape.get_sample(s)->get_point())/ (distance / parameters.get_displace_delta(landscape));
      typename CGAL::Cartesian_d<FT>::Point_d  interpolated = landscape.get_sample(s)->get_point() + v;

      this->m_extended_samples.push_back(new EL_sample_type(interpolated.dimension(), interpolated.cartesian_begin(), interpolated.cartesian_end()));
      return this->m_extended_samples.back();
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_moveset_global(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      FT p_arr[landscape.get_sample(s)->dimension()];
      std::vector<FT> coords;

      //transform coords in appropriate format in order to perform uniform displace                                                     
      for(unsigned i = 0; i < landscape.get_sample(s)->dimension(); i++)
	p_arr[i] = (*landscape.get_sample(s))[i];

      this->m_mc_toolbox.uniform_displace_on_sphere(parameters.get_displace_delta(landscape), p_arr, landscape.get_sample(s)->dimension());
      //reconvert to match constructor of point_d                                                                                     
      for(unsigned i = 0; i < landscape.get_sample(s)->dimension(); i++)
	coords.push_back(p_arr[i]);

      this->m_extended_samples.push_back(new EL_sample_type(interpolated.dimension(), interpolated.cartesian_begin(), interpolated.cartesian_end()));
      return this->m_extended_samples.back();
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_moveset(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      switch(Self::s_extender_mode)
	{
	case EXTENDER_ATOMIC        : return this->get_moveset_atomic(landscape, parameters, s); break;
	case EXTENDER_INTERPOLATION : return this->get_moveset_interpolation(landscape, parameters, s); break;
	case EXTENDER_GLOBAL        : return this->get_moveset_global(landscape, parameters, s); break;
	default                     : assert(false);
	}
    }

  }//end namespace Models

}//end namespace SBL

#endif
