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

#ifndef _RECORD_NEW_SAMPLE_MODULE_HPP_
#define _RECORD_NEW_SAMPLE_MODULE_HPP_

/**
   \file Record_new_sample_module.hpp

   \brief Module for checking if a sample is accepted during the explorer algorithm.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_CONFORMATION_TO_PDB_HPP_
#include "Conformation_to_PDB.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_FORMAT_HPP_
#define _BOOST_FORMAT_HPP_
#include <boost/format.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif

#ifdef IS_SAMPLE_MOLECULE

#ifndef _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{
  
  namespace Modules
  {

        
    //List of classes
    template <class ModuleTraits>
    class T_Record_new_sample_module;
    
    /**
       \sbl_add_package_internal_class{Landscape_explorer,

       \class T_Record_new_sample_module

       \brief Module for recording a new sample in the exploration engine.

       \details Module for recording a new sample in the exploration engine.

       \tparam ModuleTraits Traits class defining the types Exploration_parameters\, Exploration_algorithm\, EL_sample_type and FT.
       }
    */
    template <class ModuleTraits>
    class T_Record_new_sample_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Record_new_sample_module<ModuleTraits>                 Self;
      
      typedef SBL::Modules::Module_base                                Base;

      typedef typename ModuleTraits::Exploration_parameters            Exploration_parameters;
      
      typedef typename ModuleTraits::Exploration_algorithm             Exploration_algorithm;

      typedef typename ModuleTraits::FT                                FT;

      typedef typename ModuleTraits::EL_sample_type                    EL_sample_type;
      
      typedef SBL::Models::T_Conformation_traits<EL_sample_type>                                     Conformation_traits;

      typedef typename Exploration_algorithm::EL_sample_rep            EL_sample_rep;

#ifdef IS_SAMPLE_MOLECULE
      typedef typename SBL::GT::T_Point_cloud_rigid_registration_3<FT> Rigid_registration;
#endif

      //Attributes
      //! \name Attributes
      //! @{
    private:

      //Parameters

#ifdef IS_SAMPLE_MOLECULE
      static std::string           s_molecular_viewer_name;
#endif
      
      //Input

      Exploration_parameters*     m_parameters;
      
      Exploration_algorithm*      m_explorer;
      
      EL_sample_rep               m_selected_sample;
      
      EL_sample_type*             m_extended_sample;

      //Internal

      unsigned                    m_nb_reports;

      bool                        m_report_at_end;

      unsigned                    m_last_nb_samples;

      bool                        m_has_been_recorded;

    public:

      inline T_Record_new_sample_module(void);

      inline T_Record_new_sample_module(const Self& other);
      

      //! @}
      //! \name Accessors 
      //! @{

    public:

      inline void set_report_at_end(bool b);

      inline bool has_been_recorded(void)const;

      inline Exploration_parameters*& get_exploration_parameters(void);

      inline Exploration_algorithm*& get_exploration_algorithm(void);

      inline EL_sample_rep& get_selected_sample(void);

      inline EL_sample_type*& get_extended_sample(void);
      
      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose = 0, std::ostream& out = std::cout) override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

    //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

#ifdef IS_SAMPLE_MOLECULE
      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;
#endif
      
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;
      
      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;
      
      //! @}
      //! \name Internal
      //! @{                     

    private:

      template <class InputIterator>
      inline void report_samples(InputIterator begin, InputIterator end, std::ofstream& out_minima, std::ofstream& out_energies)const;

      //! @}

    };//end class T_Record_new_sample_module

    //Immplementation
    
#ifdef IS_SAMPLE_MOLECULE
    template <class ModuleTraits>
    std::string T_Record_new_sample_module<ModuleTraits>::s_molecular_viewer_name = "none";
#endif
    
    template <class ModuleTraits>
    T_Record_new_sample_module<ModuleTraits>::T_Record_new_sample_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_explorer(NULL),
	  m_selected_sample(),
	  m_extended_sample(NULL),
	  m_nb_reports(0),
	  m_report_at_end(false),
	  m_last_nb_samples(0),
	  m_has_been_recorded(false)
      {
      }

    template <class ModuleTraits>
    T_Record_new_sample_module<ModuleTraits>::T_Record_new_sample_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_explorer(other.m_explorer),
	m_selected_sample(other.m_selected_sample),
	m_extended_sample(other.m_extended_sample),
	m_nb_reports(0),
	m_last_nb_samples(0),
	m_has_been_recorded(false)
    {
    }

    template <class ModuleTraits>
    void
    T_Record_new_sample_module<ModuleTraits>::
    set_report_at_end(bool b)
    {
      this->m_report_at_end = b;
    }      

    template <class ModuleTraits>
    typename T_Record_new_sample_module<ModuleTraits>::Exploration_parameters*&
    T_Record_new_sample_module<ModuleTraits>::
    get_exploration_parameters(void)
    {
      return this->m_parameters;
    }
    
    template <class ModuleTraits>
    typename T_Record_new_sample_module<ModuleTraits>::Exploration_algorithm*&
    T_Record_new_sample_module<ModuleTraits>::
    get_exploration_algorithm(void)
    {
      return this->m_explorer;
    }

    template <class ModuleTraits>
    bool
    T_Record_new_sample_module<ModuleTraits>::
    has_been_recorded(void)const
    {
      return this->m_has_been_recorded;
    }

    template <class ModuleTraits>
    typename T_Record_new_sample_module<ModuleTraits>::EL_sample_type*&
    T_Record_new_sample_module<ModuleTraits>::
    get_extended_sample(void)
    {
      return this->m_extended_sample;
    }

    template <class ModuleTraits>
    typename T_Record_new_sample_module<ModuleTraits>::EL_sample_rep&
    T_Record_new_sample_module<ModuleTraits>::
    get_selected_sample(void)
    {
      return this->m_selected_sample;
    }

    template <class ModuleTraits>
    void
    T_Record_new_sample_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_has_been_recorded = this->m_explorer->insert(*this->m_parameters, this->m_extended_sample);
   
    }

    template <class ModuleTraits>
    void
    T_Record_new_sample_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
    }

    template <class ModuleTraits>
    std::string
    T_Record_new_sample_module<ModuleTraits>::
    get_name(void)const
    {
      return "Landscape_explorer";
    }

#ifdef IS_SAMPLE_MOLECULE
    template <class ModuleTraits>
    boost::program_options::options_description
    T_Record_new_sample_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Record Sample");

      options.add_options()
	("sampling-viewer", 
	 boost::program_options::value<std::string>(&Self::s_molecular_viewer_name)->default_value("none"), "Viewer for the boundary (vmd or none)");

      return options;
    }

    template <class ModuleTraits>
    bool
    T_Record_new_sample_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      if(Self::s_molecular_viewer_name.compare("none") != 0 && Self::s_molecular_viewer_name.compare("vmd") != 0 && Self::s_molecular_viewer_name.compare("pymol") != 0)
	{
	  message = "Error: molecular viewer should be none, vmd or pymol !";
	  return false;
	}
      return Base::check_options(message);
    }
#endif

    template <class ModuleTraits>
    void
    T_Record_new_sample_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      if(this->m_report_at_end)
	{
	  std::list<EL_sample_type*> minima;
	  this->m_explorer->get_minima(std::back_inserter(minima));
	  if(!minima.empty())
	    {                                        
	      std::ofstream out_minima((prefix + "_minima.txt").c_str());
	      std::ofstream out_energies((prefix + "_minima_energies.txt").c_str());
	      this->report_samples(minima.begin(), minima.end(), out_minima, out_energies);
	      out_minima.close();
	    }

	  std::list<EL_sample_type*> samples;
	  this->m_explorer->get_samples(std::back_inserter(samples));
	  if(!samples.empty())                                  
	    {
	      std::ofstream out_samples((prefix + "_samples.txt").c_str());
	      std::ofstream out_energies((prefix + "_samples_energies.txt").c_str());
	      this->report_samples(samples.begin(), samples.end(), out_samples, out_energies);
	      out_samples.close();
  }
#ifdef IS_SAMPLE_MOLECULE
    if(Self::s_molecular_viewer_name.compare("vmd") == 0)
      {
    std::ofstream out_vmd((prefix + "_minima.vmd").c_str());
    {
    SBL::IO::VMD_viewer viewer(out_vmd);
    viewer.make_add_molecule((prefix + "_minima.pdb").c_str());
    viewer.set_representation("vdw");
    viewer << "mol modcolor 0 top \"Name\"\n";
  }
    out_vmd.close();
    std::ofstream out_pdb((prefix + "_minima.pdb").c_str());
    SBL::T_Conformation_to_PDB<EL_sample_type> to_pdb;
    EL_sample_type* r = this->m_explorer->get_sample(0);
    std::vector<typename CGAL::Cartesian<FT>::Point_3> C2;
    for(unsigned i = 0; i < Conformation_traits::dimension(*r)/3; i++)
      C2.push_back(typename CGAL::Cartesian<FT>::Point_3(Conformation_traits::at(*r, 3*i), Conformation_traits::at(*r,3*i+1), Conformation_traits::at(*r,3*i+2)));
    Rigid_registration rigid_registration;
    for(typename std::list<EL_sample_type*>::const_iterator it = minima.begin(); it != minima.end(); it++)
      {
	EL_sample_type* s = *it;
	std::vector<typename CGAL::Cartesian<FT>::Point_3> C1;
	for(std::size_t i = 0; i < Conformation_traits::dimension(*s)/3; i++)
	  C1.push_back(typename CGAL::Cartesian<FT>::Point_3(Conformation_traits::at(*s,3*i), Conformation_traits::at(*s,3*i+1), Conformation_traits::at(*s,3*i+2)));
	std::vector<typename CGAL::Cartesian<FT>::Point_3> aligned;
	rigid_registration(C2, C1, std::back_inserter(aligned));
	std::vector<FT> coords;
	for(std::size_t i = 0; i < aligned.size(); i++)
	  {
	    coords.push_back(aligned[i].x());
	    coords.push_back(aligned[i].y());
	    coords.push_back(aligned[i].z());
	  }
	EL_sample_type a;
	Conformation_traits::build(coords.size(), coords.begin(), coords.end(), a);
	to_pdb(a, out_pdb);
      }
    out_pdb.close();
  }
#endif
	}
      else
	{
          if(this->m_explorer->get_number_of_samples() == 2 && this->m_has_been_recorded)
            {
              std::ofstream out_minima((prefix + "_minima.txt").c_str());
              std::ofstream out_menergies((prefix + "_minima_energies.txt").c_str());
              if(this->m_explorer->get_last_minimum() != NULL)
		{
		  out_minima << *this->m_explorer->get_last_minimum() << std::endl;
		  out_menergies << Conformation_traits::get_height(*this->m_explorer->get_last_minimum()) << std::endl;
		}
              out_minima.close();
	      out_menergies.close();
              std::ofstream out_samples((prefix + "_samples.txt").c_str());
              std::ofstream out_senergies((prefix + "_samples_energies.txt").c_str());
	      out_samples << *this->m_explorer->get_sample(this->m_explorer->get_last_sample()) << std::endl;
	      out_senergies << Conformation_traits::get_height(*this->m_explorer->get_sample(this->m_explorer->get_last_sample())) << std::endl;
              out_samples.close();  
              out_senergies.close();              
            }
          else if(this->m_explorer->get_number_of_samples() > 2 && this->m_has_been_recorded)
            {
              std::ofstream out_minima((prefix + "_minima.txt").c_str(), std::ios_base::app);
              std::ofstream out_menergies((prefix + "_minima_energies.txt").c_str(), std::ios_base::app);
              if(this->m_explorer->get_last_minimum() != NULL)
		{
		  out_minima << *this->m_explorer->get_last_minimum() << std::endl;
		  out_menergies << Conformation_traits::get_height(*this->m_explorer->get_last_minimum()) << std::endl;
		}
              out_minima.close();
	      out_menergies.close();
              std::ofstream out_samples((prefix + "_samples.txt").c_str(), std::ios_base::app);
	      std::ofstream out_senergies((prefix + "_samples_energies.txt").c_str(), std::ios_base::app);	      
              out_samples << *this->m_explorer->get_sample(this->m_explorer->get_last_sample()) << std::endl;     
              out_senergies << Conformation_traits::get_height(*this->m_explorer->get_sample(this->m_explorer->get_last_sample())) << std::endl;
              out_samples.close();
	      out_senergies.close();
            }

#ifdef IS_SAMPLE_MOLECULE
              if(Self::s_molecular_viewer_name.compare("vmd") == 0 && this->m_has_been_recorded)
                {
    EL_sample_type* r = this->m_explorer->get_sample(0);
    EL_sample_type a;
    SBL::T_Conformation_to_PDB<EL_sample_type> to_pdb;
    if(this->m_nb_reports == 0)
      {
	std::ofstream out_pdb_1((prefix + "_minimum1.pdb").c_str());  
	to_pdb(*r, out_pdb_1);
	out_pdb_1.close();
	Conformation_traits::build(Conformation_traits::dimension(*r), Conformation_traits::begin(*r), Conformation_traits::end(*r), a);
      }
    
    EL_sample_type* s = this->m_explorer->get_sample(this->m_explorer->get_last_sample());
    std::vector<typename CGAL::Cartesian<FT>::Point_3> C1;
    for(unsigned i = 0; i < Conformation_traits::dimension(*s)/3; i++)
      C1.push_back(typename CGAL::Cartesian<FT>::Point_3(Conformation_traits::at(*s,3*i), Conformation_traits::at(*s,3*i+1), Conformation_traits::at(*s,3*i+2)));
    std::vector<typename CGAL::Cartesian<FT>::Point_3> C2;
    for(unsigned i = 0; i < Conformation_traits::dimension(*r)/3; i++)
      C2.push_back(typename CGAL::Cartesian<FT>::Point_3(Conformation_traits::at(*r,3*i), Conformation_traits::at(*r,3*i+1), Conformation_traits::at(*r,3*i+2)));
    Rigid_registration rigid_registration;
    std::vector<typename CGAL::Cartesian<FT>::Point_3> aligned;
    rigid_registration(C2, C1, std::back_inserter(aligned));
    std::vector<FT> coords;
    for(std::size_t i = 0; i < aligned.size(); i++)
      {
	coords.push_back(aligned[i].x());
	coords.push_back(aligned[i].y());
	coords.push_back(aligned[i].z());
      }
	
    std::ostringstream oss_pdb;
    oss_pdb << prefix << "_minimum" << this->m_explorer->get_number_of_samples() << ".pdb";
    std::ofstream out_pdb(oss_pdb.str().c_str());  
    to_pdb(a, out_pdb);
    out_pdb.close();

    std::ofstream out_vmd((prefix + "_minima.vmd").c_str());
    {
      SBL::IO::VMD_viewer viewer(out_vmd);
      viewer.make_add_molecules_with_index((prefix + "_minimum").c_str(), ".pdb", this->m_explorer->get_number_of_samples());
      // if(this->m_nb_reports == 0)
	{
	  viewer.set_representation("vdw");
	  viewer << "mol modcolor 0 top \"Name\"\n";
	}
    }
    out_vmd.close();
		}

	      
    this->m_nb_reports++;          
#endif
  
  }
    
  }
	  

    template <class ModuleTraits>
    bool
    T_Record_new_sample_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits>
    template <class InputIterator>        
    void
    T_Record_new_sample_module<ModuleTraits>::    
    report_samples(InputIterator begin, InputIterator end, std::ofstream& out_minima, std::ofstream& out_energies)const
    {
      for(InputIterator it = begin; it != end; it++)
	{
	  out_minima << **it << std::endl;
	  out_energies << Conformation_traits::get_height(**it) << std::endl;
	}
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
