// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SBL_MODULES_UNION_OF_BALLS_MESH_3_MODULE_HPP_
#define _SBL_MODULES_UNION_OF_BALLS_MESH_3_MODULE_HPP_

/**
   \file Union_of_balls_surface_volume_3_module.hpp

   \brief Module computing the surface area and the volume of the union of an input set of 3D balls.


   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :
 */

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef  _SBL_GT_UNION_OF_BALLS_EPISLON_MESH_3_HPP_
#include <SBL/GT/Union_of_balls_epsilon_mesh_3.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#include <SBL/IO/ChimeraX_viewer.hpp>
#endif

#ifndef _SBL_IO_POINT_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Point_3_molecular_view.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> 
    class T_Union_of_balls_mesh_3_module;

    /**
       \sbl_add_module{Union_of_balls_mesh_3,T_Union_of_balls_mesh_3_module,
       Module computing a sampling of an input boundary of the union of 3D balls.,
       Module computing a sampling of an input boundary of the union of 3D balls
       \details

       It computes the sampling such that the nearest neighbor of each point of the sampling is under a user defined epsilon distance. 

       The input is the boundary of the union of 3D balls and can be set using
       the method
       SBL::Modules::T_Union_of_balls_mesh_3_module::get_boundary\,
       that returns a reference to a pointer over the input boundary.

       The output is a vector of 3D points.

       \tparam ModuleTraits Traits class defining the type
       SBL::Modules::T_Union_of_balls_mesh_3_module::Union_of_balls_boundary_3       

       }
    */
    template <class ModuleTraits> 
    class T_Union_of_balls_mesh_3_module : public SBL::Modules::Module_base
    {
      
      //Types

    public:

      typedef T_Union_of_balls_mesh_3_module<ModuleTraits>            Self;

      typedef SBL::Modules::Module_base                                                        Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
      typedef typename ModuleTraits::
      Union_of_balls_boundary_3                                                               Union_of_balls_boundary_3;

      //! \copydoc SBL::GT::T_Union_of_balls_epsilon_mesh_3 
      typedef SBL::GT::T_Union_of_balls_epsilon_mesh_3<Union_of_balls_boundary_3>             Sampler;

      //! \copydoc SBL::GT::T_Union_of_balls_epsilon_mesh_3::FT 
      typedef typename Sampler::FT                                                            FT;

      //! \copydoc SBL::GT::T_Union_of_balls_epsilon_mesh_3::Point_3  
      typedef typename Sampler::Point_3                                                       Point_3;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input boundary of  the union of the input 3D balls.
      Union_of_balls_boundary_3*                   m_boundary;
      
      std::vector<Point_3>                         m_sampling;

      //Parameters
      //! Epsilon value for the samplign density
      static FT                                    s_epsilon;
      
      //! viewer type 
      static std::string                           s_sampling_viewer_name;

      //Internal
      //! Sampler
      Sampler                                      m_sampler;
    
      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
  
      //! Constructs the module with default parameters, and no input / output.
      inline T_Union_of_balls_mesh_3_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Union_of_balls_mesh_3_module(const Self& other);

      //!  Destructs the output volume and surface areas computation.
      inline ~T_Union_of_balls_mesh_3_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer over the input boundary.
      inline Union_of_balls_boundary_3*& get_boundary(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output surface area and volume computation.
      inline const std::vector<Point_3>& get_sampling(void)const;

      //! Reference to the output surface area and volume computation.
      inline std::vector<Point_3>& get_sampling(void);


      //! @}
      //! \name Parameters
      //! @{
    
    public:

      //! Sets the epsilon value of the sampling.
      static inline void set_epsilon(const FT& epsilon);

      //! Sets the sampling viewer mode for reporting the sampling.
      static inline void set_sampling_viewer(const std::string& viewer_name);
	
      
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

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;


    };//end class T_Union_of_balls_mesh_3_module
  
    //Implementation

    template <class ModuleTraits>
    std::string T_Union_of_balls_mesh_3_module<ModuleTraits>::s_sampling_viewer_name = "none";

    template <class ModuleTraits>
    typename T_Union_of_balls_mesh_3_module<ModuleTraits>::FT
    T_Union_of_balls_mesh_3_module<ModuleTraits>::s_epsilon = 1;

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    T_Union_of_balls_mesh_3_module(void)
      : Base(),
	m_boundary(NULL)
    {
    }
    
    template <class ModuleTraits>
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    T_Union_of_balls_mesh_3_module(const Self& other)
      : Base(),
	m_boundary(NULL)
    {
    }
  
    template <class ModuleTraits>
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    ~T_Union_of_balls_mesh_3_module(void)
    {
    }

    //! \endcond

    template <class ModuleTraits>
    typename T_Union_of_balls_mesh_3_module<ModuleTraits>::Union_of_balls_boundary_3*&
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    get_boundary(void)
    {
      return this->m_boundary;
    }

    template <class ModuleTraits>
    const std::vector<typename T_Union_of_balls_mesh_3_module<ModuleTraits>::Point_3>&
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    get_sampling(void)const
    {
      return this->m_sampling;
    }

    template <class ModuleTraits>
    void
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    set_epsilon(const FT& epsilon)
    {
      Self::s_epsilon = epsilon;
    }

    template <class ModuleTraits>
    void
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
      set_sampling_viewer(const std::string& viewer_name)
    {
      Self::s_sampling_viewer_name = viewer_name;
    }
    
    template <class ModuleTraits>
    std::vector<typename T_Union_of_balls_mesh_3_module<ModuleTraits>::Point_3>&
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    get_sampling(void)
    {
      return this->m_sampling;
    }

    template <class ModuleTraits>
    void
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_sampling.clear();
      this->m_sampler(*this->m_boundary, Self::s_epsilon, std::back_inserter(this->m_sampling));	
    }

    template <class ModuleTraits>
    bool
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits>
    void
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
    }

    template <class ModuleTraits>
    std::string
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    get_name(void)const
    {
      return "Union_of_balls_mesh_3";
    }

    template <class ModuleTraits>
    boost::program_options::options_description 
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Sampling");
      options.add_options()
	("sampling-epsilon",
	 boost::program_options::value<FT>(&Self::s_epsilon)->default_value(1), "Maximal distance between two nearest points of the sampling")
	("sampling-viewer",
	 boost::program_options::value<std::string>(&Self::s_sampling_viewer_name)->default_value("none"), "Viewer for the sampling (vmd, pymol, chimerax or none)");
	 return options;
    }

    template <class ModuleTraits>
    bool
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      if(Self::s_sampling_viewer_name.compare("none") != 0 && Self::s_sampling_viewer_name.compare("vmd") != 0 && Self::s_sampling_viewer_name.compare("pymol") != 0 && Self::s_sampling_viewer_name.compare("chimerax") != 0)
	{
	  message = "Error: molecular viewer should be none, vmd, pymol or chimerax !";
	  return false;
	}
      if(Self::s_epsilon <= 0)
	{
	  message = "Error: epsilon sampling value should be strictely positive!";
	  return false;
	}
      return Base::check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      if(Base::has_options())
	{
	  std::ostringstream oss;
	  oss << Self::s_epsilon;
	  std::string epsilon = oss.str();
	  std::size_t i = epsilon.find_first_of('.');
	  if(i != std::string::npos)
	    epsilon = epsilon.replace(i, 1, "dot");
	  return "_sample_eps_"  + epsilon + "_";
	}
      return prefix;
    }

    template <class ModuleTraits>
    void
    T_Union_of_balls_mesh_3_module<ModuleTraits>::
    report(const std::string& prefix)
    {  
      std::string f_name = prefix + "_sampling.txt";
      std::ofstream out(f_name.c_str());
      for(unsigned i = 0; i < this->m_sampling.size(); i++)
	out << this->m_sampling[i] << std::endl;
      out.close();


      
      if(Self::s_sampling_viewer_name.compare("vmd") == 0)
	{
	  std::ofstream out((prefix + "_sampling.vmd").c_str());
	  SBL::IO::VMD_viewer viewer(out);
	  for(unsigned i = 0; i < this->m_sampling.size(); i++)
	    viewer << this->m_sampling[i];
	  viewer.finalize_molecule();
	}
      else if(Self::s_sampling_viewer_name.compare("pymol") == 0)
	{
	  std::ofstream out((prefix + "_sampling.py").c_str());
	  SBL::IO::PyMOL_viewer viewer(out);
	  for(unsigned i = 0; i < this->m_sampling.size(); i++)
	    viewer << this->m_sampling[i];
	  viewer.finalize_molecule();
	}
      else if(Self::s_sampling_viewer_name.compare("chimerax") == 0)
	{
	  std::ofstream out((prefix + "_sampling_chimerax.py").c_str());
	  SBL::IO::ChimeraX_viewer viewer(out);
	  for(unsigned i = 0; i < this->m_sampling.size(); i++)
	    viewer << this->m_sampling[i];
	  viewer.finalize_molecule();
	}
      
    }

  }//end namespace Modules

}//end namespace SBL

#endif
