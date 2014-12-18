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
//                
//                
#ifndef _SPACE_FILLING_MODEL_INTERPOLATED_APPROXIMATION_MODULE_HPP_
#define _SPACE_FILLING_MODEL_INTERPOLATED_APPROXIMATION_MODULE_HPP_

/**
   \file Space_filling_model_interpolated_approximation_module.hpp

   \brief Module building the interpolated approximation of an input set of particles from their inner and outer approximations.

   \author Frederic Cazals and Tom Dreyfus

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :
*/


#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_INTERPOLATED_COVER_HPP_
#include "Space_filling_model_coarse_graining_interpolated_cover.hpp"
#endif

//Output

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif


#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef  _SBL_IO_VMD_DRAWER_HPP_
#include <SBL/IO/VMD_drawer.hpp>
#endif

#ifndef  _SBL_IO_PYMOL_DRAWER_HPP_
#include <SBL/IO/PyMOL_drawer.hpp>
#endif

#ifndef  _SBL_IO_SPHERE_3_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Sphere_3_molecular_draw.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> 
    class T_Space_filling_model_interpolated_approximation_module;


    /**
       \addPackageComponent{Space_filling_model_coarse_graining, T_Space_filling_model_interpolated_approximation_module,
       Module building the interpolated approximation of an input set of particles from their inner and outer approximations,
       
       \details It uses the algorithm described in
       T_Space_filling_model_coarse_graining_interpolated_cover
       for building the interpolated approximation. 

       The input are the nested inner and outer approximations of an input set
       of particles\, together with the volume of the union of these
       input particles.
       
       The input inner and outer approximations can be set using the
       methods
       SBL::Modules::T_Space_filling_model_interpolated_approximation_module::get_inner_approximation
       and
       SBL::Modules::T_Space_filling_model_interpolated_approximation_module::get_outer_approximation
       that return respectively a reference to the container of the
       balls defining the input inner and the outer approximations.

       The input volume can be set using the method
       SBL::Modules::T_Space_filling_model_interpolated_approximation_module::get_volume
       that returns a reference to the input volume.

       The output interpolated approximation is accessible via the
       method
       SBL::Modules::T_Space_filling_model_interpolated_approximation_module::get_interpolated_approximation.

       \tparam ModuleTraits Traits class defining the type
       SBL::Modules::T_Space_filling_model_interpolated_approximation_module::Alpha_complex
       }
    */
    template <class ModuleTraits>
    class T_Space_filling_model_interpolated_approximation_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef SBL::Modules::T_Space_filling_model_interpolated_approximation_module<ModuleTraits>  Self;

      typedef SBL::Modules::Module_base                                                            Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \eql{\alpha}-complex type used for computing the volumes of the interpolated approximations built during the algorithm.
      typedef typename ModuleTraits::Alpha_complex                                                Alpha_complex;

      //! @}
      //! \name Other Types
      //! @{

    public:


      //! \copydoc T_Space_filling_model_coarse_graining_interpolated_cover
      typedef T_Space_filling_model_coarse_graining_interpolated_cover<Alpha_complex>            Interpolated_approximation_builder;

      //! \copydoc T_Space_filling_model_coarse_graining_interpolated_cover::Sphere_3
      typedef typename Interpolated_approximation_builder::Sphere_3                              Sphere_3;

    private:

      //! \copydoc T_Space_filling_model_coarse_graining_interpolated_cover::Point_3
      typedef typename Interpolated_approximation_builder::Point_3                               Point_3;

      //! Representation of a ball used for drawing a ball in VMD.
      typedef CGAL::Weighted_point<Point_3, double>                                              Weighted_point;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input inner approximation as a set of 3D spheres.
      std::vector<Sphere_3> m_inner_approximation;

      //! Input outer approximation as a set of 3D spheres.
      std::vector<Sphere_3> m_outer_approximation;

      //! Input volume to match of the union of all input particles.
      double                m_volume;

      //! Output interpolated approximation as a set of 3D spheres.
      std::vector<Sphere_3> m_interpolated_approximation;

      //! Parameter controlling the precision of the volume matching.
      double                m_epsilon_interpolation;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Space_filling_model_interpolated_approximation_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Space_filling_model_interpolated_approximation_module(const Self& other);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:
  
      //! Reference to the container of spheres of the input inner approximation.
      inline std::vector<Sphere_3>& get_inner_approximation(void);
  
      //! Reference to the container of spheres of the input outer approximation.
      inline std::vector<Sphere_3>& get_outer_approximation(void);
    
      //! Reference to the volume of the union of the input particles.
      inline double& get_volume(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:
  
      //! Const reference to the output interpolated approximation.
      inline const std::vector<Sphere_3>& get_interpolated_approximation(void)const;
  
      //! Reference to the output interpolated approximation.
      inline std::vector<Sphere_3>& get_interpolated_approximation(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(bool verbose, std::ostream& out);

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

      //! \copydoc SBL::Modules::Module_base::get_options(void)const
      inline const boost::program_options::options_description* get_options(void)const;

      //! \copydoc SBL::Modules::Module_base::get_options(void)
      inline boost::program_options::options_description*& get_options(void);

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);

      //! @}

    };//end struct T_Space_filling_model_interpolated_approximation_module

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template<class ModuleTraits>
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    T_Space_filling_model_interpolated_approximation_module(void)
      : Base("Interpolated Approximation"),
	m_volume(-1),
	m_epsilon_interpolation(0.00001)
    {
      Base::get_options()->add_options()
	("epsilon-interpolation",boost::program_options::value<double>(&this->m_epsilon_interpolation)->default_value(0.00001),"epsilon value for the interpolation");
    }

    template<class ModuleTraits>
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    T_Space_filling_model_interpolated_approximation_module(const Self& other)
      : Base(),
	m_volume(-1),
	m_epsilon_interpolation(other.m_epsilon_interpolation)
    {
    }

    //! \endcond

    template<class ModuleTraits>
    std::vector<typename T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::Sphere_3>&
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    get_inner_approximation(void)
    {
      return this->m_inner_approximation;
    }

    template<class ModuleTraits>
    std::vector<typename T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::Sphere_3>&
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    get_outer_approximation(void)
    {
      return this->m_outer_approximation;
    }

    template<class ModuleTraits>
    double&
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    get_volume(void)
    {
      return this->m_volume;
    }

    template<class ModuleTraits>
    const std::vector<typename T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::Sphere_3>&
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    get_interpolated_approximation(void)const
    {
      return this->m_interpolated_approximation;
    }

    template<class ModuleTraits>
    std::vector<typename T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::Sphere_3>&
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    get_interpolated_approximation(void)
    {
      return this->m_interpolated_approximation;
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {

      this->m_interpolated_approximation.clear();

      Interpolated_approximation_builder builder;
      builder(this->m_inner_approximation.begin(), this->m_inner_approximation.end(), 
	      this->m_outer_approximation.begin(), this->m_outer_approximation.end(),
	      this->m_volume,
	      this->m_epsilon_interpolation,
	      std::back_inserter(this->m_interpolated_approximation));
    }

    template<class ModuleTraits>
    bool
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    is_runnable(void)const
    {
      return !this->m_inner_approximation.empty() && !this->m_outer_approximation.empty() && this->m_volume > 0;
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
    }

    template<class ModuleTraits>
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>*
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template<class ModuleTraits>
    std::string
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Space_filling_model_interpolated_approximation_module";
    }

    template<class ModuleTraits>
    const boost::program_options::options_description*
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    get_options(void)const
    {
      return Base::get_options();
    }

    template<class ModuleTraits>
    boost::program_options::options_description*&
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    get_options(void)
    {
      return Base::get_options();
    }

    template<class ModuleTraits>
    bool
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template<class ModuleTraits>
    std::string
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix = Base::get_output_prefix();
      if(this->m_epsilon_interpolation != 0.00001)
	{
	  std::ostringstream oss;
	  oss << "_epsilon_interpolation_" << this->m_epsilon_interpolation << "_";
	  std::string str = oss.str();
	  std::size_t pos = str.find_first_of('.');
	  if(pos != std::string::npos)
	    str.replace(pos, 1, "_dot_");
	  prefix += str;
	}

      return prefix;
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_interpolated_approximation_module<ModuleTraits>::
    report(const std::string& prefix)
    { 
      boost::regex re("(.*)_(\\d+)_$");
      boost::cmatch matches;
      bool b = boost::regex_match(prefix.c_str(), matches, re);
      assert(b);
      std::string new_prefix(matches[1].first, matches[1].second);
      std::istringstream iss(std::string(matches[2].first, matches[2].second));
      unsigned index;
      iss >> index;
      std::string f_name1 = new_prefix + "__interpolated_approximation.txt";
      std::ofstream out1(f_name1.c_str(), index == 1 ? std::ios_base::out : std::ios_base::app);
      for(unsigned i = 0; i < this->m_interpolated_approximation.size(); i++)
	out1 << this->m_interpolated_approximation[i] << std::endl;
      out1.close();

      std::string f_name2 = new_prefix + "__approximations.vmd";
      std::ofstream out2(f_name2.c_str(), std::ios_base::app);

      SBL::IO::VMD_drawer drawer(out2);
      if(index == 1)
	drawer.make_new_molecule("Interpolated Approximation");
      else
	drawer.set_top_molecule("Interpolated Approximation");

      drawer.set_graphics_color("cyan");
      drawer.set_graphics_transparent(true);
      
      for(unsigned j = 0; j < this->m_interpolated_approximation.size(); j++)
      	drawer << this->m_interpolated_approximation[j];
      
      out2.close();
    }
    
  }//end namespace Modules
}//end namespace SBL


#endif
