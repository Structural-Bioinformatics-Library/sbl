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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Sébastien Loriot
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#define _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_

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

#ifndef  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#define  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#include <CGAL/Exact_spherical_kernel_3.h>
#endif

#ifndef  _CGAL_SPHERICAL_KERNEL_3_H_
#define  _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
#endif

#ifndef  _SBL_GT_UNION_OF_BALLS_SURFACE_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_surface_volume_3.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_UNION_OF_BALLS_SURFACE_VOLUME_3_OSERIALIZATION_HPP_
#include <SBL/IO/Union_of_balls_surface_volume_3_oserialization.hpp>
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

#include <boost/archive/xml_oarchive.hpp>

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, class OutputArchive> 
    class T_Union_of_balls_surface_volume_3_module;

    /**
       \sbl_add_module{Union_of_balls_surface_volume_3,T_Union_of_balls_surface_volume_3_module,
       Module computing the surface area and the volume of the union of an input set of 3D balls.,
       Module computing the surface area and the volume of the union of an input set of 3D balls
       \details

       It computes the volumes and surface areas from the boundary
       data structure
       SBL::GT::T_Union_of_balls_boundary_3_data_structure\, itself
       constructed from the \sbl_eql{\alpha}-complex of an input set of 3D
       balls..

       Remind that the restriction \sbl_eql{R} of a ball to its Voronoi
       region is the intersection of this ball to its Voronoi region.
 
       Two computations are required for determining the volume of a
       restriction \sbl_eql{R}:

       \li computing the volume of a pyramid whose base is a spherical
       cap\, and whose apex is the center of the ball of \sbl_eql{R}\,
       
       \li computing the volume of a pyramid whose base is the
       restriction of a Voronoi face bounding \sbl_eql{R}\, and whose apex is the
       center of the ball of \sbl_eql{R}.

       Adding up the volumes of all pyramids partitioning \sbl_eql{R}
       yields the volume of \sbl_eql{R}. Note that the computation of the
       volume of pyramids whose base is a spherical cap requires
       computing the surface area of this cap. In particular\, the sum
       of all surface areas from a restriction defines the surface area
       of this restriction.
       
       The package \sbl_ref_package{Union_of_balls_surface_volume_3}
       provides the class
       SBL::GT::T_Union_of_balls_surface_volume_3<\sbl_tparam{AlphaComplex3}\,
       \sbl_tparam{SphericalKernel3}\, \sbl_tparam{UnionOfBallsBoundary3}>
       computing the volume of all the restrictions of an input set of
       balls. The first parameter is a model of the
       \sbl_eql{\alpha}-complex of the input balls. Note that the number
       type used for representing the input data is derived from
       \sbl_tparam{AlphaComplex3}. The second parameter is a kernel used
       to define objects and constructions related the computation
       over a sphere. It defines also the number type used for
       representing the intersection points between the spheres. The
       last template parameter is a representation of the boundary of
       the union of balls.

       The input can be either:

       \li the boundary of the union of 3D balls and can be set using
       the method
       SBL::Modules::T_Union_of_balls_surface_volume_3_module::get_boundary\,
       that returns a reference to a pointer over the input boundary.

       \li the \sbl_eql{\alpha}-complex of 3D balls and can be set using
       the method
       SBL::Modules::T_Union_of_balls_surface_volume_3_module::get_alpha_complex\,
       that returns a reference to a pointer over the input \sbl_eql{\alpha}-complex.

       The output is a structure having two public attributes:

       \li exact : it is a pointer over a "as most as possible" exact
       calculation of the surfaces' areas and volumes.
       
       \li inexact: it is a pointer over a more approximated\, but
       faster calculation of the surfaces' areas and volumes.

       Only one of these two computations is done when running the
       module\, the other attribute being set to the NULL pointer. This
       structure is accessible with the method SBL::Modules::T_Union_of_balls_surface_volume_3_module::get_surface_volume

       \tparam ModuleTraits Traits class defining the type
       SBL::Modules::T_Union_of_balls_surface_volume_3_module::Alpha_complex.
       
       \tparam OutputArchive <a href="http://www.boost.org/doc/libs/1_39_0/libs/serialization/doc/archives.html">Archive</a> concept from the <a href="http://www.boost.org">Boost</a> library\, allowing to switch between a full serialization of the output data with for example the class <a href="http://www.boost.org/doc/libs/1_39_0/boost/archive/xml_oarchive.hpp"> boost::archive::xml_oarchive</a>\, or a multiple archives serialization with the class SBL::IO::T_Multiple_archives_serialization_xml_oarchive. 

       }
    */
    template <class ModuleTraits, class OutputArchive = boost::archive::xml_oarchive> 
    class T_Union_of_balls_surface_volume_3_module : public SBL::Modules::Module_base
    {
      
      //Types

    public:

      typedef T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>            Self;

      typedef SBL::Modules::Module_base                                                        Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure::Weighted_alpha_complex_3
      typedef typename ModuleTraits::
      Alpha_complex                                                             Alpha_complex;

      //! @}
      //! \name Other Types
      //! @{

    public:

      //! Geometric kernel for computations over a 3D sphere with exact constructions and predicates.
      typedef CGAL::Exact_spherical_kernel_3                                    Spherical_kernel_3_exact;

      //! 3D geometric kernel with interval arithmetics.
      typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                 Geometric_kernel_interval;

      //! Kernel for algebraic computations over a 3D sphere with interval arithmetics.
      typedef CGAL::Algebraic_kernel_for_spheres_2_3
      <typename Geometric_kernel_interval::FT>                                  Algebraic_kernel_interval;

      //! Geometric kernel for computations over a 3D sphere with interval arithmetics.
      typedef CGAL::Spherical_kernel_3<Geometric_kernel_interval, 
				       Algebraic_kernel_interval>               Spherical_kernel_3_interval;

      //! \brief Computation of volume and surface area of the union of 3D balls as most exact as possible.
      //! \copydetails SBL::GT::T_Union_of_balls_surface_volume_3
      typedef SBL::GT::T_Union_of_balls_surface_volume_3
      <Alpha_complex, Spherical_kernel_3_exact>                                 Union_of_balls_surface_volume_3_SK_exact;

      //! \brief Computation of volume and surface area of the union of 3D balls using interval arithmetics.
      //! \copydetails SBL::GT::T_Union_of_balls_surface_volume_3
      typedef SBL::GT::T_Union_of_balls_surface_volume_3
      <Alpha_complex, Spherical_kernel_3_interval>                              Union_of_balls_surface_volume_3_SK_interval;

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
      typedef typename Union_of_balls_surface_volume_3_SK_exact::
      Union_of_balls_boundary_3                                                 Union_of_balls_boundary_3;

      class Union_of_balls_surface_volume_3;

    private:

      //! \brief Serialization of output of restrictions' volume and surface computation with exact calculations.
      //! \copydetails SBL::IO::T_Union_of_balls_surface_volume_3_restriction_oserialization
      typedef SBL::IO::T_Union_of_balls_surface_volume_3_restriction_oserialization
      <Union_of_balls_surface_volume_3_SK_exact>                                Volume_restriction_oserialization_exact;

      //! \brief Serialization of output of restrictions' volume and surface computation with interval arithmetics.
      //! \copydetails SBL::IO::T_Union_of_balls_surface_volume_3_restriction_oserialization
      typedef SBL::IO::T_Union_of_balls_surface_volume_3_restriction_oserialization
      <Union_of_balls_surface_volume_3_SK_interval>                             Volume_restriction_oserialization_interval;

      //! \brief Serialization of output of restrictions' area with exact calculations.
      //! \copydetails SBL::IO::T_Union_of_balls_surface_volume_3_restriction_area_oserialization
      typedef SBL::IO::T_Union_of_balls_surface_volume_3_restriction_area_oserialization
      <Union_of_balls_surface_volume_3_SK_exact>                                Area_restriction_oserialization_exact;

      //! \brief Serialization of output of restrictions' area with interval arithmetics.
      //! \copydetails SBL::IO::T_Union_of_balls_surface_volume_3_restriction_area_oserialization
      typedef SBL::IO::T_Union_of_balls_surface_volume_3_restriction_area_oserialization
      <Union_of_balls_surface_volume_3_SK_interval>                             Area_restriction_oserialization_interval;

      //! \brief Serialization of output of cavities' volume and surface computation with exact calculations.
      //! \copydetails SBL::IO::T_Union_of_balls_surface_volume_3_cavity_oserialization
      typedef SBL::IO::T_Union_of_balls_surface_volume_3_cavity_oserialization
      <Union_of_balls_surface_volume_3_SK_exact>                                Volume_cavity_oserialization_exact;

      //! \brief Serialization of output of cavities' volume and surface computation with interval arithmetics.
      //! \copydetails SBL::IO::T_Union_of_balls_surface_volume_3_cavity_oserialization
      typedef SBL::IO::T_Union_of_balls_surface_volume_3_cavity_oserialization
      <Union_of_balls_surface_volume_3_SK_interval>                             Volume_cavity_oserialization_interval;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input \sbl_eql{\alpha}-complex representing the union of the input 3D balls.
      Alpha_complex*                               m_alpha_complex;

      //! Input boundary of  the union of the input 3D balls.
      Union_of_balls_boundary_3*                   m_boundary;

      //! Output computation of surface areas and volumes.
      Union_of_balls_surface_volume_3              m_surface_volume;

      //! Parameter checking that the computation is performed in the most exact way. 
      static bool                                  s_is_exact;

      //! Parameter checking that the output volumes and surface areas are returned as intervals.
      static bool                                  s_is_interval;

      //! Parameter for reporting the areas of restrictions in output file.
      static bool                                  s_is_restrictions_area;

      //! Parameter for the number of digits to show for output volumes and surface areas.
      static unsigned                              s_precision;

      static std::string                           s_volume_viewer_name;
    
      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
  
      //! Constructs the module with default parameters, and no input / output.
      inline T_Union_of_balls_surface_volume_3_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Union_of_balls_surface_volume_3_module(const Self& other);

      //!  Destructs the output volume and surface areas computation.
      inline ~T_Union_of_balls_surface_volume_3_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer over the input \sbl_eql{\alpha}-complex.
      inline Alpha_complex*& get_alpha_complex(void);

      //! Reference to a pointer over the input boundary.
      inline Union_of_balls_boundary_3*& get_boundary(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output surface area and volume computation.
      inline const Union_of_balls_surface_volume_3& get_surface_volume(void) const;

      //! Reference to the output surface area and volume computation.
      inline Union_of_balls_surface_volume_3& get_surface_volume(void);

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

      //! @}
      //! \name Internal Methods
      //! @{
    
    private:

      template <class RestrictionSerialization, class RestrictionAreaSerialization, class CavitySerialization, class Volume>
      inline void report(Volume& volume, OutputArchive& ar);

      template <class Volume>
      inline void report_viewer(Volume& volume, const std::string& prefix);

      //! \brief Run the module by building the shelling forest of the input boundary and patch.
      template <class VolumeInput>
      inline void run(VolumeInput& input);

      //! @}

    };//end class T_Union_of_balls_surface_volume_3_module
  
    //Implementation

    template <class ModuleTraits, class ExactNT>
    std::string T_Union_of_balls_surface_volume_3_module<ModuleTraits, ExactNT>::s_volume_viewer_name = "none";

    //! \brief Contains pointers over two functors for computing the volumes and surfaces areas with different level of exactness.
    //! \details Only one of the pointers is used depending of the
    //! input mode of calculation:
    //!
    //! \li exact: the points on the boundary of the union of the
    //! input 3D balls are represented with exact nunmber types.
    //!
    //! \li inexact: these points are represented with interval
    //! arithmetics.
    //!
    //! While the first mode is more precise, the second one is a lot
    //! faster.
    template <class ModuleTraits, class OutputArchive>
    class T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
      Union_of_balls_surface_volume_3
    {

    public:
      
      Union_of_balls_surface_volume_3_SK_interval* inexact;

      Union_of_balls_surface_volume_3_SK_exact*    exact;

      inline Union_of_balls_surface_volume_3(void)
	: inexact(NULL),
	  exact(NULL)
      {
      }

      inline ~Union_of_balls_surface_volume_3(void)
      {
	if(inexact != NULL)
	  delete inexact;
	inexact = NULL;
	if(exact != NULL)
	  delete exact;
	exact = NULL;
      }

    };//end class Union_of_balls_surface_volume_3,

    template <class ModuleTraits, class OutputArchive>
    bool T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::s_is_exact = false;

    template <class ModuleTraits, class OutputArchive>
    bool T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::s_is_interval = false;

    template <class ModuleTraits, class OutputArchive>
    bool T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::s_is_restrictions_area = false;

    template <class ModuleTraits, class OutputArchive>
    unsigned T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::s_precision = 5;

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class OutputArchive>
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    T_Union_of_balls_surface_volume_3_module(void)
      : Base(),
	m_alpha_complex(NULL),
	m_boundary(NULL)
    {
    }
    
    template <class ModuleTraits, class OutputArchive>
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    T_Union_of_balls_surface_volume_3_module(const Self& other)
      : Base(),
	m_alpha_complex(NULL),
	m_boundary(NULL)
    {
    }
  
    template <class ModuleTraits, class OutputArchive>
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    ~T_Union_of_balls_surface_volume_3_module(void)
    {
    }

    //! \endcond

    template <class ModuleTraits, class OutputArchive>
    typename T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::Alpha_complex*&
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    get_alpha_complex(void)
    {
      return this->m_alpha_complex;
    }

    template <class ModuleTraits, class OutputArchive>
    typename T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::Union_of_balls_boundary_3*&
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    get_boundary(void)
    {
      return this->m_boundary;
    }

    template <class ModuleTraits, class OutputArchive>
    const typename T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::Union_of_balls_surface_volume_3&
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    get_surface_volume(void)const
    {
      return this->m_surface_volume;
    }

    template <class ModuleTraits, class OutputArchive>
    typename T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::Union_of_balls_surface_volume_3&
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    get_surface_volume(void)
    {
      return this->m_surface_volume;
    }

    template <class ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    run(unsigned verbose, std::ostream& out)
    {
      if(this->get_boundary() != NULL)
	this->run(*this->get_boundary());
      else
	this->run(*this->get_alpha_complex());
	
    }

    template <class ModuleTraits, class OutputArchive>
    bool
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    statistics(std::ostream& out)
    {
      if(this->m_surface_volume.exact == NULL && this->m_surface_volume.inexact == NULL)
	return;

      int i = out.precision();
      out << std::setprecision(Self::s_precision);
      if(Self::s_is_interval)
	{
	  if(Self::s_is_exact)
	    {
	      typename Union_of_balls_surface_volume_3_SK_exact::FT_output cavities_area = 0;
	      for(unsigned j = 0; j < this->m_surface_volume.exact->get_number_of_cavities(); j++)
		cavities_area += this->m_surface_volume.exact->get_area_of_cavity(j);
	      out << "Surface area: " << std::endl;
	      out << " -- Exterior: " << this->m_surface_volume.exact->area() - cavities_area << std::endl;
	      out << " -- Cavities: " << cavities_area << std::endl;
	      out << " -- Total   : " << this->m_surface_volume.exact->area() << std::endl;
	      // typename Union_of_balls_surface_volume_3_SK_exact::FT_output cavities_volume = 0;
	      // for(unsigned j = 0; j < this->m_surface_volume.exact->get_number_of_cavities(); j++)
	      // 	cavities_volume += this->m_surface_volume.exact->get_volume_of_cavity(j);
	      out << "Volume      : " << std::endl;
	      out << " -- Inside  : " << this->m_surface_volume.exact->volume() << std::endl;
	      // out << " -- Cavities: " << cavities_volume << std::endl;
	      // out << " -- Total   : " << cavities_volume + this->m_surface_volume.exact->volume() << std::endl;
	    }
	  else
	    {
	      typename Union_of_balls_surface_volume_3_SK_interval::FT_output cavities_area = 0;
	      for(unsigned j = 0; j < this->m_surface_volume.inexact->get_number_of_cavities(); j++)
		cavities_area += this->m_surface_volume.inexact->get_area_of_cavity(j);
	      out << "Surface area: " << std::endl;
	      out << " -- Exterior: " << this->m_surface_volume.inexact->area() - cavities_area << std::endl;
	      out << " -- Cavities: " << cavities_area << std::endl;
	      out << " -- Total   : " << this->m_surface_volume.inexact->area() << std::endl;
	      // typename Union_of_balls_surface_volume_3_SK_interval::FT_output cavities_volume = 0;
	      // for(unsigned j = 0; j < this->m_surface_volume.inexact->get_number_of_cavities(); j++)
	      // 	cavities_volume += this->m_surface_volume.inexact->get_volume_of_cavity(j);
	      out << "Volume      : " << std::endl;
	      out << " -- Inside  : " << this->m_surface_volume.inexact->volume() << std::endl;
	      // out << " -- Cavities: " << cavities_volume << std::endl;
	      // out << " -- Total   : " << cavities_volume + this->m_surface_volume.inexact->volume() << std::endl;
	    }
	}
      else
	{
	  if(Self::s_is_exact)
	    {
	      typename Union_of_balls_surface_volume_3_SK_exact::FT_output cavities_area = 0;
	      for(unsigned j = 0; j < this->m_surface_volume.exact->get_number_of_cavities(); j++)
		cavities_area += this->m_surface_volume.exact->get_area_of_cavity(j);
	      out << "Surface area: " << std::endl;
	      out << " -- Exterior: " << CGAL::to_double(this->m_surface_volume.exact->area() - cavities_area) << std::endl;
	      out << " -- Cavities: " << CGAL::to_double(cavities_area) << std::endl;
	      out << " -- Total   : " << CGAL::to_double(this->m_surface_volume.exact->area()) << std::endl;
	      // typename Union_of_balls_surface_volume_3_SK_exact::FT_output cavities_volume = 0;
	      // for(unsigned j = 0; j < this->m_surface_volume.exact->get_number_of_cavities(); j++)
	      // 	cavities_volume += this->m_surface_volume.exact->get_volume_of_cavity(j);
	      out << "Volume      : " << std::endl;
	      out << " -- Inside  : " << CGAL::to_double(this->m_surface_volume.exact->volume()) << std::endl;
	      // out << " -- Cavities: " << CGAL::to_double(cavities_volume) << std::endl;
	      // out << " -- Total   : " << CGAL::to_double(cavities_volume + this->m_surface_volume.exact->volume()) << std::endl;
	    }
	  else
	    {
	      typename Union_of_balls_surface_volume_3_SK_interval::FT_output cavities_area = 0;
	      for(unsigned j = 0; j < this->m_surface_volume.inexact->get_number_of_cavities(); j++)
		cavities_area += this->m_surface_volume.inexact->get_area_of_cavity(j);
	      out << "Surface area: " << std::endl;
	      out << " -- Exterior: " << CGAL::to_double(this->m_surface_volume.inexact->area() - cavities_area) << std::endl;
	      out << " -- Cavities: " << CGAL::to_double(cavities_area) << std::endl;
	      out << " -- Total   : " << CGAL::to_double(this->m_surface_volume.inexact->area()) << std::endl;
	      // typename Union_of_balls_surface_volume_3_SK_interval::FT_output cavities_volume = 0;
	      // for(unsigned j = 0; j < this->m_surface_volume.inexact->get_number_of_cavities(); j++)
	      // 	cavities_volume += this->m_surface_volume.inexact->get_volume_of_cavity(j);
	      out << "Volume      : " << std::endl;
	      out << " -- Inside  : " << CGAL::to_double(this->m_surface_volume.inexact->volume()) << std::endl;
	      // out << " -- Cavities: " << CGAL::to_double(cavities_volume) << std::endl;
	      // out << " -- Total   : " << CGAL::to_double(cavities_volume + this->m_surface_volume.inexact->volume()) << std::endl;
	    }
	}
      out << std::setprecision(i);
    }

    template <class ModuleTraits, class OutputArchive>
    std::string
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    get_name(void)const
    {
      return "Union_of_balls_surface_volume_3";
    }

    template <class ModuleTraits, class OutputArchive>
    boost::program_options::options_description 
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    add_options(void)
    {
      boost::program_options::options_description options("Surface Area and Volume");
      //In debug mode, the use of the exact spherical kernel is mandatory for checking all the assertions.
#ifndef NDEBUG
      Self::s_is_exact = true;  
      options.add_options()
	("interval",
	 boost::program_options::bool_switch(&Self::s_is_interval)->default_value(false)->implicit_value(true), 
	 "Areas and Volumes are reported as intervals")
	("precision",
	 boost::program_options::value<unsigned>(&Self::s_precision)->default_value(5), 
	 "Number of decimals for the output areas and volumes")
	("restrictions-area",
	 boost::program_options::bool_switch(&Self::s_is_restrictions_area)->default_value(false)->implicit_value(true), 
	 "If reported, results include also the area of the restrictions")
	("volume-viewer",
	 boost::program_options::value<std::string>(&Self::s_volume_viewer_name)->default_value("none"), "Viewer for the volume (vmd, pymol, chimerax or none)");
#else    
      options.add_options()
	("exact",
	 boost::program_options::bool_switch(&Self::s_is_exact)->default_value(false)->implicit_value(true), 
	 "Areas and Volumes are computed with an exact representation of the objects over a 3D sphere")
	("interval",
	 boost::program_options::bool_switch(&Self::s_is_interval)->default_value(false)->implicit_value(true), 
	 "Areas and Volumes are reported as intervals")
	("precision",
	 boost::program_options::value<unsigned>(&Self::s_precision)->default_value(5), 
	 "Number of decimals for the output areas and volumes")
	("restrictions-area",
	 boost::program_options::bool_switch(&Self::s_is_restrictions_area)->default_value(false)->implicit_value(true), 
	 "If reported, results include also the area of the restrictions")
	("volume-viewer",
	 boost::program_options::value<std::string>(&Self::s_volume_viewer_name)->default_value("none"), "Viewer for the volume (vmd, pymol, chimerax or none)");
#endif
      return options;
    }

    template <class ModuleTraits, class OutputArchive>
    bool
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    check_options(std::string& message) const
    {
      if(Self::s_volume_viewer_name.compare("none") != 0 && Self::s_volume_viewer_name.compare("vmd") != 0 && Self::s_volume_viewer_name.compare("pymol") != 0 && Self::s_volume_viewer_name.compare("chimerax") != 0)
	{
	  message = "Error: molecular viewer should be none, vmd, pymol or chimerax !";
	  return false;
	}
      return Base::check_options(message);
    }

    template <class ModuleTraits, class OutputArchive>
    std::string
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    get_output_prefix(void) const
    {
      std::string prefix = "";
      if(Base::has_options())
	{
	  if(Self::s_is_exact)
	    prefix += "_is_exact_";
	  if(Self::s_is_interval)
	    prefix += "_is_interval_";
	  if(Self::s_precision != 5)
	    {
	      std::ostringstream precision;
	      precision << Self::s_precision;
	      prefix += "_precision_" + precision.str() + "_";
	    }
	}
      return prefix;
    }

    template <class ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    report(const std::string& prefix)
    {  
      std::string f_name = prefix + "_surface_volumes.xml";
      std::ofstream out_xml(f_name.c_str());
      out_xml << std::fixed;
      OutputArchive* xml = new OutputArchive(out_xml);
      if(Self::s_is_exact)
	{
	  this->template report<Volume_restriction_oserialization_exact, 
				Area_restriction_oserialization_exact, 
				Volume_cavity_oserialization_exact>(*this->m_surface_volume.exact, *xml);
	  this->report_viewer(*this->m_surface_volume.exact, prefix);
	}
      else
	{
	  this->template report<Volume_restriction_oserialization_interval, 
				Area_restriction_oserialization_interval, 
				Volume_cavity_oserialization_interval>(*this->m_surface_volume.inexact, *xml);
	  this->report_viewer(*this->m_surface_volume.inexact, prefix);
	}
      
      delete xml;
      out_xml.close();
    }

    template <class ModuleTraits, class OutputArchive>
    template <class VolumeInput>
    void
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    run(VolumeInput& input)
    {
      if(this->m_surface_volume.exact != NULL)
	delete this->m_surface_volume.exact;
      if(this->m_surface_volume.inexact != NULL)
	delete this->m_surface_volume.inexact;
      if(Self::s_is_exact)
	  this->m_surface_volume.exact = new Union_of_balls_surface_volume_3_SK_exact(input);
      else
	  this->m_surface_volume.inexact = new Union_of_balls_surface_volume_3_SK_interval(input);
    }

    template <class ModuleTraits, class OutputArchive>
    template <class RestrictionSerialization, class RestrictionAreaSerialization, class CavitySerialization, class Volume>
    void
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    report(Volume& volume, OutputArchive& ar)
    {  

      unsigned nb = 0;
      unsigned ne = 0;
      for(unsigned i = 0; i < volume.get_number_of_finite_vertices(); i++)
	if(volume.is_buried(i))
	  nb++;
	else
	  ne++;

      unsigned n = nb + ne;
      ar <<  boost::serialization::make_nvp("total_particles", n);
      ar <<  boost::serialization::make_nvp("buried_particles", nb);
      ar <<  boost::serialization::make_nvp("exposed_particles", ne);
  
      if(Self::s_is_interval)
	{
	  double inf = volume.volume().inf();
	  double sup = volume.volume().sup();
	  ar <<  boost::serialization::make_nvp("total_volume_inf", inf);
	  ar <<  boost::serialization::make_nvp("total_volume_sup", sup);
	  inf = volume.area().inf();
	  sup = volume.area().sup();
	  ar <<  boost::serialization::make_nvp("total_area_inf", inf);
	  ar <<  boost::serialization::make_nvp("total_area_sup", sup);
	}
      else
	{
	  double d = CGAL::to_double(volume.volume());
	  ar <<  boost::serialization::make_nvp("total_volume", d);
	  d = CGAL::to_double(volume.area());
	  ar <<  boost::serialization::make_nvp("total_area", d);
	}

      std::list<RestrictionSerialization> restrictions;
      for(typename Alpha_complex::Finite_vertices_iterator 
	    it = volume.get_alpha_complex().finite_vertices_begin(); 
	  it != volume.get_alpha_complex().finite_vertices_end(); it++)
	restrictions.push_back(RestrictionSerialization(&volume, it, Self::s_is_interval, Self::s_precision));
      
      ar << boost::serialization::make_nvp("restrictions", restrictions);
      
      if(Self::s_is_restrictions_area)
	{
	  std::list<RestrictionAreaSerialization> restriction_areas;
	  for(typename Alpha_complex::Finite_edges_iterator 
		it = volume.get_alpha_complex().finite_edges_begin(); 
	      it != volume.get_alpha_complex().finite_edges_end(); it++)
	    if(volume.get_alpha_complex().classify(*it) != Alpha_complex::EXTERIOR)
	      restriction_areas.push_back(RestrictionAreaSerialization(&volume, *it, Self::s_is_interval, Self::s_precision));
	  ar << boost::serialization::make_nvp("restriction_areas", restriction_areas);
	}

      // std::list<CavitySerialization> cavities;
      // typename Volume::FT_output area = 0;
      // for(unsigned i = 0; i < volume.get_number_of_cavities(); i++)
      // 	{
      // 	  cavities.push_back(CavitySerialization(&volume, i, Self::s_is_interval, Self::s_precision));
      // 	  area += volume.get_area_of_cavity(i);
      // 	}
      // if(Self::s_is_interval)
      // 	{
      // 	  double inf = area.inf();
      // 	  double sup = area.sup();
      // 	  ar <<  boost::serialization::make_nvp("total_cavity_area_inf", inf);
      // 	  ar <<  boost::serialization::make_nvp("total_cavity_area_sup", sup);
      // 	}
      // else
      // 	{
      // 	  double d = CGAL::to_double(area);
      // 	  ar <<  boost::serialization::make_nvp("total_cavity_volume", d);
      // 	}

      // ar << boost::serialization::make_nvp("cavities", cavities);

    }

    template <class ModuleTraits, class OutputArchive>
    template <class Volume>
    void
    T_Union_of_balls_surface_volume_3_module<ModuleTraits, OutputArchive>::
    report_viewer(Volume& volume, const std::string& prefix)
    {
      if(Self::s_volume_viewer_name.compare("vmd") == 0)
	{
	  std::ofstream out((prefix + "_volume.vmd").c_str());
	  SBL::IO::VMD_viewer viewer(out);
	  viewer << "if {[llength [info procs sbl_vorlume]] > 0} {} else {proc ::sbl_vorlume {S} {puts [concat \"Volume: \" [expr [join [$S get user] +]+0]]; puts [concat \"SASA: \" [expr [join [$S get user2] +]+0]]}}\n";
	  for(typename Volume::Alpha_complex_3::Finite_vertices_iterator it = volume.get_alpha_complex().finite_vertices_begin();
	      it != volume.get_alpha_complex().finite_vertices_end(); it++)
	    {
	      viewer << "set selisexisting [info exist sblatomselect]; if {$selisexisting} {unset sblatomselect};\n";
	      viewer << *it;
	      viewer << "set selisexisting [info exist sblatomselect]; if {$selisexisting} {[atomselect top $sblatomselect] set user " << CGAL::to_double(volume.volume(it)) << "; ";
	      viewer << "[atomselect top $sblatomselect] set user2 " << CGAL::to_double(volume.area(it)) << "}\n";
	    }
	  viewer.finalize_molecule();
	}
      else if(Self::s_volume_viewer_name.compare("pymol") == 0)
	{
	  std::ofstream out((prefix + "_volume.py").c_str());
	  SBL::IO::PyMOL_viewer viewer(out);
	  viewer << "sbl_vorlume_data_dict = {}\n";
	  for(typename Volume::Alpha_complex_3::Finite_vertices_iterator it = volume.get_alpha_complex().finite_vertices_begin();
	      it != volume.get_alpha_complex().finite_vertices_end(); it++)
	    {
	      viewer << "if ('selection' in locals() or 'selection' in globals()) and selection != None:\n";
	      viewer << "   selection = None\n";
	      viewer << *it;
	      viewer << "if ('selection' in locals() or 'selection' in globals()) and selection != None:\n";
	      viewer << "   stored.list=[]\n";
	      viewer << "   pymol.cmd.iterate(selection,\"stored.list.append(ID)\")\n";
	      viewer << "   sbl_vorlume_data_dict[int(stored.list[0])] = [" << CGAL::to_double(volume.volume(it)) << ", " <<  CGAL::to_double(volume.area(it)) << "]\n";

	    }
	  viewer << "def sbl_vorlume(selection):\n";
	  viewer << "   stored.list=[]\n";
	  viewer << "   pymol.cmd.iterate(selection,\"stored.list.append(ID)\")\n";
	  viewer << "   v = 0\n";
	  viewer << "   a = 0\n";
	  viewer << "   for val in stored.list:\n";
	  viewer << "      if int(val) in sbl_vorlume_data_dict.keys():\n";
	  viewer << "         vals = sbl_vorlume_data_dict[int(val)]\n";
	  viewer << "      else:\n";
	  viewer << "         vals = [0, 0]\n";
	  viewer << "      v += float(vals[0])\n";
	  viewer << "      a += float(vals[1])\n";
	  viewer << "   print(\"Volume:\", v, \"SASA:\", a)\n";
	  viewer.finalize_molecule();
	}
      else if(Self::s_volume_viewer_name.compare("chimerax") == 0)
	{
	  // Volume and area of each atom become the atom attributes sbl_volume and sbl_area,
	  // and the command "sbl_vorlume <atoms>" reports their sums.
	  std::ofstream out((prefix + "_volume_chimerax.py").c_str());
	  SBL::IO::ChimeraX_viewer viewer(out);
	  viewer << "_sbl_vorlume = {}\n";
	  for(typename Volume::Alpha_complex_3::Finite_vertices_iterator it = volume.get_alpha_complex().finite_vertices_begin();
	      it != volume.get_alpha_complex().finite_vertices_end(); it++)
	    {
	      viewer << *it;
	      viewer << "if _sbl_sel: _sbl_vorlume[_sbl_sel.pop()] = (" << CGAL::to_double(volume.volume(it)) << ", " << CGAL::to_double(volume.area(it)) << ")\n";
	    }
	  viewer << R"SBLPY(
def _sbl_vorlume_attributes():
    from chimerax.atomic import Atom, all_atoms
    Atom.register_attr(session, 'sbl_volume', 'SBL', attr_type=float)
    Atom.register_attr(session, 'sbl_area', 'SBL', attr_type=float)
    count = 0
    for a in all_atoms(session):
        r = a.residue
        key = (r.chain_id.strip(), r.number, r.insertion_code.strip(), a.name)
        if key in _sbl_vorlume:
            a.sbl_volume, a.sbl_area = _sbl_vorlume[key]
            count += 1
    session.logger.info('SBL vorlume: volume and area set on %d atoms (attributes sbl_volume, sbl_area)' % count)

def sbl_vorlume(session, atoms):
    v = sum(getattr(a, 'sbl_volume', 0.0) or 0.0 for a in atoms)
    s = sum(getattr(a, 'sbl_area', 0.0) or 0.0 for a in atoms)
    session.logger.info('Volume: %g SASA: %g' % (v, s))
    return v, s

from chimerax.core.commands import register as _sbl_register, CmdDesc as _sbl_CmdDesc
from chimerax.atomic import AtomsArg as _sbl_AtomsArg
_sbl_register('sbl_vorlume', _sbl_CmdDesc(required=[('atoms', _sbl_AtomsArg)], synopsis='SBL volume and area of atoms'), sbl_vorlume, logger=session.logger)
_sbl_vorlume_attributes()
)SBLPY";
	  viewer.finalize_molecule();
	}
    }


  }//end namespace Modules

}//end namespace SBL

#endif
