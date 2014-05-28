#ifndef _UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#define _UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_

/**
   \file Union_of_balls_surface_volume_3_module.hpp

   \brief Application's module for building the alpha-complex of a molecular model

   \author Tom Dreyfus
 */

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef  _CGAL_SPHERICAL_KERNEL_3_H_
#define  _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.hpp>
#endif

#ifndef  _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
#endif

#ifndef _SBL_MODULES_APPLICATION_MODULE_BASE_HPP_
#include <SBL/Modules/Application_module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel> 
    class T_Union_of_balls_surface_volume_3_module;

    /**
       \addPackageComponent{Union_of_balls_surface_volume_3, T_Union_of_balls_surface_volume_3_module,
       Application's module for building the alpha-complex of a molecular model.,


       \tparam UnionOfBallsSurfaceVolume3ModuleTraits Traits class for the module (see \refUserManual{Union_of_balls_surface_volume_3} user's manual).

       }
    */
    template <class UnionOfBallsSurfaceVolume3ModuleTraits, 
	      class SphericalKernel = CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<CGAL::Interval_nt<false> >  ,
							       CGAL::Algebraic_kernel_for_spheres_2_3<typename CGAL::Simple_cartesian<CGAL::Interval_nt<false> >::FT> >
	      >
    class T_Union_of_balls_surface_volume_3_module : public SBL::Modules::Application_module_base
    {
      
      //Types

    public:

      typedef T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel> Self;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Representation of the bounadry of the union of 3D balls.
      typedef typename UnionOfBallsSurfaceVolume3ModuleTraits::
      Union_of_balls_boundary_3                                                 Union_of_balls_boundary_3;

      //! \name Types
      //! @{

    public:

      typedef typename  Union_of_balls_boundary_3::Weighted_alpha_complex_3     Alpha_complex;

      typedef SBL::GT::T_Union_of_balls_volume_3
      <Alpha_complex, SphericalKernel, Union_of_balls_boundary_3>               Union_of_balls_surface_volume_3;

      //! @}
      //! \name Attributes
      //! @{

    private:

      bool                                         m_is_interval;

      unsigned                                     m_precision;

      Union_of_balls_surface_volume_3*             m_surface_volume;

      boost::program_options::options_description* m_description;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Union_of_balls_surface_volume_3_module(void);
  
      //! Constructs the module.
      inline T_Union_of_balls_surface_volume_3_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Union_of_balls_surface_volume_3_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the shelling forest.
      inline const Union_of_balls_surface_volume_3& get_surface_volume(void)const;

      //! Access to the shelling forest.
      inline Union_of_balls_surface_volume_3& get_surface_volume(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Const access to the options' description of the module.
      inline const boost::program_options::options_description* get_options(void)const;

      //! Access to the options' description of the module.
      inline boost::program_options::options_description* get_options(void);

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built shelling forest.
      inline void statistics(std::ostream& out);

      //! Report the shelling forest in an output file.
      template <class OutputArchive>
      inline void report(const std::string& prefix);

      //! \brief Run the module by building the shelling forest of the input boundary and patch.
      inline void run(Alpha_complex& alpha_complex);

      //! \brief Run the module by building the shelling forest of the input boundary and patch.
      inline void run(Union_of_balls_boundary_3& boundary);

      //! @}

    };//end class T_Union_of_balls_surface_volume_3_module
  
    //Implementation

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    T_Union_of_balls_surface_volume_3_module(void)
      : m_description(new boost::program_options::options_description("Surface Area and Volume")),
	m_is_interval(false),
	m_precision(5)
    {
      this->m_description->add_options()
	("interval",
	 boost::program_options::value<bool>(&this->m_is_interval)->default_value(false)->implicit_value(true), 
	 "Areas and Volumes are reported as intervals")
	("precision",
	 boost::program_options::value<unsigned>(&this->m_precision)->default_value(5), 
	 "Number of decimals for the output areas and volumes");
    }
    
    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    T_Union_of_balls_surface_volume_3_module(const Self& other)
      : m_description(NULL),
	m_is_interval(other.m_is_interval),
	m_precision(other.m_precision)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    ~T_Union_of_balls_surface_volume_3_module(void)
    {
      if(this->m_surface_volume != NULL)
	delete this->m_surface_volume;
      this->m_surface_volume = NULL;
      if(this->m_description != NULL) 
	delete this->m_description;
      this->m_description = NULL;
    }
    //! \endcond

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    const typename T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::Union_of_balls_surface_volume_3&
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    get_surface_volume(void)const
    {
      assert(this->m_surface_volume != NULL);
      return *this->m_surface_volume;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    typename T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::Union_of_balls_surface_volume_3&
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    get_surface_volume(void)
    {
      assert(this->m_surface_volume != NULL);
      return *this->m_surface_volume;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    const boost::program_options::options_description*
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    get_options(void)const
    {
      return this->m_description;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    boost::program_options::options_description*
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    get_options(void)
    {
      return this->m_description;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    std::string
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      if(this->m_description != NULL)
	{
	  if(this->m_is_interval)
	    prefix += "_is_interval_";
	  if(this->m_precision != 5)
	    {
	      std::ostringstream precision;
	      precision << this->m_precision;
	      prefix += "_precision_" + precision.str() + "_";
	    }
	}
      return prefix;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    run(Alpha_complex& alpha_complex)
    {
      this->m_surface_volume = new Union_of_balls_surface_volume_3(alpha_complex);
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    run(Union_of_balls_boundary_3& boundary)
    {
      this->m_surface_volume = new Union_of_balls_surface_volume_3(boundary);
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    statistics(std::ostream& out)
    {
      if(this->m_surface_volume == NULL)
	return;

      out << "Statistics on the areas and volumes..."<< std::endl;
      int i = out.precision();
      out << std::setprecision(this->m_precision);
      if(this->m_is_interval)
	{
	  out << "-- Total volume: " << this->m_surface_volume->volume() << std::endl;
	  out << "-- Total surface area: " << this->m_surface_volume->area() << std::endl;
	}
      else
	{
	  out << "-- Total volume: " << CGAL::to_double(this->m_surface_volume->volume()) << std::endl;
							out << "-- Total surface area: " << CGAL::to_double(this->m_surface_volume->area())<< std::endl;
	}
      out << std::setprecision(i);
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class SphericalKernel>
    template <class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, SphericalKernel>::
    report(const std::string& prefix)
    {  
      std::ostringstream f_name_xml;
      f_name_xml << prefix << "_surface_volumes.xml";
      std::ofstream out_xml(f_name_xml.str().c_str());
      OutputArchive* xml = new OutputArchive(out_xml);
      assert(false);
      //TODO: report for each vertex the list of areas and its volume)
      delete xml;
      out_xml.close();
    }

  }//end namespace Modules

}//end namespace SBL

#endif
