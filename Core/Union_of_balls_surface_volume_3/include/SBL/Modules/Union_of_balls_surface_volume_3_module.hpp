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

#ifndef  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#define  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#include <CGAL/Exact_spherical_kernel_3.hpp>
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
    template <class UnionOfBallsSurfaceVolume3ModuleTraits> 
    class T_Union_of_balls_surface_volume_3_module;

    /**
       \addPackageComponent{Union_of_balls_surface_volume_3, T_Union_of_balls_surface_volume_3_module,
       Application's module for building the alpha-complex of a molecular model.,


       \tparam UnionOfBallsSurfaceVolume3ModuleTraits Traits class for the module (see \refUserManual{Union_of_balls_surface_volume_3} user's manual).

       }
    */
    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    class T_Union_of_balls_surface_volume_3_module : public SBL::Modules::Application_module_base
    {
      
      //Types

    public:

      typedef T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits> Self;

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

      typedef CGAL::Exact_spherical_kernel_3                                    Spherical_kernel_3_exact;

      typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                 Geometric_kernel_interval;

      typedef CGAL::Algebraic_kernel_for_spheres_2_3
      <typename Geometric_kernel_interval::FT>                                  Algebraic_kernel_interval;

      typedef CGAL::Spherical_kernel_3<Geometric_kernel_interval, 
				       Algebraic_kernel_interval>               Spherical_kernel_3_interval;

      typedef SBL::GT::T_Union_of_balls_volume_3
      <Alpha_complex, Spherical_kernel_3_exact, Union_of_balls_boundary_3>      Union_of_balls_surface_volume_3_SK_exact;

      typedef SBL::GT::T_Union_of_balls_volume_3
      <Alpha_complex, Spherical_kernel_3_interval, Union_of_balls_boundary_3>   Union_of_balls_surface_volume_3_SK_interval;

      struct Union_of_balls_surface_volume_3;

    private:

      //! @}
      //! \name Attributes
      //! @{

    private:

      bool                                         m_is_exact;

      bool                                         m_is_interval;

      unsigned                                     m_precision;

      Union_of_balls_surface_volume_3              m_surface_volume;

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

      //! Const access to the volume computation.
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

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    struct T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
      Union_of_balls_surface_volume_3
    {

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

    };//end struct Union_of_balls_surface_volume_3

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    T_Union_of_balls_surface_volume_3_module(void)
      : m_description(new boost::program_options::options_description("Surface Area and Volume")),
	m_is_exact(false),
	m_is_interval(false),
	m_precision(5)
    {

      //In debug mode, the use of the exact spherical kernel is mandatory for checking all the assertions.
#ifndef NDEBUG
      this->m_is_exact = true;  
      this->m_description->add_options()
	("interval",
	 boost::program_options::value<bool>(&this->m_is_interval)->default_value(false)->implicit_value(true), 
	 "Areas and Volumes are reported as intervals")
	("precision",
	 boost::program_options::value<unsigned>(&this->m_precision)->default_value(5), 
	 "Number of decimals for the output areas and volumes");
#else    
      this->m_description->add_options()
	("exact",
	 boost::program_options::value<bool>(&this->m_is_exact)->default_value(false)->implicit_value(true), 
	 "Areas and Volumes are computed with an exact representation of the objects over a 3D sphere")
	("interval",
	 boost::program_options::value<bool>(&this->m_is_interval)->default_value(false)->implicit_value(true), 
	 "Areas and Volumes are reported as intervals")
	("precision",
	 boost::program_options::value<unsigned>(&this->m_precision)->default_value(5), 
	 "Number of decimals for the output areas and volumes");
#endif
    }
    
    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    T_Union_of_balls_surface_volume_3_module(const Self& other)
      : m_description(NULL),
	m_is_exact(other.m_is_exact),
	m_is_interval(other.m_is_interval),
	m_precision(other.m_precision)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    ~T_Union_of_balls_surface_volume_3_module(void)
    {
      if(this->m_description != NULL) 
	delete this->m_description;
      this->m_description = NULL;
    }
    //! \endcond

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    const typename T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::Union_of_balls_surface_volume_3&
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    get_surface_volume(void)const
    {
      return this->m_surface_volume;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    typename T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::Union_of_balls_surface_volume_3&
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    get_surface_volume(void)
    {
      return this->m_surface_volume;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    const boost::program_options::options_description*
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    get_options(void)const
    {
      return this->m_description;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    boost::program_options::options_description*
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    get_options(void)
    {
      return this->m_description;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    std::string
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      if(this->m_description != NULL)
	{
	  if(this->m_is_exact)
	    prefix += "_is_exact_";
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

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    run(Alpha_complex& alpha_complex)
    {
      if(this->m_surface_volume.exact != NULL)
	delete this->m_surface_volume.exact;
      if(this->m_surface_volume.inexact != NULL)
	delete this->m_surface_volume.inexact;
      if(this->m_is_exact)
	  this->m_surface_volume.exact = new Union_of_balls_surface_volume_3_SK_exact(alpha_complex);
      else
	  this->m_surface_volume.inexact = new Union_of_balls_surface_volume_3_SK_interval(alpha_complex);
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    run(Union_of_balls_boundary_3& boundary)
    {
      if(this->m_surface_volume.exact != NULL)
	delete this->m_surface_volume.exact;
      if(this->m_surface_volume.inexact != NULL)
	delete this->m_surface_volume.inexact;
      if(this->m_is_exact)
	  this->m_surface_volume.exact = new Union_of_balls_surface_volume_3_SK_exact(boundary);
      else
	  this->m_surface_volume.inexact = new Union_of_balls_surface_volume_3_SK_interval(boundary);
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_surface_volume.exact == NULL && this->m_surface_volume.inexact == NULL)
	return;

      out << "Statistics on the areas and volumes..."<< std::endl;
      int i = out.precision();
      out << std::setprecision(this->m_precision);
      if(this->m_is_interval)
	{
	  if(this->m_is_exact)
	    {
	      out << "-- Total volume: " << this->m_surface_volume.exact->volume() << std::endl;
	      out << "-- Total surface area: " << this->m_surface_volume.exact->area() << std::endl;
	    }
	  else
	    {
	      out << "-- Total volume: " << this->m_surface_volume.inexact->volume() << std::endl;
	      out << "-- Total surface area: " << this->m_surface_volume.inexact->area() << std::endl;
	    }
	}
      else
	{
	  if(this->m_is_exact)
	    {
	      out << "-- Total volume: " << CGAL::to_double(this->m_surface_volume.exact->volume()) << std::endl;
	      out << "-- Total surface area: " << CGAL::to_double(this->m_surface_volume.exact->area())<< std::endl;
	    }
	  else
	    {
	      out << "-- Total volume: " << CGAL::to_double(this->m_surface_volume.inexact->volume()) << std::endl;
	      out << "-- Total surface area: " << CGAL::to_double(this->m_surface_volume.inexact->area())<< std::endl;
	    }
	}
      out << std::setprecision(i);
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    template <class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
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
