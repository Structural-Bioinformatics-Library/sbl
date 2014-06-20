#ifndef _UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#define _UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_

/**
   \file Union_of_balls_surface_volume_3_module.hpp

   \brief Application's module for building the alpha-complex of a molecular model

   \author Tom Dreyfus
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

#ifndef  _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_HIERARCHICAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#endif

#ifndef _SBL_IO_UNION_OF_BALLS_SURFACE_VOLUME_3_OSERIALIZATION_HPP_
#include <SBL/IO/Union_of_balls_surface_volume_3_oserialization.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive> 
    class T_Union_of_balls_surface_volume_3_module;

    /**
       \addPackageComponent{Union_of_balls_surface_volume_3, T_Union_of_balls_surface_volume_3_module,
       Application's module for building the alpha-complex of a molecular model.,


       Computes the volumes and surface areas from an \eql{\alpha}-complex.

       As mentioned in section \ref sec-vorlume-using-output,
       two computations are required for determining the volume of a
       restriction \eql{R}:

       \li computing the volume of a pyramid whose base is a spherical
       cap, and whose apex is the center of the ball of \eql{R},
       
       \li computing the volume of a pyramid whose base is the
       restriction of a Voronoi face bounding \eql{R}, and whose apex is the
       center of the ball of \eql{R}.

       Adding up the volumes of all pyramids partitioning \eql{R}
       yields the volume of \eql{R}. Note that the computation of the
       volume of pyramids whose base is a spherical cap requires
       computing the surface area of this cap. In particular, the sum
       of all surface areas from a restriction defines the surface area
       of this restriction.
       
       The package \refPackage{Union_of_balls_surface_volume_3}
       provides the class
       SBL::GT::T_Union_of_balls_volume_3<\TParam{AlphaComplex3},
       \TParam{SphericalKernel3}, \TParam{UnionOfBallsBoundary3}>
       computing the volume of all the restrictions of an input set of
       balls. The first parameter is a model of the
       \eql{\alpha}-complex of the input balls. Note that the number
       type used for representing the input data is derived from
       \TParam{AlphaComplex3}. The second parameter is a kernel used to
       define objects and constructions related the computation over a
       sphere. It defines also the number type used for representing
       the intersection points between the spheres. The last template
       parameter is a representation of the boundary of the union of
       balls, as defined in T_Space_filling_model_surface_volume_manager::step_3_build_boundary.
       
       \tparam UnionOfBallsSurfaceVolume3ModuleTraits Traits class for the module (see \refUserManual{Union_of_balls_surface_volume_3} user's manual).
       
       }
    */
    template <class UnionOfBallsSurfaceVolume3ModuleTraits, 
	      class OutputArchive = SBL::IO::T_Hierarchical_serialization_xml_oarchive<typename UnionOfBallsSurfaceVolume3ModuleTraits::Alpha_complex::Vertex_handle> 
	      >
    class T_Union_of_balls_surface_volume_3_module : public SBL::Modules::Module_base
    {
      
      //Types

    public:

      typedef T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, 
						       OutputArchive>                          Self;

      typedef SBL::Modules::Module_base                                                        Base;

      struct Module_input;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Representation of the boundary of the union of 3D balls.
      typedef typename UnionOfBallsSurfaceVolume3ModuleTraits::
      Alpha_complex                                                             Alpha_complex;

      //! \name Types
      //! @{

    public:

      typedef CGAL::Exact_spherical_kernel_3                                    Spherical_kernel_3_exact;

      typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                 Geometric_kernel_interval;

      typedef CGAL::Algebraic_kernel_for_spheres_2_3
      <typename Geometric_kernel_interval::FT>                                  Algebraic_kernel_interval;

      typedef CGAL::Spherical_kernel_3<Geometric_kernel_interval, 
				       Algebraic_kernel_interval>               Spherical_kernel_3_interval;

      typedef SBL::GT::T_Union_of_balls_volume_3
      <Alpha_complex, Spherical_kernel_3_exact>                                 Union_of_balls_surface_volume_3_SK_exact;

      typedef SBL::GT::T_Union_of_balls_volume_3
      <Alpha_complex, Spherical_kernel_3_interval>                              Union_of_balls_surface_volume_3_SK_interval;

      typedef typename Union_of_balls_surface_volume_3_SK_exact::
      Union_of_balls_boundary_3                                                 Union_of_balls_boundary_3;

      struct Union_of_balls_surface_volume_3;

    private:

      typedef SBL::IO::T_Union_of_balls_surface_volume_3_restriction_oserialization
      <Union_of_balls_surface_volume_3_SK_exact>                                Volume_restriction_oserialization_exact;

      typedef SBL::IO::T_Union_of_balls_surface_volume_3_restriction_oserialization
      <Union_of_balls_surface_volume_3_SK_interval>                             Volume_restriction_oserialization_interval;

      typedef SBL::IO::T_Union_of_balls_surface_volume_3_cavity_oserialization
      <Union_of_balls_surface_volume_3_SK_exact>                                Volume_cavity_oserialization_exact;

      typedef SBL::IO::T_Union_of_balls_surface_volume_3_cavity_oserialization
      <Union_of_balls_surface_volume_3_SK_interval>                             Volume_cavity_oserialization_interval;

      //! @}
      //! \name Attributes
      //! @{

    private:

      bool                                         m_is_exact;

      bool                                         m_is_interval;

      unsigned                                     m_precision;

      Union_of_balls_surface_volume_3              m_surface_volume;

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

    private:

      template <class RestrictionSerialization, class CavitySerialization, class Volume>
      inline void report(Volume& volume, OutputArchive& ar);
    
    public:

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built shelling forest.
      inline void statistics(std::ostream& out);

      //! Report the shelling forest in an output file.
      inline void report(const std::string& prefix);

      //! \brief Run the module by building the shelling forest of the input boundary and patch.
      inline void run(Alpha_complex& alpha_complex);

      //! \brief Run the module by building the shelling forest of the input boundary and patch.
      inline void run(Union_of_balls_boundary_3& boundary);

      //! \brief Run the module by building the shelling forest of the input boundary and patch.
      inline void run(typename Base::Module_input& input, bool verbose, std::ostream& out);

      //! @}

    };//end class T_Union_of_balls_surface_volume_3_module
  
    //Implementation

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    struct T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
      Module_input : public T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::Base::Module_input
    {

      Alpha_complex* alpha_complex;

      Union_of_balls_boundary_3* boundary;

      inline Module_input(void)
	: alpha_complex(NULL),
	  boundary(NULL)
      {
      }
      
    };//end struct Module_input

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    struct T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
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

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
    T_Union_of_balls_surface_volume_3_module(void)
      : Base("Surface Area and Volume"),
	m_is_exact(false),
	m_is_interval(false),
	m_precision(5)
    {

      //In debug mode, the use of the exact spherical kernel is mandatory for checking all the assertions.
#ifndef NDEBUG
      this->m_is_exact = true;  
      Base::get_options()->add_options()
	("interval",
	 boost::program_options::value<bool>(&this->m_is_interval)->default_value(false)->implicit_value(true), 
	 "Areas and Volumes are reported as intervals")
	("precision",
	 boost::program_options::value<unsigned>(&this->m_precision)->default_value(5), 
	 "Number of decimals for the output areas and volumes");
#else    
      Base::get_options()->add_options()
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
    
    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
    T_Union_of_balls_surface_volume_3_module(const Self& other)
      : Base(),
	m_is_exact(other.m_is_exact),
	m_is_interval(other.m_is_interval),
	m_precision(other.m_precision)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
    ~T_Union_of_balls_surface_volume_3_module(void)
    {
    }
    //! \endcond

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    const typename T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::Union_of_balls_surface_volume_3&
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
    get_surface_volume(void)const
    {
      return this->m_surface_volume;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    typename T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::Union_of_balls_surface_volume_3&
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
    get_surface_volume(void)
    {
      return this->m_surface_volume;
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    std::string
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      if(this->get_options() != NULL)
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

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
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

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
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

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
    run(typename Base::Module_input& input, bool verbose, std::ostream& out)
    {
      Module_input& input_spe = (Module_input&)input;
      if(input_spe.boundary != NULL)
	this->run(*input_spe.boundary);
      else if(input_spe.alpha_complex != NULL)
	this->run(*input_spe.alpha_complex);
	
    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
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

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    template <class RestrictionSerialization, class CavitySerialization, class Volume>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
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
  
      if(this->m_is_interval)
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
	restrictions.push_back(RestrictionSerialization(&volume, it, this->m_is_interval, this->m_precision));

      ar << boost::serialization::make_nvp("restrictions", restrictions);

      std::list<CavitySerialization> cavities;
      typename Volume::FT_output area = 0;
      for(unsigned i = 0; i < volume.get_number_of_cavities(); i++)
	{
	  cavities.push_back(CavitySerialization(&volume, i, this->m_is_interval, this->m_precision));
	  area += volume.get_area_of_cavity(i);
	}
      if(this->m_is_interval)
	{
	  double inf = area.inf();
	  double sup = area.sup();
	  ar <<  boost::serialization::make_nvp("total_cavity_area_inf", inf);
	  ar <<  boost::serialization::make_nvp("total_cavity_area_sup", sup);
	}
      else
	{
	  double d = CGAL::to_double(area);
	  ar <<  boost::serialization::make_nvp("total_cavity_volume", d);
	}

      ar << boost::serialization::make_nvp("cavities", cavities);

    }

    template <class UnionOfBallsSurfaceVolume3ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits, OutputArchive>::
    report(const std::string& prefix)
    {  
      std::string f_name = prefix + "_surface_volumes.xml";
      std::ofstream out_xml(f_name.c_str());
      OutputArchive* xml = new OutputArchive(out_xml);
      if(this->m_is_exact)
	this->template report<Volume_restriction_oserialization_exact, 
			      Volume_cavity_oserialization_exact>(*this->m_surface_volume.exact, *xml);
      else
	this->template report<Volume_restriction_oserialization_interval, 
			      Volume_cavity_oserialization_interval>(*this->m_surface_volume.inexact, *xml);
      delete xml;
      out_xml.close();

      

    }

  }//end namespace Modules

}//end namespace SBL

#endif
