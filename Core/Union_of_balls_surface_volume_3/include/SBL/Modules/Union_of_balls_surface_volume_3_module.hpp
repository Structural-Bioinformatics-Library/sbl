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
#include <CGAL/Exact_spherical_kernel_3.h>
#endif

#ifndef  _CGAL_SPHERICAL_KERNEL_3_H_
#define  _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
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
    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    class T_Union_of_balls_surface_volume_3_module : public SBL::Modules::Application_module_base
    {
      
      //Types

    public:

      typedef T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits> Self;

      typedef SBL::Modules::Application_module_base                                            Base;

      struct Module_input_base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Representation of the boundary of the union of 3D balls.
      typedef typename UnionOfBallsSurfaceVolume3ModuleTraits::
      Alpha_complex                                                             Alpha_complex;

      typedef typename UnionOfBallsSurfaceVolume3ModuleTraits:: template
      Union_of_balls_surface_volume_3_module_input<Module_input_base>           Module_input;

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
      inline void run(typename Base::Module_input* input, bool verbose, std::ostream& out);

      //! @}

    };//end class T_Union_of_balls_surface_volume_3_module
  
    //Implementation

    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    struct T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
      Module_input_base : public T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::Base::Module_input
    {

      Alpha_complex* alpha_complex;

      Union_of_balls_boundary_3* boundary;

      inline Module_input_base(void)
	: alpha_complex(NULL),
	  boundary(NULL)
      {
      }
      
    };//end struct Module_input_base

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
    
    template <class UnionOfBallsSurfaceVolume3ModuleTraits>
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    T_Union_of_balls_surface_volume_3_module(const Self& other)
      : Base(),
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
    std::string
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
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
    run(typename Base::Module_input* input, bool verbose, std::ostream& out)
    {
      assert(input != NULL);

      Module_input* input_spe = (Module_input*)input;
      if(input_spe->boundary != NULL)
	this->run(*input_spe->boundary);
      else if(input_spe->alpha_complex != NULL)
	this->run(*input_spe->alpha_complex);
	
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
    void
    T_Union_of_balls_surface_volume_3_module<UnionOfBallsSurfaceVolume3ModuleTraits>::
    report(const std::string& prefix)
    {  
      // std::ostringstream f_name_xml;
      // f_name_xml << prefix << "_surface_volumes.xml";
      // std::ofstream out_xml(f_name_xml.str().c_str());
      // OutputArchive* xml = new OutputArchive(out_xml);
      assert(false);
      //TODO: report for each vertex the list of areas and its volume)
      // delete xml;
      // out_xml.close();
    }

  }//end namespace Modules

}//end namespace SBL

#endif

//SERIALIZATION TO DO

//private:

  // //! Output serialization for the restrictions' volume when using the most accurate calculation.
  // typedef T_Space_filling_model_surface_volume_restriction_output_serialization
  // <SpaceFillingModelSurfaceVolumeTraits,
  //  typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_exact>   Space_filling_model_surface_volume_restriction_output_serialization_exact;

  // //! Output serialization for the restrictions' volume when using the fastest calculation.
  // typedef T_Space_filling_model_surface_volume_restriction_output_serialization
  // <SpaceFillingModelSurfaceVolumeTraits,
  //  typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_inexact> Space_filling_model_surface_volume_restriction_output_serialization_inexact;

  // //! Output serialization for the cavities' volume when using the most accurate calculation.
  // typedef T_Space_filling_model_surface_volume_cavity_output_serialization
  // <SpaceFillingModelSurfaceVolumeTraits,
  //  typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_exact>      Space_filling_model_surface_volume_cavity_output_serialization_exact;

  // //! Output serialization for the cavities' volume when using the fastest calculation.
  // typedef T_Space_filling_model_surface_volume_cavity_output_serialization
  // <SpaceFillingModelSurfaceVolumeTraits,
  //  typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_inexact>    Space_filling_model_surface_volume_cavity_output_serialization_inexact;

// template <class SpaceFillingModelSurfaceVolumeTraits>
// template <class UnionOfBallsVolume3, class RestrictionOutput, class CavityOutput>
// void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
// write_xml_file(UnionOfBallsVolume3& volume)const
// {
//   std::string f_name = this->m_dapp.get_output_prefix() + "_volumes.xml";
//   std::ofstream xml_out(f_name.c_str());
//   typedef SBL::IO::T_Hierarchical_serialization_xml_oarchive<typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::Vertex>
//     Output_archive;
//   Output_archive* xml = new Output_archive(xml_out);

//   unsigned nb = 0;
//   unsigned ne = 0;
//   for(unsigned i = 0; i < volume.get_number_of_finite_vertices(); i++)
//     if(volume.is_buried(i))
//       nb++;
//     else
//       ne++;

//   unsigned n = nb + ne;
//   *xml <<  boost::serialization::make_nvp("total_particles", n);
//   *xml <<  boost::serialization::make_nvp("buried_particles", nb);
//   *xml <<  boost::serialization::make_nvp("exposed_particles", ne);
  
//   if(this->m_is_interval)
//     {
//       double inf = volume.volume().inf();
//       double sup = volume.volume().sup();
//       *xml <<  boost::serialization::make_nvp("total_volume_inf", inf);
//       *xml <<  boost::serialization::make_nvp("total_volume_sup", sup);
//       inf = volume.area().inf();
//       sup = volume.area().sup();
//       *xml <<  boost::serialization::make_nvp("total_area_inf", inf);
//       *xml <<  boost::serialization::make_nvp("total_area_sup", sup);
//     }
//   else
//     {
//       double d = CGAL::to_double(volume.volume());
//       *xml <<  boost::serialization::make_nvp("total_volume", d);
//       d = CGAL::to_double(volume.area());
//       *xml <<  boost::serialization::make_nvp("total_area", d);
//     }

//   std::list<RestrictionOutput> restrictions;
//   for(typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::Finite_vertices_iterator 
// 	it = volume.get_alpha_complex().finite_vertices_begin(); 
//       it != volume.get_alpha_complex().finite_vertices_end(); it++)
//     {
//       xml->store_data(&*it);
//       restrictions.push_back(RestrictionOutput(&volume, it, this->m_is_interval, this->m_digits));
//     }

//   *xml << boost::serialization::make_nvp("restrictions", restrictions);

//   std::list<CavityOutput> cavities;
//    typename UnionOfBallsVolume3::FT_output area = 0;
//   for(unsigned i = 0; i < volume.get_number_of_cavities(); i++)
//     {
//       cavities.push_back(CavityOutput(&volume, i, this->m_is_interval, this->m_digits));
//       area += volume.get_area_of_cavity(i);
//     }
//   if(this->m_is_interval)
//     {
//       double inf = area.inf();
//       double sup = area.sup();
//       *xml <<  boost::serialization::make_nvp("total_cavity_area_inf", inf);
//       *xml <<  boost::serialization::make_nvp("total_cavity_area_sup", sup);
//     }
//   else
//     {
//       double d = CGAL::to_double(area);
//       *xml <<  boost::serialization::make_nvp("total_cavity_volume", d);
//     }

//   *xml << boost::serialization::make_nvp("cavities", cavities);
  
//   delete xml;
//   xml_out.close();
// }
// //! \endcond
