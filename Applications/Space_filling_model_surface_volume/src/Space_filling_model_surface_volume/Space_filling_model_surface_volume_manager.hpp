#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_HPP_

/**
   \file Space_filling_model_surface_volume_manager.hpp

   \brief Manager for running surface area and volume computation over a family of input 3D balls / particles.

   \author Tom Dreyfus
 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_APPLICATION_MANAGER_BASE_HPP_
#include <SBL/Modules/Application_manager_base.hpp>
#endif

#ifndef _SBL_MODULES_FILE_LOADER_MODULE_HPP_
#include <SBL/Modules/File_loader_module.hpp>
#endif

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

//List of classes
template <class SpaceFillingModelSurfaceVolumeTraits> class T_Space_filling_model_surface_volume_manager;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_manager,
   Manager for running surface area and volume computation over a family of input 3D balls / particles.,

   \details The class is designed such that all the defined operations
   are independent from the input format (3D balls or particles)\,
   allowing to compute the surface area and the volume of the boundary
   of the union of input 3D balls loaded from a txt file\, or of a
   molecular structure defined in a PDB file.

   \tparam SpaceFillingModelSurfaceVolumeTraits Traits class defining
   the main data structures and algorithms used in the application (see T_Space_filling_model_surface_volume_traits).

   }
*/
template <class SpaceFillingModelSurfaceVolumeTraits>
class T_Space_filling_model_surface_volume_manager : public SBL::Modules::Application_manager_base
{

  //Types

public:

  typedef T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits> Self;

  typedef SBL::Modules::Application_manager_base                                             Base;

private:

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

  //! \name Attributes
  //! @{

private:

  SBL::Modules::T_File_loader_module<SpaceFillingModelSurfaceVolumeTraits>*                              m_file_loader_module;

  SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelSurfaceVolumeTraits>*         m_alpha_complex_module;

  SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelSurfaceVolumeTraits>*                m_boundary_module;

  SBL::Modules::T_Union_of_balls_surface_volume_3_module<SpaceFillingModelSurfaceVolumeTraits>*          m_surface_volume_module;

  //! @}
  //! \name Constructors
  //! @{
    
public:
  
  //! Constructs the manager from the application name, and the specific helper to use.
  inline T_Space_filling_model_surface_volume_manager(const std::string& application_name,
						      const std::string& specific_help);

  //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex and the volume functors.
  inline ~T_Space_filling_model_surface_volume_manager(void);
  //! \endcond

  //! @}
  //! \name Obsolete
  //! @{
    
public:

  // /** \brief Step 1: Loads the data (3D balls or particles) from the input file.
  
  //     \details Loading a text file does not call for any comment. On
  //     the other hand, loading a PDB file is accomplished by the <a
  //     HREF="http://esbtl.sourceforge.net/"> ESBTL library</a>, see
  //     also \cite lcb-estbl-10 . Note that this library allows defining
  //     highly parameterized PDB parsers, more or less stringent on the
  //     PDB format.  In particular, it is possible to load all the
  //     atoms into C++ container(s), with selection mechanisms. This
  //     step is taken care of by the class
  //     SBL::Models::T_PDB_file_loader.*/

  // /** \brief Step 2: Builds the alpha-complex of the input 3D balls.

  //     \details When using \vorlumeET, the \eql{\alpha}-complex of
  //     these spheres is computed, as described in the CGAL
  //     documentation. When using \vorlumeEP, the class
  //     SBL::CSB::T_Alpha_complex_of_molecular_model<\refPackage{ParticleTraits}>
  //     is used instead, allowing to represent each particle with a
  //     vertex of the \eql{\alpha}-complex. The
  //     \refPackage{ParticleTraits} concept defines the base data
  //     structure for representing a particle.*/

  // /** \brief Step 3: Computes the boundary of the union of the input 3D balls / particles.

  //     \details The boundary of the union of balls, which consists of
  //     spherical polygons bounded by circle arcs themselves bounded by
  //     points, is represented using the <a
  //     href="http://doc.cgal.org/latest/HalfedgeDS/index.html">Halfedge
  //     Data Structure</a> of the CGAL library: each spherical cap is
  //     represented by a face, each face being possibly bounded by one
  //     or more oriented edges called the halfedges. When two faces are
  //     adjacent, they share a common edge represented by two halfedges
  //     with opposite orientations.

  //     The package \refPackage{Union_of_balls_boundary_3} provides the
  //     class
  //     SBL::GT::T_Union_of_balls_boundary_3_data_structure<\TParam{WeightedAlphaComplex3},
  //     \TParam{bool IS_CCW}, \TParam{HalfedgeDSBase}> for
  //     representing this halfedge data structure. The first template
  //     parameter is the representation of the \eql{\alpha}-complex of
  //     the input data. The second parameter is a tag determining the
  //     orientation of all the half-edges around a face (by default, the
  //     face lies to the left of the bounding half-edges). Finally, the
  //     third parameter is the base class for the used halfedge data structure
  //     (a base minimal structure is given by default).
  //  */

  // /** \brief Step 4: Computes the volumes and surface areas from the \eql{\alpha}-complex.

  //     \details As mentioned in section \ref sec-vorlume-using-output,
  //     two computations are required for determining the volume of a
  //     restriction \eql{R}:

  //     \li computing the volume of a pyramid whose base is a spherical
  //     cap, and whose apex is the center of the ball of \eql{R},

  //     \li computing the volume of a pyramid whose base is the
  //     restriction of a Voronoi face bounding \eql{R}, and whose apex is the
  //     center of the ball of \eql{R}.

  //     Adding up the volumes of all pyramids partitioning \eql{R}
  //     yields the volume of \eql{R}. Note that the computation of the
  //     volume of pyramids whose base is a spherical cap requires
  //     computing the surface area of this cap. In particular, the sum
  //     of all surface areas from a restriction defines the surface area
  //     of this restriction.

  //     The package \refPackage{Union_of_balls_surface_volume_3}
  //     provides the class
  //     SBL::GT::T_Union_of_balls_volume_3<\TParam{AlphaComplex3},
  //     \TParam{SphericalKernel3}, \TParam{UnionOfBallsBoundary3}>
  //     computing the volume of all the restrictions of an input set of
  //     balls. The first parameter is a model of the
  //     \eql{\alpha}-complex of the input balls. Note that the number
  //     type used for representing the input data is derived from
  //     \TParam{AlphaComplex3}. The second parameter is a kernel used to
  //     define objects and constructions related the computation over a
  //     sphere. It defines also the number type used for representing
  //     the intersection points between the spheres. The last template
  //     parameter is a representation of the boundary of the union of
  //     balls, as defined in T_Space_filling_model_surface_volume_manager::step_3_build_boundary.
  // */
    
  //! Runs all the algorithms from Step 1 to Step 4.
  inline void run_application(void); 

  //! @}

};//end class T_Space_filling_model_surface_volume_manager
  
//Implementation

template <class SpaceFillingModelSurfaceVolumeTraits>
T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
T_Space_filling_model_surface_volume_manager(const std::string& application_name,
					     const std::string& specific_help)
  : Base(application_name),
    m_file_loader_module(new SBL::Modules::T_File_loader_module<SpaceFillingModelSurfaceVolumeTraits>()),
    m_alpha_complex_module(new SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelSurfaceVolumeTraits>()),
    m_boundary_module(new SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelSurfaceVolumeTraits>()),
    m_surface_volume_module(new SBL::Modules::T_Union_of_balls_surface_volume_3_module<SpaceFillingModelSurfaceVolumeTraits>())
{
  Base::add_helper(specific_help);
  Base::add_module(this->m_file_loader_module);
  Base::add_module(this->m_alpha_complex_module);
  Base::add_module(this->m_boundary_module);
  Base::add_module(this->m_surface_volume_module);
}
  
//! \cond INTERNAL_PUBLIC_METHODS
template <class SpaceFillingModelSurfaceVolumeTraits>
T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
  ~T_Space_filling_model_surface_volume_manager(void)
{
  delete this->m_file_loader_module;
  delete this->m_alpha_complex_module;
  delete this->m_boundary_module;
  delete this->m_surface_volume_module;
}
//! \endcond


template <class SpaceFillingModelSurfaceVolumeTraits>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
run_application(void)
{
    Base::step_begin("Loading File");
    this->m_file_loader_module->run();
    Base::step_end();

    Base::step_begin("Building Alpha-complex");
    this->m_alpha_complex_module->run(this->m_file_loader_module->get_input_data());
    Base::step_end();

    Base::step_begin("Building the Boundary");
    this->m_boundary_module->run(this->m_alpha_complex_module->get_alpha_complex());
    Base::step_end();

    Base::step_begin("Computing Volumes");
    this->m_surface_volume_module->run(this->m_boundary_module->get_boundary());
    Base::step_end();

    // if(Base::verbose())
    //   Base::log() << "Reporting the shelling forests..." << std::endl;
    // this->m_patch_sheller_A_module->template report<boost::archive::xml_oarchive>(Base::get_output_prefix() + "_partner_A_");
    // this->m_patch_sheller_B_module->template report<boost::archive::xml_oarchive>(Base::get_output_prefix() + "_partner_B_");
    
    if(Base::verbose())
      Base::log() << "Doing the statistics..." << std::endl;
    Base::statistics();
}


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


#endif
