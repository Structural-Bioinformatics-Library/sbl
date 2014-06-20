#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_

/**
\file Space_filling_model_surface_volume_traits.hpp

   \brief Traits class defining the types for computing the surface and the volume of an union of 3D balls.

   \author Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_SPHERES_3_FILE_LOADER_HPP_
#include <SBL/Models/Spheres_3_file_loader.hpp>
#endif

//Requirements for modules

#ifndef _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#define _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#endif

#ifndef _CGAL_REGULAR_TRIANGULATION_3_H_
#define _CGAL_REGULAR_TRIANGULATION_3_H_
#include <CGAL/Regular_triangulation_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_3_H_
#include <CGAL/Fixed_alpha_shape_3.h>
#endif

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

#ifndef _SBL_IO_WEIGHTED_ALPHA_COMPLEX_3_SERIALIZED_HPP_
#include <SBL/IO/Weighted_alpha_complex_3_serialized.hpp>
#endif

//List of classes
template <class ParticleTraits, class ParticlesBuilder>
struct T_Space_filling_model_surface_volume_traits_for_particles;
template <class GeometricKernel>
struct T_Space_filling_model_surface_volume_traits_for_spheres;

template <class Traits> struct T_Alpha_complex_module;
template <class Traits> struct T_Boundary_module;
template <class Traits> struct T_Surface_volume_module;


/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits_for_particles ,
   Traits class defining the types for computing the surface and the volume of an union of 3D balls.,

   \details It is designed such that the input of the application is a
   molecular structure loaded from a PDB file, that is an ensemble of particles that can be atoms
   or pseudo-atoms\, as defined in \refPackage{ParticleTraits}. There are two template
   parameters.

   \tparam ParticleTraits Traits class defining a particle  (see \refPackage{ParticleTraits})

   \tparam ParticlesBuilder Functor creating atoms or pseudo-atoms for the PDB file loader  (see \refPackage{ParticleTraits})

 }
*/
template <class ParticleTraits, class ParticlesBuilder>
struct T_Space_filling_model_surface_volume_traits_for_particles
{
     
  //File loader for particles files.
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraits::Molecular_system>                                 File_loader;

  typedef ParticleTraits                                                          Particle_traits;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef typename Particle_traits::Atom                                          Alpha_complex_point;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  struct Alpha_complex_input_builder
  {
    template <class ModuleInput>
    inline void operator()(ModuleInput& input)
    {
      assert(input.file_loader_ptr->get_data().has_model(input.file_loader_ptr->get_model_number()));
      ParticlesBuilder()(input.file_loader_ptr->get_data().get_model(input.file_loader_ptr->get_model_number()),
			 std::back_inserter(input.particles));
      input.triangulation.set_added_radius(input.file_loader_ptr->get_radius_of_water_probe());
    }
  };

  //Requirements of Union_of_balls_boundary_3_module
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>    Union_of_balls_boundary_3;

};//end traits class 


/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits_for_spheres ,
   Traits class defining the types for computing the surface and the volume of an union of 3D balls.,

   \details It is designed such that the input of the application is a family of 3D balls loaded from a txt file. The template parameter is:

   \tparam GeometricKernel A traits class defining 3D geometric objects.
 }
*/
template <class GeometricKernel>
struct T_Space_filling_model_surface_volume_traits_for_spheres
{

  typedef typename GeometricKernel::Point_3                                   Point_3;


  typedef CGAL::Weighted_point<Point_3, typename GeometricKernel::FT>         Alpha_complex_point;
     
  //File loader for spheres files.
  typedef SBL::Models::T_Spheres_3_file_loader
  <Alpha_complex_point, Point_3>                                             File_loader;

  typedef CGAL::Regular_triangulation_euclidean_traits_3<GeometricKernel>    Traits;

  template < class Vb = CGAL::Fixed_alpha_shape_vertex_base_3<Traits> >
  class Vb_base : public Vb
  {
  public:
    template < class TDS2 >
    struct Rebind_TDS {
      typedef typename Vb::template Rebind_TDS<TDS2>::Other  Vb2;
      typedef Vb_base<Vb>                                    Other;
    };

    friend class access;

    template <class Archive>
    void serialize(Archive& ar, typename boost::serialization::version_type)
    {
    }
    // friend class access;

    // template <class Archive>
    // void save(Archive& ar, typename boost::serialization::version_type)const
    // {
    //   double x = CGAL::to_double(this->point().point().x());
    //   double y = CGAL::to_double(this->point().point().y());
    //   double z = CGAL::to_double(this->point().point().z());
    //   double w = CGAL::to_double(this->point().weight());
    //   ar & boost::serialization::make_nvp("x", x);
    //   ar & boost::serialization::make_nvp("y", y);
    //   ar & boost::serialization::make_nvp("z", z);
    //   ar & boost::serialization::make_nvp("w", w);
    // }
    // template <class Archive>
    // void load(Archive& ar, typename boost::serialization::version_type)
    // {
    //   assert(false);
    // }
    // BOOST_SERIALIZATION_SPLIT_MEMBER();
  };

  typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits, Vb_base<> >          Vb; 

  typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>                        Cb;

  typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;

  typedef CGAL::Regular_triangulation_3<Traits, Tds>                         Rt;

  typedef CGAL::Fixed_alpha_shape_3<Rt>                                      Alpha_complex;

  struct Alpha_complex_input_builder
  {
    template <class ModuleInput>
    inline void operator()(ModuleInput& input)
    {
      std::copy(input.file_loader_ptr->get_data().begin(),
		input.file_loader_ptr->get_data().end(),
		std::back_inserter(input.particles));
    }

  };

  //Requirements of Union_of_balls_boundary_3_module
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>  Union_of_balls_boundary_3;

};//end traits class 


///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of Alpha_complex_of_molecular_model module
template <class Traits>
struct T_Alpha_complex_module : public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::particles
    //-- Base::triangulation

    typedef typename SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input Base;
    typename Traits::File_loader*                             file_loader_ptr;    

    inline Module_input(typename Traits::File_loader& file_loader)
      : Base(),
	file_loader_ptr(&file_loader)
    {
    }
    
    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    inline void build(void)
    {
      assert(file_loader_ptr != NULL);
      typename Traits::Alpha_complex_input_builder()(*this);
    }
  };//end struct Module_input
};


///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  Boundary module
template <class Traits>
struct T_Boundary_module : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::alpha_complex

    typedef typename SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input Base;
    T_Alpha_complex_module<Traits>* alpha_complex_module_ptr;
    inline Module_input(T_Alpha_complex_module<Traits>& alpha_complex_module)
      : Base(),
	alpha_complex_module_ptr(&alpha_complex_module)
    {
    }
    inline void build(void)
    {
      Base::alpha_complex = &this->alpha_complex_module_ptr->get_alpha_complex();
    }
  };//end struct Module_input
};

///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  Boundary module
template <class Traits>
struct T_Surface_volume_module : public SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::alpha_complex OR
    //-- Base::boundary

    typedef typename SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>::Module_input Base;
    T_Boundary_module<Traits>* boundary_module_ptr;
    inline Module_input(T_Boundary_module<Traits>& boundary_module)
      : Base(),
	boundary_module_ptr(&boundary_module)
    {
    }
    inline void build(void)
    {
      Base::boundary = &this->boundary_module_ptr->get_boundary();
    }
  };//end struct Module_input
};

#endif
