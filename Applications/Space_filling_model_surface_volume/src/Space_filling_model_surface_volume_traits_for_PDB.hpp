#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_FOR_PDB_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_FOR_PDB_HPP_

/**
   \file Space_filling_model_surface_volume_traits_for_PDB.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_surface_volume with PDB files.

   \author Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

//Geometric model
#define USE_FIXED_ALPHA

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

//Volume computation

#ifndef _CGAL_SIMPLE_CARTESIAN_H_
#define _CGAL_SIMPLE_CARTESIAN_H_
#include <CGAL/Simple_cartesian.h>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
#endif

//Statistics

#ifndef _SBL_GT_BETTI_NUMBERS_3_HPP_
#include <SBL/GT/Betti_numbers_3.hpp>
#endif

//Output

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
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

#ifndef _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_SERIALIZED_HPP_
#include <SBL/GT/IO/Weighted_alpha_complex_3_serialized.hpp>
#endif

//List of classes
template <class ParticleTraits, class ESBTLParticlesBuilder>
struct T_Space_filling_model_surface_volume_traits_for_PDB;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits_for_PDB,

   Space_filling_model_surface_volume_traits_for_PDB.hpp,

   Traits class defining the types used in the package for PDB files,

   \tparam ParticleTraits Traits class defining base
   representation of a particle (see \refPackage{ParticleTraits}).

   \tparam ESBTLParticlesBuilder Builder of particles. When a PDB file
   is loaded\, if one wants to use a coarse representation of a
   molecule\, this builder allows to construct the coarse model of the
   input molecule (see \refPackage{ParticleTraits}).   
 }
*/
template <class ParticleTraits, class ESBTLParticlesBuilder>
struct T_Space_filling_model_surface_volume_traits_for_PDB
{

  //Types

public:

  typedef T_Space_filling_model_surface_volume_traits_for_PDB<ParticleTraits, ESBTLParticlesBuilder>   Self;

  //! \name Loading the PDB File
  //! @{

public:

  //! Representation of a molecular system (see \refPackage{ParticleTraits}).
  typedef typename ParticleTraits::Molecular_system                  Molecular_system;

  //! Loader of PDB files (see \refPackage{FileLoader}).
  typedef SBL::Models::T_PDB_file_loader<Molecular_system>           File_loader;
    
  //! @}
  //! \name Alpha Complex
  //! @{

public:

  //! 3D alpha-complex of the molecular model (see \refPackage{Alpha_complex_of_molecular_model}).
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <ParticleTraits>                                                  Alpha_complex;

  //! 3D triangulation underlaying the alpha-complex (see \refPackage{Alpha_complex_of_molecular_model}).
  typedef typename Alpha_complex::Triangulation_of_molecular_model  Triangulation;

  struct Construct_triangulation;
    
  //! @}
  //! \name Volume Computation
  //! @{

public:

  //! 3D Spherical kernel with exact representation of points at the boundary of a sphere.
  typedef CGAL::Exact_spherical_kernel_3                                       Exact_spherical_kernel_3;

  //! Precise computation of the surface and volume of a collection of balls.
  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Exact_spherical_kernel_3>         Union_of_balls_volume_3_SK_exact;

  //! 3D geometric kernel dealing with interval arithmetic.
  typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                    Interval_kernel;

  //! Algebraic kernel for a 3D spherical kernel dealing with interval arithmetic.
  typedef CGAL::Algebraic_kernel_for_spheres_2_3<typename Interval_kernel::FT> Interval_algebraic_kernel;

  //! 3D spherical kernelAlgebraic kernel for a 3D spherical kernel dealing with interval arithmetic.
  typedef CGAL::Spherical_kernel_3<Interval_kernel, Interval_algebraic_kernel> Interval_spherical_kernel;

  //! Approximated computation of the surface and volume of a collection of balls.
  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Interval_spherical_kernel>        Union_of_balls_volume_3_SK_inexact;
    
  //! @}
  //! \name Statistics
  //! @{

public:

  //! Computation of Betti numbers from the alpha-complex.
  typedef SBL::GT::T_Betti_numbers_3<Alpha_complex>                            Get_Betti_numbers;
    
  //! @}
  //! \name Output
  //! @{

public:

  //! Serialization of a vertex, without carrying of the base of the vertex.
  typedef SBL::GT::T_Weighted_alpha_complex_3_serialized_vertex<Alpha_complex> Serialized_vertex_base;

  //! Serialization of a vertex, with carrying of the base of the vertex (the particle).
  typedef SBL::GT::T_Triangulation_3_serialized_vertex_with_base
  <Alpha_complex,
   typename ParticleTraits::Particle_base,
   Serialized_vertex_base>                                                     Serialized_vertex;
    
  //! @}
  
};//end struct T_Space_filling_model_surface_volume_traits_for_PDB

//Implementation

//! \brief Construct the triangulation associated to an input molecular model.
template <class ParticleTraits, class ESBTLParticlesBuilder>
struct T_Space_filling_model_surface_volume_traits_for_PDB<ParticleTraits, ESBTLParticlesBuilder>::
  Construct_triangulation
{

  //! Functor filling the output triangulation T with the data loaded in the input file loader.
  void operator()(File_loader& file_loader, Triangulation& T)const
  { 
    ESBTLParticlesBuilder particles_builder;
    std::vector<typename ParticleTraits::Atom> particles_ESBTL;
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      particles_builder(file_loader.get_data()[i].
			get_or_create_model(file_loader.get_model_number()),
			std::back_inserter(particles_ESBTL));
    for(unsigned i = 0; i < particles_ESBTL.size(); i++)
      T.insert(particles_ESBTL[i], file_loader.get_radius_of_water_probe());
  }

};//end struct Construct_triangulation


#endif
