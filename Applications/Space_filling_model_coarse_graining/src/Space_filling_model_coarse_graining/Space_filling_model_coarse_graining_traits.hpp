#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_TRAITS_HPP_

/**
\file Space_filling_model_coarse_graining_traits.hpp

   \brief  Traits class defining the types for computing the inner, outer and interpolated covers of an union of 3D balls.

   \author Tom Dreyfus

 */
#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

//Outer cover

// //Mandatory to put this header here for compiling using both CGAL
// //mesher and boost dijkstra shortest path
// #ifndef _SBL_GT_UNION_OF_BALLS_EPSILON_SAMPLER_3_HPP_
// #include <SBL/GT/Union_of_balls_epsilon_sampler_3.hpp>
// #endif

// #ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_OUTER_COVER_HPP_
// #include "Space_filling_model_coarse_graining_outer_cover.hpp"
// #endif

// #ifndef _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
// #define _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
// #include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
// #endif

// #ifndef _CGAL_SPHERICAL_KERNEL_3_H_
// #define _CGAL_SPHERICAL_KERNEL_3_H_
// #include <CGAL/Spherical_kernel_3.h>
// #endif

// #ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
// #include <SBL/GT/Union_of_balls_volume_3.hpp>
// #endif

// //Interpolated cover

// #ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_INTERPOLATED_COVER_HPP_
// #include "Space_filling_model_coarse_graining_interpolated_cover.hpp"
// #endif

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

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

//List of classes
template <class ParticlesContainer, class AlphaComplex, class FileLoader, class AlphaComplexInputBuilder> 
class T_Space_filling_model_coarse_graining_traits;


/**
   \addPackageComponent{Space_filling_model_coarse_graining, T_Space_filling_model_coarse_graining_traits ,
   Traits class defining the types for computing the inner\, outer and interpolated covers of an union of 3D balls.,
   
   It is designed such that the input of the application may
   be either a family of 3D balls loaded from a txt file\, or a
   molecular structure loaded from a PDB file. In the latter case\, a
   molecular structure is an ensemble of particles that can be atoms
   or pseudo-atoms\, as defined in \refPackage{ParticleTraits}. The
   dependency to the input format is reduced to the three template
   parameters.
   \tparam AlphaComplex 3D weighted alpha-complex of the input balls /
   particles (see \refPackage{Alpha_complex_of_molecular_model}).

   \tparam FileLoader Loader for PDB files or txt files listing 3D
   balls (see \refPackage{FileLoader}). THe two models that are
   proposed are SBL::Models::T_PDB_file_loader and SBL::Models::T_Spheres_3_file_loader.

   \tparam TriangulationBuilder Algorithm building a triangulation
   with the 3D balls / particles loaded by the file loader. It
   requires a functor with three arguments: the file loader containing
   the loaded data\, the index of the system containing the data\, and the output triangulation to fill. 
 }
*/
template <class ParticlesContainer, class AlphaComplex, class FileLoader, class AlphaComplexInputBuilder> 
class T_Space_filling_model_coarse_graining_traits
{

  //Types

public:

  typedef T_Space_filling_model_coarse_graining_traits<ParticlesContainer, AlphaComplex, FileLoader, AlphaComplexInputBuilder>  Self;

  typedef ParticlesContainer                                                                                                    Particles_container;

  typedef AlphaComplex                                                                                                          Alpha_complex;

  typedef FileLoader                                                                                                            File_loader;

  typedef AlphaComplexInputBuilder                                                                                              Alpha_complex_input_builder;

  //Requirements of Union_of_balls_boundary_3_module
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>                                                    Union_of_balls_boundary_3;
    

};//end class T_Space_filling_model_coarse_graining_traits

#endif
