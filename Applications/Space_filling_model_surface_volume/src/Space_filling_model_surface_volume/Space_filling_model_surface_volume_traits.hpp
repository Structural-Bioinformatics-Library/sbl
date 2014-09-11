#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_

/**
\file Space_filling_model_surface_volume_traits.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_surface_volume_workflow.

   \author Frederic Cazals and Tom Dreyfus

 */

//Requirements for modules


#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#define _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#include <boost/serialization/split_free.hpp>
#endif

//List of classes
template <class FileLoader, class ParticleType, class AlphaComplex, class AlphaComplexInputBuilder>
struct T_Space_filling_model_surface_volume_traits;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits ,
   Traits class defining the types for computing the surface and the volume of an union of 3D balls.,

   \details It is designed such that the input of the application is a
   molecular structure loaded from a PDB file\, that is an ensemble of particles that can be atoms
   or pseudo-atoms\, as defined in \refPackage{ParticleTraits}. There are two template
   parameters.

   \tparam ParticleTraits Traits class defining a particle  (see \refPackage{ParticleTraits})

   \tparam AlphaComplexInputBuilder Functor creating atoms or pseudo-atoms for the PDB file loader  (see \refPackage{ParticleTraits})

 }
*/
template <class FileLoader, class ParticleType, class AlphaComplex, class AlphaComplexInputBuilder>
struct T_Space_filling_model_surface_volume_traits
{
     
  //File loader for particles files.
  typedef FileLoader                                                              File_loader;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef ParticleType                                                             Particle;

  typedef std::vector<Particle>                                                    Particles_container;

  typedef AlphaComplex                                                             Alpha_complex;

  typedef AlphaComplexInputBuilder                                                 Alpha_complex_input_builder;

  //Requirements of Union_of_balls_boundary_3_module
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>       Union_of_balls_boundary_3;

};//end traits class 

#endif
