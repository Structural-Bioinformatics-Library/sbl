#ifndef _VORLUME_TRAITS_FOR_PDB_HPP_
#define _VORLUME_TRAITS_FOR_PDB_HPP_

/**
\file Vorlume_traits_for_PDB.hpp

\brief Instantiations of the types in ABS-core with types in ABS-models for Vorlume.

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

#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
#endif

//Statistics

#ifndef _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP_
#include <SBL/GT/Weighted_alpha_complex_extension_3.hpp>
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

//Output

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_SERIALIZED_HPP_
#include <SBL/GT/IO/Weighted_alpha_complex_3_serialized.hpp>
#endif

//List of classes
template <class ParticleTraitsBase, 
	  class ESBTLParticlesBuilder,
	  class SphericalKernel>          struct T_Vorlume_traits_for_PDB;

/**
\struct T_Vorlume_traits_for_PDB

\brief Instantiations of the types in ABS-core with types in ABS-models for Vorlume.

*/
template <class ParticleTraits, class ESBTLParticlesBuilder, class SphericalKernel>
struct T_Vorlume_traits_for_PDB
{

public:

  typedef T_Vorlume_traits_for_PDB<ParticleTraits,
			   ESBTLParticlesBuilder, SphericalKernel>   Self;

  //Particles Definitions

public:

  typedef ParticleTraits                                             Particle_traits;

  typedef SphericalKernel                                            Spherical_kernel;

  //ESBTL Definitions

public:

  //take a ESBTL model as input, and fill a container of Particle_value_type
  typedef ESBTLParticlesBuilder                                      ESBTL_particles_builder;

  typedef typename Particle_traits::Molecular_system                 Molecular_system;

  typedef typename Particle_traits::Geometric_kernel                 Input_kernel;

  typedef SBL::Models::T_PDB_file_loader<Molecular_system>           File_loader;

  //Molecular Model definition

public:

  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits>                                                 Alpha_complex;

  typedef typename Alpha_complex::Triangulation_of_molecular_model  Triangulation;

  struct Construct_triangulation
  {
    void operator()(File_loader& file_loader, Triangulation& T)const
    { 
      ESBTL_particles_builder particles_builder;
      std::vector<typename Particle_traits::Atom> particles_ESBTL;
      for(unsigned i = 0; i < file_loader.get_data().size(); i++)
	particles_builder(file_loader.get_data()[i].
			  get_or_create_model(file_loader.get_model_number()),
			  std::back_inserter(particles_ESBTL));
      for(unsigned i = 0; i < particles_ESBTL.size(); i++)
	T.insert(particles_ESBTL[i], file_loader.get_radius_of_water_probe());
    }
  };

  //Volume definitions

public:


  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					Spherical_kernel>           Union_of_balls_volume_3;

  //Statistics definitions

public:

  typedef SBL::GT::T_Weighted_alpha_complex_extension_3<Alpha_complex>   Alpha_complex_extension;

  typedef typename Alpha_complex_extension::
  template T_Get_Betti_numbers<>                                    Get_Betti_numbers;

  //Serialization

public:

  typedef SBL::GT::T_Weighted_alpha_complex_3_serialized_vertex<Alpha_complex> Serialized_vertex_base;

  typedef SBL::GT::T_Triangulation_3_serialized_vertex_with_base
  <Alpha_complex,
   typename ParticleTraits::Particle_base,
   Serialized_vertex_base>                                                Serialized_vertex;
  
};//end struct T_Vorlume_traits_for_PDB

#endif
