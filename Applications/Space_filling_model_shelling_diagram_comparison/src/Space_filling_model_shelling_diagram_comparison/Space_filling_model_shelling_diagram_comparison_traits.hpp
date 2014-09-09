#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_TRAITS_HPP_

/**
   \file Space_filling_model_shelling_diagram_comparison_traits.hpp

   \brief Traits class defining the types for comparing the shelling diagrams of two binding patches.

   \author Tom Dreyfus

 */


//Loader

//Shelling Diagram

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

#ifndef _SBL_MODELS_ARCHIVE_FILE_LOADER_HPP_
#include <SBL/Models/Archive_file_loader.hpp>
#endif

//Forest Edit Distance



#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

//List of classes
template <class ParticleTraits> struct T_Space_filling_model_shelling_diagram_comparison_traits;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_comparison, T_Space_filling_model_shelling_diagram_comparison_traits,
   Traits class defining the types for comparing the shelling diagrams of two binding patches.,

   \details The only input being the shelling diagrams\, this class is
   designed such that any shelling diagram whose cells are particles
   can be used. The definition of the particle used in the shelling
   diagrams as to be defined in the ParticleTraits class.

   \tparam ParticleTraits Traits class defining the base
   representation of a particle (see \refPackage{ParticleTraits}).
 }
*/
template <class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits
{

  //Types

public:

  typedef T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>  Self;

  //! \name Atom Shelling Forest
  //! @{

public:

  typedef ParticleTraits                                            Particle_traits;

  //! Representation of a particle of the molecular structure (see \refPackage{ParticleTraits}).
  typedef typename ParticleTraits::Particle_base                    Particle;

  //! Representation of the shelling diagram of a binding patch (see \refPackage{Cell_complex_shelling_diagram}).
  typedef SBL::CADS::T_Cell_complex_shelling_diagram<Particle>      Atom_shelling_forest;
     
  //File loader for Atom Shelling Forests.
  typedef SBL::Models::T_Archive_file_loader
  <boost::archive::xml_iarchive,  Atom_shelling_forest>             File_loader;

  //! @}
  
};//end struct T_Space_filling_model_shelling_diagram_comparison_traits



#endif
