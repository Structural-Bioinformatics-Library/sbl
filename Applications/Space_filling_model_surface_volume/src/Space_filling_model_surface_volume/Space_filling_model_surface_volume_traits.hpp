// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Sébastien Loriot
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_

/**
\file Space_filling_model_surface_volume_traits.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_surface_volume_workflow.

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
template <class FileLoader, class AnnotationsLoader, class ParticleType, class AlphaComplex, class AlphaComplexInputBuilder>
struct T_Space_filling_model_surface_volume_traits;

/**
   \sbl_add_package_main_class{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits ,
   Traits class for instantiating the workflow T_Space_filling_model_surface_volume_workflow.,

   \details It is designed such that the workflow works when the input
   is a molecular structure loaded from a PDB file\, that is an
   ensemble of particles that can be atoms or pseudo-atoms\, as
   defined in \sbl_ref_package{ParticleTraits}\, or when the input is a
   collection of spheres loaded from a text file. In order to do so\,
   we need to define:

   \li how to load the input data (\sbl_tparam{FileLoader})

   \li how to represent the input data (\sbl_tparam{ParticleType})

   \li how to represent the \sbl_eql{\alpha}-complex used for computing
   the volume (\sbl_tparam{AlphaComplex}).

   \li how to fill the input container of particles of the
   \sbl_eql{\alpha}-complex (\sbl_tparam{AlphaComplexInputBuilder}).

   \tparam FileLoader It follows the concept \sbl_ref_package{FileLoader} and it can be either SBL::Models::T_PDB_file_loader when the input is a PDB file\, or SBL::Models::T_Spheres_3_file_loader when the input is a file listing spheres.

   \tparam AnnotationLoaders It follows the concept \sbl_ref_package{ParticleAnnotator}.

   \tparam ParticleType It can be either the Particle_base type defined in the concept of \sbl_ref_package{ParticleTraits}\, or a pure geometric type such as the class <a href="http://doc.cgal.org/latest/Triangulation_2/classCGAL_1_1Weighted__point.html"> Weighted_point </a> from the <a href="http://www.cgal.org">CGAL</a> library.

   \tparam AlphaComplex It can be either the class SBL::CSB::T_Alpha_complex_of_molecular_model\, or one of the models following the concept <a href="http://doc.cgal.org/latest/Alpha_shapes_3/index.html">AlphaShape3</a> of the <a href="http://www.cgal.org">CGAL</a> library.
   
   \tparam AlphaComplexInputBuilder Functor building the input of the \sbl_eql{\alpha}-complex\, typically used when the input is a PDB file\, and one wants to use a coarse grained model derived from this PDB file; in particular\, it takes as input a file loader and a module of type SBL::Modules::T_Alpha_complex_of_molecular_model_module\, and fill the input container of particles of the module with the particles of the file loader.

 }
*/
template <class FileLoader, class AnnotationsLoader, class ParticleType, class AlphaComplex, class AlphaComplexInputBuilder>
struct T_Space_filling_model_surface_volume_traits
{
     
  //! Loader for the input particles.
  typedef FileLoader                                                               File_loader;
     
  //! Loader of annotations for the input particles.
  typedef AnnotationsLoader                                                        Annotations_loader;

  //! Representation of a particle.
  typedef ParticleType                                                             Particle;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module::Particles_container
  typedef std::vector<Particle>                                                    Particles_container;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module::Alpha_complex
  typedef AlphaComplex                                                             Alpha_complex;

  //! Functor filling the container of input particles of the module SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef AlphaComplexInputBuilder                                                 Alpha_complex_input_builder;

  //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>       Union_of_balls_boundary_3;

};//end Traits class 

#endif
