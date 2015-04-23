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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_TRAITS_HPP_

/**
\file Space_filling_model_coarse_graining_traits.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_coarse_graining_workflow.

   \author Frederic Cazals and Tom Dreyfus

*/

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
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

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

//List of classes
template <class MolecularGeometricModelLoader, class AnnotationsLoader, class ParticleType, class AlphaComplex, class AlphaComplexInputBuilder> 
struct T_Space_filling_model_coarse_graining_traits;


/**
   \sbl_add_package_main_class{Space_filling_model_coarse_graining,T_Space_filling_model_coarse_graining_traits,
   Traits class for instantiating the workflow T_Space_filling_model_coarse_graining_workflow.,
   
   \details It is designed such that the input of the application may
   be either a family of 3D balls loaded from a txt file\, or a
   molecular structure loaded from a PDB file. In the latter case\, a
   molecular structure is an ensemble of particles that can be atoms
   or pseudo-atoms\, as defined in \sbl_ref_package{ParticleTraits}. In
   addition\, if several set of particles are loaded\, it is possible
   to run the calculations over each input set of particles. For
   example\, this is particularly useful when one wants to run the
   workflow independently over the residues of an input molecule. We
   need to define:

   \li how to load the input data (\sbl_tparam{MolecularGeometricModelLoader})

   \li how to represent the input data (\sbl_tparam{ParticleType})

   \li how to represent the \sbl_eql{\alpha}-complex used for computing
   the volume (\sbl_tparam{AlphaComplex}).

   \li how to fill the input container of particles of the
   \sbl_eql{\alpha}-complex (\sbl_tparam{AlphaComplexInputBuilder}).

   \tparam MolecularGeometricModelLoader It follows the concept \sbl_ref_package{MolecularGeometricModelLoader} and it can be either SBL::Models::T_PDB_file_loader when the input is a PDB file\, or SBL::Models::T_Spheres_3_file_loader when the input is a file listing spheres.

   \tparam AnnotationLoaders It follows the concept \sbl_ref_package{ParticleAnnotator}.

   \tparam ParticleType It can be either the Particle_type type defined in the concept of \sbl_ref_package{ParticleTraits}\, or a pure geometric type such as the class <a href="http://doc.cgal.org/latest/Triangulation_2/classCGAL_1_1Weighted__point.html"> Weighted_point </a> from the <a href="http://www.cgal.org">CGAL</a> library.

   \tparam AlphaComplex It can be either the class SBL::CSB::T_Alpha_complex_of_molecular_model\, or one of the models following the concept <a href="http://doc.cgal.org/latest/Alpha_shapes_3/index.html">AlphaShape3</a> of the <a href="http://www.cgal.org">CGAL</a> library.
   
   \tparam AlphaComplexInputBuilder Functor building the input of the \sbl_eql{\alpha}-complex\, typically used when the input is a PDB file\, and one wants to use a coarse grained model derived from this PDB file; in particular\, it takes as input a file loader and a module of type SBL::Modules::T_Alpha_complex_of_molecular_model_module\, and fill the input container of particles of the module with the particles of the file loader.

 }
*/
template <class MolecularGeometricModelLoader, class AnnotationsLoader, class ParticleType, class AlphaComplex, class AlphaComplexInputBuilder> 
struct T_Space_filling_model_coarse_graining_traits
{

  //! Loader for the input particles.
  typedef MolecularGeometricModelLoader                                                               Molecular_geometric_model_loader;
     
  //! Loader of annotations for the input particles.
  typedef AnnotationsLoader                                                        Annotations_loader;

  //! Representation of a particle.
  typedef ParticleType                                                             Particle;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module::Particles_container
  typedef std::vector<Particle>                                                    Particles_container;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module::Alpha_complex
  typedef AlphaComplex                                                            Alpha_complex;

  //! Functor filling the container of input particles of the module SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef AlphaComplexInputBuilder                                               Alpha_complex_input_builder;

  //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>    Union_of_balls_boundary_3;
    
};//end struct T_Space_filling_model_coarse_graining_traits

#endif
