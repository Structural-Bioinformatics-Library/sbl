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

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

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
template <class ParticleTraits, class MolecularGeometryLoader, class ParticleAnnotator, class ParticlesBuilder> 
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

   \li how to load the input data (\sbl_tparam{MolecularGeometryLoader})

   \li how to represent the input data (\sbl_tparam{ParticleType})

   \li how to represent the \sbl_eql{\alpha}-complex used for computing
   the volume (\sbl_tparam{AlphaComplex}).

   \li how to fill the input container of particles of the
   \sbl_eql{\alpha}-complex (\sbl_tparam{AlphaComplexInputBuilder}).

   \tparam ParticleTraits It is a model of the concept \sbl_ref_package{ParticleTraits}.

   \tparam MolecularGeometryLoader It follows the concept \sbl_ref_package{MolecularGeometryLoader} and it can be either SBL::Models::T_PDB_file_loader when the input is a PDB file\, or SBL::Models::T_Spheres_3_file_loader when the input is a file listing spheres.

   \tparam ParticleAnnotator follows the concept \sbl_ref_package{ParticleAnnotator}.

   \tparam ParticlesBuilder Functor building the input particles.

 }
*/
template <class ParticleTraits, class MolecularGeometryLoader, class ParticleAnnotator, class ParticlesBuilder> 
struct T_Space_filling_model_coarse_graining_traits
{

  typedef ParticleTraits                                                           Particle_traits;

  //! Representation of a particle.
  typedef typename ParticleTraits::Particle_type                                   Particle_type;

  //! Loader for the input particles.
  typedef MolecularGeometryLoader                                            Molecular_geometry_loader;
     
  //! Loader of annotations for the input particles.
  typedef ParticleAnnotator                                                        Particle_annotator;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module::Particles_container
  typedef std::vector<Particle_type>                                               Particles_container;

  //! \copydoc SBL::CSB::T_Alpha_complex_of_molecular_model
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>            Alpha_complex;

  //! Functor filling the container of input particles
  typedef ParticlesBuilder                                                         Particles_builder;

  //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>       Union_of_balls_boundary_3;
    
};//end struct T_Space_filling_model_coarse_graining_traits

#endif
