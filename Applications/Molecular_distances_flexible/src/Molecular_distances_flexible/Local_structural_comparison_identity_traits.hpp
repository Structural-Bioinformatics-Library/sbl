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
//                 Romain Tetley <romain.tetley@inria.fr>
//
//
#ifndef _LOCAL_STRUCTURAL_COMPARISON_IDENTITY_TRAITS_HPP_
#define _LOCAL_STRUCTURAL_COMPARISON_IDENTITY_TRAITS_HPP_

/**
   \file Local_structural_comparison_identity_traits.hpp

   \brief  Traits class for instantiating the workflow.

*/

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/timer/progress_display.hpp>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include<iostream>
#endif

#ifndef _MODELS_DOMAIN_LABEL_TRAITS_HPP_
#define _MODELS_DOMAIN_LABEL_TRAITS_HPP_
#include <SBL/Models/Domain_label_traits.hpp>
#endif

#ifndef _SBL_IO_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/IO/Primitive_labels_loader.hpp>
#endif

#ifndef SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_IDENTITY_HPP_
#define SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_IDENTITY_HPP_
#include <SBL/CSB/Alignment_engine_structures_identity.hpp>
#endif

// #include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
// #include <SBL/CSB/Particle_info_for_proteins.hpp>

// /*
// #include <SBL/CSB/Molecular_covalent_structure.hpp>
// #include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
// */
// // The biomols builder, which handles both proteins and NA
// // The loader parameterized by the builder
// #include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
// #include <SBL/IO/Molecular_covalent_structure_loader.hpp>


// #include <SBL/IO/Protein_representation_loader.hpp>
// #include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
// #include <SBL/CSB/Polypeptide_chain_representation.hpp>
// #include <SBL/CSB/Protein_representation.hpp>
// #include <SBL/CSB/Conformation_traits_vector.hpp>

//Use Apurva structure for the identity comparison, since it is the
//simplest one and we do not want to duplicate the code.
#include <SBL/CSB/Protein_representations_instantiations.hpp>
#include <SBL/CSB/Alignment_engine_structures_identity.hpp>
#include "Structure_for_apurva.hpp"

//List of classes
//template <class ParticleTraits> struct T_Local_structural_comparison_identity_traits;

template <class ParticleTraits=void> struct T_Local_structural_comparison_identity_traits
{
  // typedef ParticleTraits                                                                                     Particle_traits;
  // typedef typename Particle_traits::Molecular_system                                                         Molecular_system;
  // typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                                            Particle_info;
  // typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                                    Particle_info_traits;
  // typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                            Covalent_structure;
  // typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                  Covalent_structure_builder;
  // typedef std::vector<double>                                                                                Conformation;
  // typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;
  // typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation>                               Protein_representation;
  // typedef SBL::IO::T_Protein_representation_loader  <Protein_representation>                                 Protein_loader;
  
  // Protein and loader
  typedef SBL::CSB::Protein_representation_HIT                                                               Protein_representation;
  // typedef SBL::IO::T_Protein_representation_loader<Protein_representation>                                Protein_loader;
   typedef SBL::CSB::Protein_loader_HIT                                                                      Protein_loader;
  
  typedef typename Protein_representation::Conformation_type                                                 Conformation;
  typedef typename Protein_representation::Polypeptide_chain                                                 Polypeptide_chain;
  typedef typename Protein_representation::Molecular_system                                                  Molecular_system;
  

  
  // Misc
  typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                                                     Molecular_distance;
  typedef SBL::Models::Domain_label_traits                                                                   Label_traits;
  typedef typename Molecular_system::Residue                                                                 Residue;
  typedef typename Molecular_system::Model                                                                   Molecular_model;
  typedef T_Structure_builder<Polypeptide_chain>                                                             Structure_builder;
  typedef T_Structure<Residue>                                                                               Structure;

  //The alignment engine! Builds structural alignments using identity alignment (by default)
  typedef SBL::CSB::T_Alignment_engine_structures_identity<Structure>                                        Alignment_engine;
  typedef SBL::IO::T_Primitive_labels_loader<Label_traits>                                                   Labels_loader;

};//end struct T_Local_structural_comparison_identity_traits;

#endif
