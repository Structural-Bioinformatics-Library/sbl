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
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _KPAX_TRAITS_HPP_
#define _KPAX_TRAITS_HPP_

/**
\file Kpax_traits.hpp
\brief  Traits class for instantiating the workflow.

*/

//Requirements for modules

// #ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
// #include <SBL/CSB/Molecular_covalent_structure.hpp>
// #endif

/*

#include <SBL/IO/Conformation_loader.h>

#ifndef _SBL_PARTICLE_INFO_FOR_PROTEINS_HPP_
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATIONS_TRAITS_VECTOR_HPP_
#include <SBL/CSB/Conformation_traits_vector.hpp>
#endif

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_KPAX_HPP_
#include <SBL/CSB/Alignment_engine_structures_kpax.hpp>
#endif

#ifndef _CGAL_CARTESIAN_D_H
#include <CGAL/Cartesian_d.h>
#endif

#ifndef SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif
*/

// #ifndef _SBL_CSB_PROTEIN_REPRESENTATION_HPP_
// #include <SBL/CSB/Protein_representation.hpp>
// #endif

// #ifndef _SBL_CSB_POLYPEPTIDE_CHAIN_REPRESENTATION_HPP_
// #include <SBL/CSB/Polypeptide_chain_representation.hpp>
// #endif

// #ifndef _SBL_IO_PROTEIN_REPRESENTATION_LOADER_HPP_
// #include <SBL/IO/Protein_representation_loader.hpp>
// #endif

// #ifndef _SBL_CSB_KPAX_HPP_
// #include <SBL/CSB/Kpax.hpp>
// #endif

// #include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp> // HIAT
// #include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include <SBL/CSB/Protein_representations_instantiations.hpp>

#include <SBL/CSB/Alignment_engine_structures_kpax.hpp>
#include "Structure_for_kpax.hpp"

//List of classes
//template <class ParticleTraits> struct T_Kpax_traits;

template <class ParticleTraits=void> struct T_Kpax_traits
{
/*
  typedef ParticleTraits                                                                                             Particle_traits;
  typedef typename Particle_traits::Molecular_system                                                                 Molecular_system;
  typedef typename Molecular_system::Secondary_structure_element                                                     SSE;
  typedef typename Molecular_system::Model                                                                           Molecular_model;
  
  typedef typename Molecular_system::Residue                                                                         Residue;
  typedef typename Particle_traits::Particle_type                                                                    Atom;

  //Conformation to compute distances (lRMSD, etc...)
  typedef std::vector<double>                                                                                        Conformation;
  //Particle info from PDB / mmCIF formats
  typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                                                    Particle_info;
  //Covalent structure with pointers to Molecular_atom on each graph vertex
  typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                    Covalent_structure;
  typedef typename Covalent_structure::Particles_iterator                                                            Particles_iterator;
  typedef SBL::CSB::T_Polypeptide_chain_representation<Particle_traits, Covalent_structure, Conformation>            Polypeptide_chain;
  typedef SBL::CSB::T_Protein_representation<Polypeptide_chain>                                                      Protein_representation;
  typedef SBL::IO::T_Protein_representation_loader<Protein_representation>                                           Protein_loader;
*/

  // Protein and loader
  typedef SBL::CSB::Protein_representation_HIT                                                      Protein_representation;
  typedef SBL::CSB::Protein_loader_HIT                                                              Protein_loader;


  typedef typename Protein_representation::Conformation_type                                                 Conformation;
  typedef typename Protein_representation::Polypeptide_chain                                                 Polypeptide_chain;
  typedef typename Protein_representation::Molecular_system                                                  Molecular_system;
  typedef typename Molecular_system::Residue                                                                 Residue;

  // typedef SBL::IO::T_Protein_representation_loader<Protein_representation>                                   Protein_loader;


  typedef T_Structure_for_kpax_builder<Polypeptide_chain>                                                            Structure_builder;
  typedef T_Structure_for_kpax<Residue, typename Structure_builder::Canonized_segment>                               Structure;

//------------------------------------------ KPAX ------------------------------------------//

  typedef SBL::CSB::T_Alignment_engine_structures_kpax<Structure>                                                    Alignment_engine;
  typedef double                                                                                                     FT;
  typedef SBL::CSB::T_Least_RMSD_cartesian<CGAL::Cartesian_d<double>::Point_d>                                       Molecular_distance;


};//end Traits class


#endif
