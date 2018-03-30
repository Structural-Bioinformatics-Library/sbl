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
#ifndef _RIGID_BLOCKS_TRAITS_HPP_
#define _RIGID_BLOCKS_TRAITS_HPP_

/**
   \file Rigid_blocks_traits.hpp

   \brief  Traits class for instantiating the workflow T_Rigid_blocks_workflow.

*/

//Requirements for modules

#ifndef _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#define _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#include <boost/serialization/split_free.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _CGAL_CARTESIAN_D_H
#define _CGAL_CARTESIAN_D_H
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#endif

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_
#include <SBL/CSB/Alignment_engine_structures_apurva.hpp>
#endif

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_KPAX_HPP_
#include <SBL/CSB/Alignment_engine_structures_kpax.hpp>
#endif

#ifndef _SBL_CSB_DISULFIDE_BONDS_FINDER_HPP_
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
#endif

#ifndef _SBL_CSB_INCREMENTAL_RESIDUE_CONTACT_MAP_BUILDER_HPP_
#include <SBL/CSB/Incremental_residue_contact_map_builder.hpp>
#endif

#ifndef _SBL_CSB_RIGID_COMPONENTS_GRAPH_BUILDER_HPP_
#include <SBL/CSB/Rigid_components_graph_builder.hpp>
#endif

#ifndef _SBL_CSB_MOTIF_DISTANCE_COMPUTER_HPP_
#include <SBL/CSB/Motif_distance_computer.hpp>
#endif

#ifndef _SBL_CSB_CALPHA_RANK_COMPUTER_HPP_
#include <SBL/CSB/Calpha_rank_computer.hpp>
#endif

#ifndef _SBL_IO_ESBTL_RESIDUE_VIEW_HPP_
#include <SBL/IO/ESBTL_residue_view.hpp>
#endif

#ifndef _SBL_ITERATIVE_ALIGNER_HPP_
#include <SBL/CSB/Iterative_aligner.hpp>
#endif

#ifndef _SBL_CSB_BASIC_SEEDER_HPP_
#include <SBL/CSB/Basic_seeder.hpp>
#endif

#ifndef _SBL_CSB_KPAX_HPP_
#include <SBL/CSB/Kpax.hpp>
#endif

#ifndef _SBL_CSB_PROTEIN_REPRESENTATION_HPP_
#include <SBL/CSB/Protein_representation.hpp>
#endif

#ifndef _SBL_CSB_POLYPEPTIDE_CHAIN_REPRESENTATION_HPP_
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#endif

#ifndef _SBL_IO_PROTEIN_REPRESENTATION_LOADER_HPP_
#include <SBL/IO/Protein_representation_loader.hpp>
#endif

#ifndef _SBL_PARTICLE_INFO_FOR_PROTEINS_HPP_
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATIONS_TRAITS_VECTOR_HPP_
#include <SBL/Models/Conformation_traits_vector.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif

#ifndef _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_FROM_WEIGHTED_GRAPH_BUILDER_HPP_
#include <SBL/GT/Morse_Smale_Witten_chain_complex_from_weighted_graph_builder.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#define _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#include <boost/serialization/base_object.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_VECTOR_HPP_
#define _BOOST_SERIALIZATION_VECTOR_HPP_
#include <boost/serialization/vector.hpp>
#endif

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm>    // std::max
#endif

#include "residue_to_one_letter_code.hpp"

#include "Structure.hpp"

//List of classes
template <class AnnotationsLoader, class ParticleTraitsBase>
struct T_Rigid_blocks_traits;



/**
   \class T_Rigid_blocks_traits
   \brief Traits class for instantiating the workflow T_Rigid_blocks_workflow.,
   \details It is designed such that the workflow works when the input
   are two molecular structures loaded from PDB files\, that is an
   ensemble of particles that can be atoms or pseudo-atoms\, as
   defined in \sbl_ref_package{ParticleTraits}\. In order to do so\,
   we need to define:

   \li how to load the input data (\sbl_tparam{FileLoader})

   \li how to represent the input data (\sbl_tparam{ParticleTraitsBase})

   \li how to load annotations (atom radius and so forth) (\sbl_tparam{AnnotationsLoader})

   \li how to represent annotations (\sbl_tparam{AnnotationsType})

   \tparam FileLoader It follows the concept \sbl_ref_package{MolecularGeometryLoader} and it can be either SBL::Models::T_PDB_file_loader when the input is a PDB file\, or SBL::Models::T_Spheres_3_file_loader when the input is a file listing spheres.

   \tparam AnnotationLoaders It follows the concept \sbl_ref_package{ParticleAnnotator}.
*/
template <class AnnotationsLoader, class ParticleTraitsBase>
struct T_Rigid_blocks_traits
{

  typedef double                                                                                                     FT;

  //------------------------ Template parameter definitions ----------------------------------//

  //! Loader of annotations for the input particles.
  typedef AnnotationsLoader                                                                                          Annotations_loader;

  //! Same loader used as an annotator 
  // typedef AnnotationsLoader                                                                                          Annotator;

  typedef ParticleTraitsBase                                                                                         Particle_traits;

  
  //------------------ System definition -----------------------------------------------------//

  //XRT: ADD DOC
  typedef typename Particle_traits::Molecular_system                                                                 Molecular_system;

  //! Secondary structure element type.
  typedef typename Molecular_system::Secondary_structure_element                                                     SSE;
  
  //!XRT: ADD DOC
  typedef typename Molecular_system::Model                                                                           Molecular_model;

  //--------------------------Particle definitions -------------------------------------------//

  
  //! Representation of a residue 
  typedef typename Molecular_system::Residue                                                                         Residue;

  //! Representation of an atom
  typedef typename Particle_traits::Particle_type                                                                    Atom;

  //------------------------- Protein representation -------------------------------------//

  //Conformation to compute distances (lRMSD, etc...)
  typedef std::vector<double>                                                                                        Conformation;

  //Particle info with ESBTL (builds the hierchical information from the PDB)
  typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                                                    Particle_info;

  //Covalent structure with pointers to ESBTL atoms on each graph vertex
  typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                    Covalent_structure;

  typedef typename Covalent_structure::Particles_iterator                                                            Particles_iterator;

  typedef SBL::CSB::T_Polypeptide_chain_representation<Particle_traits, Covalent_structure, Conformation>            Polypeptide_chain;

  typedef SBL::CSB::T_Protein_representation<Polypeptide_chain>                                                      Protein_representation;

  typedef SBL::IO::T_Protein_representation_loader<Protein_representation>                                           File_loader;

  //! We use the lRMSD as our Molecular distance
  typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                                                             Molecular_distance;

  //! We use this to remove disulfide bonds from the analysis
  typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits>                                                        Disulfide_bonds_finder;

  typedef T_Structure_builder<Polypeptide_chain>                                                                     Structure_builder;

  typedef T_Alignment_residue<Residue>                                                                               Alignment_residue;

  typedef T_Structure<Residue>                                                                                       Structure;

  //The alignment engine for Apurva
  typedef SBL::CSB::T_Alignment_engine_structures_apurva<Structure>                                                  Alignment_engine;

  typedef SBL::CSB::T_Motif_distance_computer<Structure, Molecular_distance>                                         Motif_distance_computer;

  typedef SBL::CSB::T_Basic_seeder<Structure>                                                                        Basic_seeder;

  typedef SBL::CSB::T_Iterative_aligner<Structure,
                                        Basic_seeder,
                                        SBL::CSB::G_Score_computer>                                                  Iterative_aligner;

  typedef SBL::CSB::T_Alignment_engine_structures<Structure, Iterative_aligner>                                      Iterative_aligner_engine;

  //--------------------- Alpha complex (for ICM) --------------------------------------------//

  //! The so called Alpha complex
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                                              Alpha_complex;
  typedef typename Alpha_complex::Geom_traits                                                                        Gt;
  typedef typename Gt::Point_3                                                                                       Point_3;

  typedef typename SBL::CSB::T_Incremental_residue_contact_map_builder<Structure, Alpha_complex>                     Incremental_contact_map_builder;

  typedef typename SBL::CSB::T_Rigid_components_graph_builder<Structure>                                             Rigid_components_graph_builder;

  typedef typename Incremental_contact_map_builder::Rigid_components_graph                                           Incremental_contact_map; 

  typedef typename Rigid_components_graph_builder::Rigid_components_graph                                            Rigid_components_graph; 

  //! Get_weight functor used for the Morse theory based analyzer using Calpha ranks (incremental contact map)
  class Get_weight_for_ICM
  {
    //Types

    typedef Incremental_contact_map                                                                                  Graph;

    typedef boost::graph_traits<Graph>                                                                               Graph_traits;

    typedef typename Graph_traits::vertex_descriptor                                                                 Vertex;

    typedef typename boost::property_map<Graph, boost::vertex_name_t>::const_type                                    Vertex_weight_map;

  public:

    typedef typename boost::property_traits<Vertex_weight_map>::value_type                                           FT;

    typedef Vertex                                                                                                   value_type;

    inline FT get_vertex_weight(Vertex u, const Graph& G)const
    {

      return boost::get(boost::vertex_name, G, u);
    }

    inline FT operator()(Vertex u, const Graph& G)const
    {
      return get_vertex_weight(u, G);
    }
  };

  
  //! Get_weight functor used for the Morse theory based analyzer, when using the distance fusions (rigid components graph)
  class Get_weight_for_RCG
  {
    //Types
    typedef Rigid_components_graph                                                                                   Graph;

    typedef boost::graph_traits<Graph>                                                                               Graph_traits;

    typedef typename Graph_traits::vertex_descriptor                                                                 Vertex;
    typedef typename Graph_traits::edge_descriptor                                                                   Edge;

    typedef typename boost::property_map<Graph, boost::edge_weight_t>::const_type                                    Edge_weight_map;

  public:

    typedef typename boost::property_traits<Edge_weight_map>::value_type                                             FT;
    typedef Vertex                                                                                                   value_type;


    inline const FT& get_edge_weight(Edge e, const Graph& G)const
    {
      //get the edge weight property map
      Edge_weight_map ewm = boost::get(boost::edge_weight, G);
      return ewm(e);
    }

    inline FT get_vertex_weight(Vertex u, const Graph& G)const
    {
      assert(boost::out_degree(u, G) > 0);
      //get the edge weight property map
      Edge_weight_map ewm = boost::get(boost::edge_weight, G);

      FT min_height = 0;

      //for all adjacent edges, get the lowest edge weight
      for(typename Graph_traits::out_edge_iterator it = boost::out_edges(u, G).first;
          it != boost::out_edges(u, G).second;
          it++)
        if(it == boost::out_edges(u, G).first || ewm(*it) < min_height)
          min_height = ewm(*it);
      return min_height;
    }

    inline const FT& operator()(Edge e, const Graph& G)
    {
      return get_edge_weight(e, G);
    }

    inline FT operator()(Vertex u, const Graph& G)const
    {
      return get_vertex_weight(u, G);
    }
  };

  //! The Morse Smale Witten chain complex builder for the ICM
  typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder<Incremental_contact_map,
                                                                                         Get_weight_for_ICM> MSW_builder_for_ICM;

  //! The Morse Smale Witten chain complex builder for the RCG
  typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder<Rigid_components_graph,
                                                                                         Get_weight_for_RCG> MSW_builder_for_RCG;



  //! A generic structure used to save any computation that must be accessible by any module
  struct Shelf
  {
    string file_name_one;
    string file_name_two;
    string chain_one;
    string chain_two;
  };


  //================================================================================
  //  DAG
  //================================================================================

  //! A residue set. Basic building block for the Hasse diagram of the results
  struct Residue_set 
  {
    list<unsigned> indices;
    set<unsigned> residues;

    Residue_set(){};

    Residue_set(unsigned i, set<unsigned> res) : residues(res) {indices.push_back(i); }; 

    friend std::ostream& operator<<(std::ostream& out, const Residue_set& S)
    {
      typename list<unsigned>::const_iterator it = S.indices.begin();
      out << "(" << *it;
      it++;
      for(; it != S.indices.end(); it++)
        out << ", " << *it;
      out << ")";
      return out;
    }

    void push_back_indices(list<unsigned> added_indices)
    {
      for(typename std::list<unsigned>::iterator it = added_indices.begin();
          it != added_indices.end();
          it++)
        indices.push_back(*it);
    }
  };

  //! Partial order between sets represented by a functor.
  struct Is_included
  {
    bool operator()(const Residue_set& S_1, const Residue_set& S_2)const
    {
      return std::includes(S_2.residues.begin(), S_2.residues.end(), 
                           S_1.residues.begin(), S_1.residues.end());
    }
  };

  //! Representation of the DAG, and data structure for the output in DOT format.
  typedef SBL::CADS::T_Directed_acyclic_graph_with_layers<Residue_set>            DAG;
  
};//end Traits class 

#endif
