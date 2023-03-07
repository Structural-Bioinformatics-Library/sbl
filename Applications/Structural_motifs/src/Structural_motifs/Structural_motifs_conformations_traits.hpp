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
#ifndef _STRUCTURAL_MOTIFS_CONFORMATIONS_TRAITS_HPP_
#define _STRUCTURAL_MOTIFS_CONFORMATIONS_TRAITS_HPP_

/**
   \file Structural_motifs_conformations_traits.hpp

   \brief  Traits class for instantiating the workflow T_Structural_motifs_conformations_workflow.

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

#ifndef _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#endif

#ifndef _SBL_CSB_DISULFIDE_BONDS_FINDER_HPP_
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
#endif

#ifndef _SBL_IO_ESBTL_RESIDUE_VIEW_HPP_
#include <SBL/IO/ESBTL_residue_view.hpp>
#endif

#ifndef _SBL_CSB_RMSD_COMB_EDGE_WEIGHTED_HPP_
#include <SBL/CSB/RMSD_comb_edge_weighted.hpp>
#endif

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_IDENTITY_HPP_
#include <SBL/CSB/Alignment_engine_structures_identity.hpp>
#endif

#ifndef _SBL_CSB_ITERATIVE_ALIGNER_INSTANTIATIONS_HPP_
#include <SBL/CSB/Iterative_aligner_instantiations.hpp>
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
#include <SBL/Models/Conformation_traits_point_d.hpp>
//#include <SBL/Models/Conformation_traits_vector.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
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

#ifndef _SBL_CSB_FILTRATION_GRAPH_SFD_HPP_
#include "Filtration_graph_SFD.hpp"
#endif

#ifndef _SBL_CSB_FILTRATION_GRAPH_CD_HPP_
#include "Filtration_graph_CD.hpp"
#endif

#include "residue_to_one_letter_code.hpp"

#include "Structure.hpp"

//List of classes
template <class AnnotationsLoader, class ParticleTraitsBase>
struct T_Structural_motifs_conformations_traits;



/**
   \sbl_add_package_main_class{Structural_motifs, T_Structural_motifs_traits ,
   Traits class for instantiating the workflow T_Structural_motifs_workflow.,

   \details It is designed such that the workflow works when the input
   are two molecular structures loaded from PDB files\, that is an
   ensemble of particles that can be atoms or pseudo-atoms\, as
   defined in \sbl_ref_package{ParticleTraits}\. In order to do so\,
   we need to define:

   \li how to load the input data (\sbl_tparam{FileLoader})

   \li how to represent the input data (\sbl_tparam{ParticleTraitsBase})

   \li how to load annotations (atom radius and so forth) (\sbl_tparam{AnnotationsLoader})

   \li how to represent annotations (\sbl_tparam{AnnotationsType})

   \tparam FileLoader It follows the concept \sbl_ref_package{FileLoader} and it can be either SBL::Models::T_PDB_file_loader when the input is a PDB file\, or SBL::Models::T_Spheres_3_file_loader when the input is a file listing spheres.

   \tparam AnnotationLoaders It follows the concept \sbl_ref_package{ParticleAnnotator}.

   }
*/
template <class AnnotationsLoader, class ParticleTraitsBase>
struct T_Structural_motifs_conformations_traits
{

  typedef double                                                                                                     FT;

  //------------------------ Template parameter definitions ----------------------------------//

  //! \typedef Annotations_loader
  //! \brief Loader of annotations for the input particles.
  typedef AnnotationsLoader                                                                                          Annotations_loader;

  // //! Same loader used as an annotator 
  // typedef AnnotationsLoader                                                              Annotator;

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


  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module::Particles_container
  // typedef std::vector<Residue*>                                                          Residues_container;

  //XRT: PROBABLY DON'T NEED THIS ANYMORE!
  //! A CGAL Point_d, used for molecular distances
  // typedef CGAL::Cartesian_d<double>::Point_d                                             Point_d;

  // //! We call a Point_d a conformation, used for computing the lRMSD.
  // typedef Point_d                                                                        Conformation;

  //Conformation to compute distances (lRMSD, etc...)
  typedef CGAL::Cartesian_d<double> K;
  typedef K::Point_d                              Conformation;
  //  typedef std::vector<double>                                                                                        Conformation;

  //Particle info with ESBTL (builds the hierchical information from the PDB)
  typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                                                    Particle_info;

  //Covalent structure with pointers to ESBTL atoms on each graph vertex
  typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                    Covalent_structure;

  typedef typename Covalent_structure::Particles_iterator                                                            Particles_iterator;

  typedef SBL::CSB::T_Polypeptide_chain_representation<Particle_traits, Covalent_structure, Conformation>            Polypeptide_chain;

  typedef SBL::CSB::T_Protein_representation<Polypeptide_chain>                                                      Protein_representation;

  //! Loading a protein from a PDB file
  typedef SBL::IO::T_Protein_representation_loader<Protein_representation>                                           File_loader;

  //! We use the lRMSD as our Molecular distance
  typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                                                             Molecular_distance;

  //! We use this to remove disulfide bonds from the analysis
  typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits>                                                        Disulfide_bonds_finder;
  
  typedef T_Alignment_residue<Residue>                                                                               Alignment_residue;

  typedef T_Structure<Residue>                                                                                       Structure;

  typedef T_Structure_builder<Polypeptide_chain>                                                                     Structure_builder;

  typedef SBL::CSB::T_Alignment_engine_structures_identity<Structure>
  Alignment_engine;

  typedef SBL::CSB::T_RMSD_comb_edge_weighted<Structure, Molecular_distance>                                         RMSD_comb_edge_weighted;

  typedef SBL::CSB::T_Identity_alignment_iterative<Structure>                                                        Iterative_aligner;

  typedef SBL::CSB::T_Alignment_engine_structures<Structure, Iterative_aligner>                                      Iterative_aligner_engine;
  
  //--------------------- Alpha complex (for ICM) --------------------------------------------//
  
  //! The so called Alpha complex
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                                              Alpha_complex;
  typedef typename Alpha_complex::Geom_traits                                                                        Gt;
  typedef typename Gt::Point_3                                                                                       Point_3;

  typedef typename SBL::CSB::T_Filtration_graph_SFD<Structure, Alpha_complex>                                        Filtration_graph_builder_SFD;

  typedef typename SBL::CSB::T_Filtration_graph_CD<Structure>                                                        Filtration_graph_builder_CD;

  typedef typename Filtration_graph_builder_SFD::Filtration_graph                                                    Filtration_graph_SFD;

  typedef typename Filtration_graph_builder_CD::Filtration_graph                                                     Filtration_graph_CD;

  //! Get_weight functor used for the Morse theory based analyzer using Calpha ranks (incremental contact map)
  class Get_weight_for_SFD
  {
    //Types

    typedef Filtration_graph_SFD                                                                                     Graph;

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
  class Get_weight_for_CD
  {
    //Types
    typedef Filtration_graph_CD                                                                                      Graph;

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

  // Property for the vertices of the graph
  struct Vertex_property
  {
    //In this case, a cluster is molecular structure
    Structure structure;

    //index of the cluster (in the given clustering)
    unsigned cluster_index;
    
    //index of the meta cluster
    int meta_index;

    //part of the graph which this vertex belongs to
    unsigned part;
  };

  // The weights correspond to the size of the cluster intersections (in this case the identical residues in each structure)
  typedef boost::property<boost::edge_weight_t, int>                                                                  Edge_weight_property;

  //Weighted graph of intersections for the D-family matching 
  typedef boost::adjacency_list<boost::vecS, 
                                boost::vecS, 
                                boost::undirectedS,
                                Vertex_property,
                                Edge_weight_property>                                                                 Intersection_graph;

  typedef typename boost::graph_traits<Intersection_graph>::vertex_descriptor                                         Intersection_graph_vertex;

  typedef typename boost::graph_traits<Intersection_graph>::edge_descriptor                                           Intersection_graph_edge;

  typedef typename boost::property_map<Intersection_graph, boost::edge_weight_t>::type                                Intersection_edge_weight_map;

  // Writer for the intersection graph (for the .dot output)
  //Vertices in a meta cluster are red
  class Cluster_writer
  {
    
  private:
    Intersection_graph m_g;

  public:
    Cluster_writer(Intersection_graph g) : m_g(g) {}
    
    template <class Vertex>
    void operator()(std::ostream& out, const Vertex& v) const
    {
      int meta_index = m_g[v].meta_index;
      unsigned rank =  m_g[v].part;
      unsigned cluster_index = m_g[v].cluster_index;
      if(meta_index != -1) 
        out << "[color=\"red\", label=\"" << cluster_index + 1  << "\", rank= " << rank << "]";
      else
        out << "[label=\"" << cluster_index << "\"]";	
    }
    
  };
  //end Cluster_writer

  // Writer for the intersection graph (for the.dot output)
  // Edges which connect members of a meta cluster are red
  class Edge_weight_writer
  {

  private:
    Intersection_edge_weight_map m_ewm;
    Intersection_graph m_g;

  public:
    Edge_weight_writer(Intersection_graph g) : m_g(g) {m_ewm = boost::get(boost::edge_weight, g); }

    template <class Edge>
    void operator()(std::ostream& out, const Edge& e) const
    {
      Intersection_graph_vertex u = boost::source(e, m_g);
      Intersection_graph_vertex v = boost::target(e, m_g);
      if((m_g[u].meta_index == m_g[v].meta_index) & (m_g[u].meta_index != -1))
	out << "[color = \"red\", label=\"" << m_ewm(e) << "\"]";
      else
	out << "[label=\"" << m_ewm(e) << "\"]";
    };
    
  };

  // //! A generic structure used to save any computation that must be accessible by any module
  struct Shelf
  {
    std::string file_name_one;
    std::string file_name_two;
    std::string chain_one;
    std::string chain_two;
  };


    
  //================================================================================
  //  DAG
  //================================================================================

  //! A residue set. Basic building block for the Hasse diagram of the results
  struct Residue_set 
  {  
    std::list<unsigned> motif_indices; // indices of the motifs, in case it was discovered several times
    std::set<unsigned> residues; // residues in this motif    
    
    Residue_set(){};
    
    Residue_set(unsigned i, std::set<unsigned> res) : residues(res) {motif_indices.push_back(i); }; 
    
    friend std::ostream& operator<<(std::ostream& out, const Residue_set& S)
    {
      typename std::list<unsigned>::const_iterator it = S.motif_indices.begin();
      out << "(" << *it;
      it++;
      for(; it != S.motif_indices.end(); it++)
        out << ", " << *it;
      out << ")";
      return out;
    }

    void push_back_indices(std::list<unsigned> added_motif_indices)
    {
      for(typename std::list<unsigned>::iterator it = added_motif_indices.begin();
          it != added_motif_indices.end();
          it++)
        motif_indices.push_back(*it);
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
