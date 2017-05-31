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

#ifndef SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#define SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_ 
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif

#ifndef SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#define SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#define SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#endif

#ifndef SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_
#define SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_
#include <SBL/CSB/Alignment_engine_structures_apurva.hpp>
#endif

#ifndef SBL_CSB_DISULFIDE_BONDS_FINDER_HPP_
#define SBL_CSB_DISULFIDE_BONDS_FINDER_HPP_
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
#endif

#ifndef SBL_CSB_INCREMENTAL_RESIDUE_CONTACT_MAP_HPP_
#define SBL_CSB_INCREMENTAL_RESIDUE_CONTACT_MAP_HPP_
#include <SBL/CSB/Incremental_residue_contact_map.hpp>
#endif

#ifndef SBL_IO_ESBTL_RESIDUE_VIEW_HPP_
#define SBL_IO_ESBTL_RESIDUE_VIEW_HPP_
#include <SBL/IO/ESBTL_residue_view.hpp>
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
template <class FileLoader, class AnnotationsLoader, class ParticleTraitsBase, class AnnotationsType>
struct T_Rigid_blocks_traits;



/**
   \addPackageComponent{Rigid_blocks, T_Rigid_blocks_traits ,
   Traits class for instantiating the workflow T_Rigid_blocks_workflow.,

   \details It is designed such that the workflow works when the input
   are two molecular structures loaded from PDB files\, that is an
   ensemble of particles that can be atoms or pseudo-atoms\, as
   defined in \refPackage{ParticleTraits}\. In order to do so\,
   we need to define:

   \li how to load the input data (\TParam{FileLoader})

   \li how to represent the input data (\TParam{ParticleTraitsBase})

   \li how to load annotations (atom radius and so forth) (\TParam{AnnotationsLoader})

   \li how to represent annotations (\TParam{AnnotationsType})

   \tparam FileLoader It follows the concept \refPackage{FileLoader} and it can be either SBL::Models::T_PDB_file_loader when the input is a PDB file\, or SBL::Models::T_Spheres_3_file_loader when the input is a file listing spheres.

   \tparam AnnotationLoaders It follows the concept \refPackage{ParticleAnnotator}.

   }
*/
template <class FileLoader, class AnnotationsLoader, class ParticleTraitsBase, class AnnotationsType>
struct T_Rigid_blocks_traits
{

  typedef double                                                                FT;

  //------------------------ Template parameter definitions ----------------------------------//
  
  //! Loader for the input particles.
  typedef FileLoader                                                            File_loader;
     
  //! Loader of annotations for the input particles.
  typedef AnnotationsLoader                                                     Annotations_loader;

  //! Same loader used as an annotator 
  typedef AnnotationsLoader                                                     Annotator;


  // //XRT: Discuss this with Tom. Probably deprecated or useless
  // typedef AnnotationsType                                                       Annotations;

  typedef ParticleTraitsBase                                                    Particle_traits;

  
  //------------------ System definition -----------------------------------------------------//

  //XRT: ADD DOC
  typedef typename Particle_traits::Molecular_system                            Molecular_system;    

  //! Secondary structure element type.
  typedef typename Molecular_system::Secondary_structure_element                SSE;
  
  //!XRT: ADD DOC
  typedef typename Molecular_system::Model                                      Molecular_model;

  //--------------------------Particle definitions -------------------------------------------//

  
  //! Representation of a residue 
  typedef typename Molecular_system::Residue                                    Residue;

  //! Representation of an atom
  typedef typename Particle_traits::Particle_type                               Atom;


  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module::Particles_container
  typedef std::vector<Residue*>                                                 Residues_container;



  //XRT: PROBABLY DON'T NEED THIS ANYMORE!
  //! A CGAL Point_d, used for molecular distances
  typedef CGAL::Cartesian_d<double>::Point_d                                    Point_d;

  //! We call a Point_d a conformation, used for computing the lRMSD.
  typedef Point_d                                                               Conformation;

  //! We use the lRMSD as our Molecular distance
  typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                        Molecular_distance;

  //! We use this to remove disulfide bonds from the analysis
  typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits>                   Disulfide_bonds_finder;
  
  typedef T_Alignment_residue<Residue>                                          Alignment_residue;

  typedef T_Structure<Residue>                                                  Structure;

  //The alignment engine! Builds structural alignments using Apurva
  typedef SBL::CSB::T_Alignment_engine_structures_apurva<Structure>             Alignment_engine;
  
  //--------------------- Alpha complex (for ICM) --------------------------------------------//
  
  //! The so called Alpha complex
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>         Alpha_complex;
  typedef typename Alpha_complex::Geom_traits                                   Gt;
  typedef typename Gt::Bare_point                                               Point_3;

  typedef typename SBL::CSB::T_Incremental_residue_contact_map<Structure, Alpha_complex> Incremental_residue_contact_map;
  
  typedef typename Incremental_residue_contact_map::Contact_history_map         Graph; 
  // // Vertex property for the graph used to represent the contact history map
  // typedef boost::property<boost::vertex_name_t, double, Alignment_residue>      Vertex_property;

  // //! Graph used to represent the contact history map
  // typedef boost::adjacency_list<boost::vecS, 
  //                               boost::vecS, 
  //                               boost::undirectedS, 
  //                               Vertex_property>                                Graph;


  //! Get_weight functor used for the Morse theory based analyzer
  class Get_weight
  {
    
    //Types
    
    typedef boost::graph_traits<Graph>                                          Graph_traits;
    
    typedef typename Graph_traits::vertex_descriptor                            Vertex;
    
  public:

    typedef Vertex                                                              value_type;

    typedef double                                                              FT;

    inline FT get_vertex_weight(Vertex u, const Graph& G)const
    {
      return boost::get(boost::vertex_name, G, u);
    }
    
    inline FT operator()(Vertex u, const Graph& G)const
    {
      return get_vertex_weight(u, G);
    }
  };

  // //! A generic structure used to save any computation that must be accessible by any module
  struct Shelf
  {
    double ref_lrmsd;

    Shelf(){};

    Shelf(double lrmsd) : ref_lrmsd(lrmsd) {};
    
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


// template <class  FileLoader, class AnnotationsLoader, class ParticleTraitsBase, class AnnotationsType>
// bool
// struct T_Rigid_blocks_traits<FileLoader, AnnotationsLoader, ParticleTraitsBase, AnnotationsType>::
// Alignment_residue::s_use_score = false;

#endif
