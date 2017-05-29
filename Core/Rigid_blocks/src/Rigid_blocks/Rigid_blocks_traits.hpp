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

#include <SBL/IO/ESBTL_residue_view.hpp>

#include <boost/serialization/base_object.hpp>

#ifndef _BOOST_SERIALIZATION_VECTOR_HPP_
#define _BOOST_SERIALIZATION_VECTOR_HPP_
#include <boost/serialization/vector.hpp>
#endif


#include "residue_to_one_letter_code.hpp"

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm>    // std::max
#endif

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

  // //XRT: ADD DOC
  // typedef typename File_loader::ESBTL_molecular_system                          Molecular_system;    

  // //! Secondary structure element type.
  // typedef typename Molecular_system::Secondary_structure_element                SSE;
  
  // //!XRT: ADD DOC
  // typedef typename Molecular_system::Model                                      Molecular_model;

  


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
  

  // --------------------------- Alignment residue (for Apurva) -------------------------------//
  
  class Alignment_residue
  {
    
  public:
    
    typedef char Residue_name;
    
  private:
    
    Residue* m_res;
    double   m_x;
    double   m_y;
    double   m_z;
    int      m_calpha_rank;
//   double m_score; //XRT: PROBABLY DEPRECATED
//   int m_block; //XRT: PROBABLY DEPRECATED

  public:
    
    inline Alignment_residue(const Alignment_residue& other)
      : m_res(other.m_res),
	m_x(other.m_x),
	m_y(other.m_y),
	m_z(other.m_z),
	m_calpha_rank(other.m_calpha_rank)
    {
    }
    
    inline Alignment_residue()
      : m_res(NULL),
	m_x(0),
	m_y(0),
	m_z(0),
	m_calpha_rank(-1)
    {
    }
    
    inline Alignment_residue(Residue& res)
      : m_res(&res),
	m_x(0),
	m_y(0),
	m_z(0),
	m_calpha_rank(-1)
    {
      this->set_coordinates(this->m_res->atoms_begin(), this->m_res->atoms_end());
    }
    
  private:
    
    template <class InputIterator>
    inline void set_coordinates(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	if((*it).atom_name().compare("CA") == 0)
	  {
	    this->m_x = (*it).x();
	    this->m_y = (*it).y();
	    this->m_z = (*it).z();
	    break;
	  }
    }
    
  public:
    
    inline Residue* residue(void){return this->m_res;}
    inline const Residue* residue(void)const{return this->m_res;}
    inline Residue_name get_name(void)const{return residue_to_one_letter_code(*this->m_res);}
    inline double x(void)const{return this->m_x;}
    inline double y(void)const{return this->m_y;}
    inline double z(void)const{return this->m_z;}
    inline void set_calpha_rank(int new_rank){m_calpha_rank = new_rank; };
    inline int get_calpha_rank() const { return m_calpha_rank; };
    // inline void switch_block(){m_block = 1 - m_block; };
    // inline int get_block() const { return m_block; };
    // inline void set_score(double new_score){m_score = new_score; };
    // inline double get_score() const {return m_score; };

    
    typename Residue::Atoms_iterator atoms_begin(){return this->m_res->atoms_begin(); };

    
    typename Residue::Atoms_iterator atoms_end(){return this->m_res->atoms_end(); };


    template <class Viewer>
    inline static void Molecular_view(Viewer& viewer, Alignment_residue& other)
    {
      SBL::IO::Molecular_view<Viewer, Residue>(viewer, *other.residue());
    }

    template <class Archive>
    inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      typename Residue::Atoms_iterator a_it;

      for(a_it = m_res->atoms_begin(); a_it != m_res->atoms_end(); a_it++)
	ar & boost::serialization::make_nvp("atom", *a_it);
    }
    
  };

  //------------------------ Structure (for Apurva) ------------------------------------------//

  class Structure : public std::vector<Alignment_residue>
  {
    
  public:

    typedef std::vector<Alignment_residue>               Base;
    
    typedef Alignment_residue                            Alignment_unit;
    typedef typename Alignment_residue::Residue_name     Alignment_unit_name;
    typedef int                                          Alignment_unit_rep;

    inline Structure(){};
    
    template <class InputIterator>
    inline Structure(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
        if(has_CA(it->atoms_begin(), it->atoms_end()) )
          Base::push_back(*it);
	
    }

    template <class InputIterator>
    inline bool has_CA(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
        if(it->atom_name().compare("CA") == 0)
          return true;
      return false;
    }
    
    template <class InputIterator>
    inline void initialize(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
        {
          if(has_CA(it->atoms_begin(), it->atoms_end()) )
            Base::push_back(*it);
        }
    }

    
    template <class Archive>
    void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
      // ar & boost::serialization::base_object<Base>(*this, version);
    }
  };

  //---------------------- Structure access (for Apurva) -------------------------------------//

  
//Specialization of the structure to access in Apurva:
//-- the residue sequence number
//-- the sse starts and ends residue sequence

// template <class Structure>
// class T_Specialized_structure_accessor
// {
  
// public:

//   typedef typename Structure::Alignment_unit_rep      Residue_rep;
//   typedef typename Structure::Alignment_unit_rep      Residue_index;
//   typedef typename Residue::Chain::Model::System      System;

// private:
  
//   const Structure* m_structure;
  
// public:
  
//   inline T_Specialized_structure_accessor(const Structure& structure): m_structure(&structure) {}
  
//   template <class OutputIterator>
//   inline OutputIterator sse_resid_starts(OutputIterator out)const
//   {
//     const System& s = this->m_structure->front().residue().chain().model().system();
//     for(typename System::Helices_const_iterator it = s.helices_begin(); it != s.helices_end(); it++)
//       *out = (*it).initial_residue_sequence_number();
//     for(typename System::Sheet_identifiers_iterator it = s.sheet_identifiers_begin(); it != s.sheet_identifiers_end(); it++)
//       for(typename System::Sheet_const_iterator jt = s.sheet_begin(*it); jt != s.sheet_end(*it); jt++)
// 	*out = (*jt).initial_residue_sequence_number();
//     return out;
//   }
  
//   template <class OutputIterator>  
//   inline OutputIterator sse_resid_ends(OutputIterator out)const
//   {
//     const System& s = this->m_structure->front().residue().chain().model().system();
//     for(typename System::Helices_const_iterator it = s.helices_begin(); it != s.helices_end(); it++)
//       *out = (*it).terminal_residue_sequence_number();
//     for(typename System::Sheet_identifiers_iterator it = s.sheet_identifiers_begin(); it != s.sheet_identifiers_end(); it++)
//       for(typename System::Sheet_const_iterator jt = s.sheet_begin(*it); jt != s.sheet_end(*it); jt++)
// 	*out = (*jt).terminal_residue_sequence_number();
//     return out;
//   }
  
//   inline Residue_index index(Residue_rep rep)const{return (*this->m_structure)[rep].residue().residue_sequence_number();}
// };


//   typedef T_Specialized_structure_accessor<Structure>              Specialized_structure_accessor;

  //The alignment engine! Builds structural alignments using Apurva
  typedef SBL::CSB::T_Alignment_engine_structures_apurva<Structure>  Alignment_engine;


  
  //--------------------- Alpha complex (for ICM) --------------------------------------------//
  
  //! The so called Alpha complex
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>         Alpha_complex;
  typedef typename Alpha_complex::Geom_traits                                   Gt;
  typedef typename Gt::Bare_point                                               Point_3;

  // //XRT: Probably deprecated or useless
  // typedef typename Alpha_complex::Vertex_handle                                 Particle_handle;

  // Vertex property for the graph used to represent the Morse Smale chain complex
  typedef boost::property<boost::vertex_name_t, double, Alignment_residue>               Vertex_property;

  //! Graph used to represent the Morse Smale chain complex
  typedef boost::adjacency_list<boost::vecS, 
				boost::vecS, 
				boost::undirectedS, 
				Vertex_property>                                Graph;
  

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


#endif
