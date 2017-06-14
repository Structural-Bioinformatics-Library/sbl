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
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#define _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_

/**
   \file Molecular_covalent_structure.hpp
   \brief Generic representation of a covalent structure of a molecular conformation.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 


   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/


#ifndef BOOST_NO_HASH
#define BOOST_NO_HASH
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP__
#define _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#include <boost/graph/connected_components.hpp>
#endif

#ifndef _BOOST_GRAPH_SUBGRAPH_HPP_
#define _BOOST_GRAPH_SUBGRAPH_HPP_
#include <boost/graph/subgraph.hpp>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

#ifndef _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#define _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#include <boost/tuple/tuple_comparison.hpp>
#endif

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

#ifndef _BOOST_GRAPH_GRAPHVIZ_HPP_
#define _BOOST_GRAPH_GRAPHVIZ_HPP_
#include <boost/graph/graphviz.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    template <class ParticleInfo> class T_Molecular_covalent_structure;

    
    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure,
       Representation of the covalent structure of a molecular conformation.,

       \details It uses a boost graph for encoding that covalent structure and offers the possibility to access internal and cartesian coordinates of the structure.

       \tparam ParticleInfo Information to attached to the particle (default is a simple string). It should be comparable (less operator) and streamable.

       }
    */
    template <class ParticleInfo = std::string>
    class T_Molecular_covalent_structure
    {

      //Types

    public:

      typedef T_Molecular_covalent_structure<ParticleInfo>                                                 Self;

      typedef ParticleInfo                                                                                 Particle_info;
      
      enum Bond_type
	{
	  SIMPLE_BOND = 1,
	  DOUBLE_BOND = 2,
	  TRIPLE_BOND = 3
	};

      //! Graph representation of the covalent structure : it can be
      //! subdivided in subgraphs with the following hierarchy :
      //! chains, residues, (backbone, sidechain)
      typedef boost::subgraph<boost::adjacency_list<boost::vecS,
						    boost::vecS,
						    boost::undirectedS,
						    ParticleInfo,
						    boost::property< boost::edge_index_t, int, Bond_type>  > >      Covalent_structure_graph;
      
      typedef boost::graph_traits<Covalent_structure_graph>                                               Covalent_structure_graph_traits;

      typedef typename Covalent_structure_graph_traits::vertex_descriptor                                 Particle_rep;

      typedef typename Covalent_structure_graph_traits::edge_descriptor                                   Bond_rep;

      typedef typename boost::tuple<Bond_rep, Bond_rep>                                                   Bond_angle_rep;
      
      typedef typename boost::tuple<Bond_rep, Bond_rep, Bond_rep>                                         Torsion_angle_rep;

      class Has_model;

      //Check that if mapped, the positions of the particles is
      //increasing in the input bond or angle.
      class Is_valid;
      
      class Make_valid;
      
      //Here, we should iterate only over particles having a model.
      typedef typename Covalent_structure_graph_traits::vertex_iterator                                   Particles_iterator_base;

      typedef boost::filter_iterator<Has_model, Particles_iterator_base>                                  Particles_iterator;

      typedef typename Covalent_structure_graph_traits::edge_iterator                                     Bonds_iterator_base;

      typedef boost::filter_iterator<Has_model, Bonds_iterator_base>                                      Bonds_iterator_filtered;

      typedef boost::transform_iterator<Make_valid, Bonds_iterator_filtered>                              Bonds_iterator;

      typedef typename Covalent_structure_graph_traits::out_edge_iterator                                 Incident_bonds_iterator_base;

      typedef boost::filter_iterator<Has_model, Incident_bonds_iterator_base>                             Incident_bonds_iterator;

      class Bond_angles_iterator_base;

      typedef boost::filter_iterator<Is_valid, Bond_angles_iterator_base>                                 Bond_angles_iterator;

      class Dihedral_angles_iterator_base;

      typedef boost::filter_iterator<Is_valid, Dihedral_angles_iterator_base>                             Dihedral_angles_iterator;

      class Improper_angles_iterator_base;

      typedef boost::filter_iterator<Is_valid, Improper_angles_iterator_base>                             Improper_angles_iterator;

    private:
      
      class Label_writer;
      
      typedef std::map<ParticleInfo, Particle_rep>                                                        Info_map;
      
      //! \name Attributes
      //! @{

    private:

      Covalent_structure_graph             m_graph;

      std::vector<int>                     m_vertex_to_conformation_pos;

      Info_map                             m_info_map;

      
      //! @}
      //! \name Predicates
      //! @{

    public:

      //! check that p and q share a bond
      inline bool are_1_2(Particle_rep p, Particle_rep q)const;

      //! check that p and q share an incident particle
      inline bool are_1_3(Particle_rep p, Particle_rep q)const;

      //! check that there are incident bonds to p and q that share a
      //! common incident bond
      inline bool are_1_4(Particle_rep p, Particle_rep q)const;
      
      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const Covalent_structure_graph& get_graph(void)const;

      inline Covalent_structure_graph& get_graph(void);

      inline unsigned get_number_of_particles(void)const;

      inline unsigned get_number_of_modeled_particles(void)const;

      inline unsigned get_number_of_bonds(void)const;

      inline unsigned get_number_of_modeled_bonds(void)const;

      inline std::pair<Particle_rep, Particle_rep> get_particles(Bond_rep b)const;

      //! Get the (i+1)-th bond from a bond angle, with i = 0 or 1
      inline Bond_rep get_bond(Bond_angle_rep b,unsigned i)const;

      //! Get the (i+1)-th bond from a torsion angle, with i = 0,1 or 2
      inline Bond_rep get_bond(Torsion_angle_rep b,unsigned i)const;
      
      //! Get the (i+1)-th particle from a bond, with i = 0 or 1
      inline Particle_rep get_particle_rep(Bond_rep b, unsigned i)const;
      
      //! Get the (i+1)-th particle from a bond angle, with i = 0,1 or 2
      inline Particle_rep get_particle_rep(Bond_angle_rep b, unsigned i)const;
      
      //! Get the (i+1)-th particle from a torsion angle, with i = 0, 1, 2 or 3
      inline Particle_rep get_particle_rep(Torsion_angle_rep b, unsigned i)const;
      
      //! Get the bond represented by the two input particles, if any.
      inline std::pair<bool, Bond_rep> get_bond_rep(Particle_rep p, Particle_rep q)const;
      
      inline Bond_rep get_mirror_bond_rep(Bond_rep u)const;
      
      inline std::pair<bool, Bond_angle_rep> get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2)const;
      
      inline std::pair<bool, Torsion_angle_rep> get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3)const;

      inline std::pair<bool, Particle_rep> find_particle(const ParticleInfo& info)const;
      
      inline bool has_model(Particle_rep p)const;

      inline int get_model_position(Particle_rep p)const;

      template <class Conformation>
      inline typename SBL::Models::T_Conformation_traits<Conformation>::FT get_x(const Conformation& C, Particle_rep p)const;

      template <class Conformation>
      inline typename SBL::Models::T_Conformation_traits<Conformation>::FT get_y(const Conformation& C, Particle_rep p)const;

      template <class Conformation>
      inline typename SBL::Models::T_Conformation_traits<Conformation>::FT get_z(const Conformation& C, Particle_rep p)const;
      
      //! @}
      //! \name Modifiers
      //! @{

    public:

      //! Add a new particle in the covalent structure corresponding to the ith particle in a given conformation of the molecule.
      inline Particle_rep add_particle(const ParticleInfo& info);

      inline std::pair<Bond_rep, bool> add_bond(Particle_rep p, Particle_rep q, Bond_type bond_type = SIMPLE_BOND);
	
      inline void set_particle_position(Particle_rep p, int position);

      //! @}
      //! \name Traversal
      //! @{

    public:

      inline Particles_iterator particles_begin(bool with_model = true)const;

      inline Particles_iterator particles_end(bool with_model = true)const;

      inline Bonds_iterator bonds_begin(bool with_model = true)const;

      inline Bonds_iterator bonds_end(bool with_model = true)const;

      inline Incident_bonds_iterator incident_bonds_begin(Particle_rep p, bool with_model = true)const;

      inline Incident_bonds_iterator incident_bonds_end(Particle_rep p, bool with_model = true)const;

      //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
      inline Bond_angles_iterator bond_angles_begin(bool with_model = true)const;

      //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
      inline Bond_angles_iterator bond_angles_end(bool with_model = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
      inline Dihedral_angles_iterator dihedral_angles_begin(bool with_model = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
      inline Dihedral_angles_iterator dihedral_angles_end(bool with_model = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
      inline Improper_angles_iterator improper_angles_begin(bool with_model = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
      inline Improper_angles_iterator improper_angles_end(bool with_model = true)const;
      
      //! @}
      //! \name Subgraphs
      //! @{

    public:

      //! Computes the connected components of this graph and returns one vertex for each connected component.
      template <class OutputIterator>
      inline OutputIterator get_molecules(OutputIterator out)const;

      //! Returns the ensemble of particles in the same molecule (i.e connected component) as p.
      template <class OutputIterator>
      inline OutputIterator get_particles_in_molecule(Particle_rep p, OutputIterator out)const;

      //! Builds a new covalent structure containing only the particles in the input range; note that no new copy of the information is created, and modifying the underlying graph of one covalent structure affects the other one.
      template <class InputIterator>
      inline Self get_sub_structure(InputIterator begin, InputIterator end);

      //! Builds a new covalent structure containing only the particles of the molecule containing p;
      inline Self get_molecule(Particle_rep p);
      
      //! @}
      //! \name Print
      //! @{

    public:

      std::ostream& print(std::ostream& out)const;
	
      //! @}
  
    };//end class T_Molecular_covalent_structure

    //Implementation


    template <class ParticleInfo>
    class T_Molecular_covalent_structure<ParticleInfo>::Label_writer
    {
      const Covalent_structure_graph* m_graph;
      
    public:
      
      inline Label_writer(const Covalent_structure_graph* graph)
	: m_graph(graph)
      {
      }
      
    public:
    
      inline void operator()(std::ostream& out, Particle_rep p)const 
      {
	out << "[label=\"" << (*this->m_graph)[p]  << "\"]";
      }
    
      inline void operator()(std::ostream& out, Bond_rep b)const 
      {
	if((*this->m_graph)[b] == DOUBLE_BOND)
	  out << "[color=\"black:white:black\"]";
      }

      //! @}

    };//end class Label_writer
    
    template <class ParticleInfo>
    class T_Molecular_covalent_structure<ParticleInfo>::Has_model
    {
      const Self* m_self;
      bool  m_with_model;
    public:
      Has_model(const Self* self = NULL, bool with_model = true)
	: m_self(self),
	  m_with_model(with_model)
      {}
      Has_model(const Has_model& other)
	: m_self(other.m_self),
	  m_with_model(other.m_with_model)
      {}
      bool operator()(Particle_rep p)const
      {
	return !this->m_with_model || this->m_self->has_model(p);
      }
      bool operator()(Bond_rep b)const
      {
	return
	  (*this)(boost::target(b, this->m_self->m_graph)) &&
	  (*this)(boost::source(b, this->m_self->m_graph));
      }
    };//end class Has_model

    template <class ParticleInfo>
    class T_Molecular_covalent_structure<ParticleInfo>::Is_valid
    {
      const Self* m_self;
      bool  m_with_model;
    public:
      Is_valid(const Self* self = NULL, bool with_model = true)
	: m_self(self),
	  m_with_model(with_model)
      {}
      Is_valid(const Has_model& other)
	: m_self(other.m_self),
	  m_with_model(other.m_with_model)
      {}
      //no filter
      template <class T> bool operator()(T a)const{return true;}
      
    };//end class Is_valid

    template <class ParticleInfo>
    class T_Molecular_covalent_structure<ParticleInfo>::Make_valid
    {
      const Self* m_self;
      bool  m_with_model;
    public:
      typedef Bond_rep result_type;
      Make_valid(const Self* self = NULL, bool with_model = true)
	: m_self(self),
	  m_with_model(with_model)
      {}
      Make_valid(const Has_model& other)
	: m_self(other.m_self),
	  m_with_model(other.m_with_model)
      {}
      Bond_rep operator()(Bond_rep b)const
      {
	if(!this->m_with_model)
	  return b;

	if(this->m_self->m_vertex_to_conformation_pos[boost::source(b, this->m_self->m_graph)] > this->m_self->m_vertex_to_conformation_pos[boost::target(b, this->m_self->m_graph)])
	  return this->m_self->get_mirror_bond_rep(b);
	else
	  return b;
      }
    };//end class Make_valid

    template <class ParticleInfo>
    class T_Molecular_covalent_structure<ParticleInfo>::Bond_angles_iterator_base
    {
    public:
      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Bond_angle_rep            value_type; //almost always T
      typedef Bond_angle_rep            reference; //almost always T& or const T&
      typedef Bond_angle_rep*           pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:
	
      const Self* m_C;
	
      Particles_iterator m_p_it;
	
      Incident_bonds_iterator m_lbond_it;
	
      Incident_bonds_iterator m_rbond_it;
	
      Incident_bonds_iterator m_ebond_it;
	
      Particles_iterator m_end_it;

      bool               m_with_model;
	
    public:
	
      Bond_angles_iterator_base(const Bond_angles_iterator_base& it, bool with_model)
	: m_C(it.m_C),
	  m_p_it(it.m_p_it),
	  m_lbond_it(it.m_lbond_it),
	  m_rbond_it(it.m_rbond_it),
	  m_ebond_it(it.m_ebond_it),
	  m_end_it(it.m_end_it),
	  m_with_model(with_model)
      {}
	
      Bond_angles_iterator_base(const Self* C, const Particles_iterator& p_it, const Particles_iterator& end_it, bool with_model)
	: m_C(C),
	  m_p_it(p_it),
	  m_end_it(end_it),
	  m_with_model(with_model)
      {}
	
      Bond_angles_iterator_base& operator=(const Bond_angles_iterator_base& it)
      {
	this->m_C = it.m_C;
	this->m_p_it = it.m_p_it;
	this->m_lbond_it = it.m_lbond_it;
	this->m_rbond_it = it.m_rbond_it;
	this->m_ebond_it = it.m_ebond_it;
	this->m_end_it = it.m_end_it;
	this->m_with_model = it.m_with_model;
	return *this;
      }

      static Bond_angles_iterator_base make_begin(const Self& C, bool with_model = true)
      {
	Bond_angles_iterator_base it(&C, C.particles_begin(with_model), C.particles_end(with_model), with_model);

	//Find the first particle with at least two neighbors.
	while(it.m_p_it != it.m_end_it &&
	      std::distance(C.incident_bonds_begin(*it.m_p_it, with_model),
			    C.incident_bonds_end(*it.m_p_it, with_model)) < 2)
	  it.m_p_it++;

	if(it.m_p_it == it.m_end_it)
	  return it;
	
	it.m_ebond_it = C.incident_bonds_end(*it.m_p_it, with_model);
	it.m_lbond_it = C.incident_bonds_begin(*it.m_p_it, with_model);
	it.m_rbond_it = it.m_lbond_it;
	it.m_rbond_it++;
	
	return it;
      }

      static Bond_angles_iterator_base make_end(const Self& C, bool with_model = true)
      {
	return Bond_angles_iterator_base(&C, C.particles_end(with_model), C.particles_end(with_model), with_model);
      }
	  
      bool operator==(const Bond_angles_iterator_base& it)const
      {
	return (this->m_p_it == this->m_end_it && it.m_p_it == it.m_end_it) || (this->m_p_it == it.m_p_it && this->m_lbond_it == it.m_lbond_it && this->m_rbond_it == it.m_rbond_it);
      }
	
      bool operator!=(const Bond_angles_iterator_base& it)const
      {
	return !(*this == it);
      }

    public:
      Bond_angles_iterator_base& operator++()
      {
	//If already at the end, do nothing
	if(this->m_p_it == this->m_end_it)
	  return *this;

	//Otherwise, increments the right bond
	this->m_rbond_it++;
	
	//If not at the end, returns this;
	if(this->m_rbond_it != this->m_ebond_it)
	  return *this;

	//Otherwise, increments the left bond
	this->m_lbond_it++;

	//If not at the end, set the right bond
	if(this->m_lbond_it != this->m_ebond_it)
	  {
	    this->m_rbond_it = this->m_lbond_it;
	    this->m_rbond_it++;
	    
	    //If not at the end, returns this;
	    if(this->m_rbond_it != this->m_ebond_it)
	      return *this;	    
	  }

	do
	  {
	    //In both cases, otherwise, increments the particle until a
	    //particle with two adjacent bonds is found:
	    do
	      {
		this->m_p_it++;
	      }
	    while(this->m_p_it != this->m_end_it &&
		  boost::degree(*this->m_p_it, this->m_C->m_graph) < 2);

	    //If at the end, returns this :
	    if(this->m_p_it == this->m_end_it)
	      return *this;
	
	    //If not at the end, set the left and right bonds:
	    this->m_ebond_it = this->m_C->incident_bonds_end(*this->m_p_it, this->m_with_model);
	    this->m_lbond_it = this->m_C->incident_bonds_begin(*this->m_p_it, this->m_with_model);
	    if(this->m_lbond_it != this->m_ebond_it)
	      this->m_rbond_it = this->m_lbond_it;
	    this->m_rbond_it++;

	    while(this->m_rbond_it == this->m_ebond_it && this->m_lbond_it != this->m_ebond_it)
	      {
		this->m_lbond_it++;
		this->m_rbond_it = this->m_lbond_it;
		if(this->m_lbond_it != this->m_ebond_it)
		  this->m_rbond_it++;	
	      }
	  }
	while(this->m_lbond_it == this->m_ebond_it);
	
	return *this;	   
      }
	
      friend Bond_angles_iterator_base& operator++(Bond_angles_iterator_base& it, int)
      {
	return ++it;
      }
      reference operator*() const
      {
	return Bond_angle_rep(this->m_C->get_mirror_bond_rep(*this->m_lbond_it), *this->m_rbond_it);
      }
    };//end class Bond_angles_iterator_base

    template <class ParticleInfo>
    class T_Molecular_covalent_structure<ParticleInfo>::Dihedral_angles_iterator_base
    {
    public:
      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Torsion_angle_rep         value_type; //almost always T
      typedef Torsion_angle_rep         reference; //almost always T& or const T&
      typedef Torsion_angle_rep*        pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:
	
      const Self* m_C;
	
      Bonds_iterator m_bond_it;
	
      Incident_bonds_iterator m_lbond_it;
	
      Incident_bonds_iterator m_rbond_it;
	
      Incident_bonds_iterator m_elbond_it;
	
      Incident_bonds_iterator m_erbond_it;
	
      Bonds_iterator m_end_it;

      bool           m_with_model;
	
    public:
	
      Dihedral_angles_iterator_base(const Dihedral_angles_iterator_base& it, bool with_model)
	: m_C(it.m_C),
	  m_bond_it(it.m_bond_it),
	  m_lbond_it(it.m_lbond_it),
	  m_rbond_it(it.m_rbond_it),
	  m_elbond_it(it.m_elbond_it),
	  m_erbond_it(it.m_erbond_it),
	  m_end_it(it.m_end_it),
	  m_with_model(with_model)
      {}
	
      Dihedral_angles_iterator_base(const Self* C, const Bonds_iterator& bond_it, const Bonds_iterator& end_it, bool with_model)
	: m_C(C),
	  m_bond_it(bond_it),
	  m_end_it(end_it),
	  m_with_model(with_model)
      {}
	
      Dihedral_angles_iterator_base& operator=(const Dihedral_angles_iterator_base& it)
      {
	this->m_C = it.m_C;
	this->m_bond_it = it.m_bond_it;
	this->m_lbond_it = it.m_lbond_it;
	this->m_rbond_it = it.m_rbond_it;
	this->m_elbond_it = it.m_elbond_it;
	this->m_erbond_it = it.m_erbond_it;
	this->m_end_it = it.m_end_it;
	this->m_with_model = it.m_with_model;
	return *this;
      }

      //Internal
    private:

      bool is_valid_central_bond(void)const
      {
	return this->m_bond_it == this->m_end_it ||
	  (boost::degree(boost::source(*this->m_bond_it, this->m_C->m_graph), this->m_C->m_graph) >= 2 &&
	   boost::degree(boost::target(*this->m_bond_it, this->m_C->m_graph), this->m_C->m_graph) >= 2);
      }

      Dihedral_angles_iterator_base& set_valid_central_bond(void)
      {
	while(!this->is_valid_central_bond())
	  this->m_bond_it++;

	return *this;
      }

      Dihedral_angles_iterator_base& set_next_central_bond(void)
      {
	if(this->m_bond_it != this->m_end_it)
	  {
	    do
	      {
		this->m_bond_it++;
	      }
	    while(!this->is_valid_central_bond());
	  }

	return *this;
      }

      bool is_valid_left_bond(void)const
      {
	return this->m_lbond_it == this->m_elbond_it ||
	  boost::target(*this->m_lbond_it, this->m_C->m_graph) != boost::target(*this->m_bond_it, this->m_C->m_graph);
      }

      Dihedral_angles_iterator_base& set_valid_left_bond(void)
      {
	while(!this->is_valid_left_bond())
	  this->m_lbond_it++;

	return *this;
      }

      Dihedral_angles_iterator_base& set_next_left_bond(void)
      {
	if(this->m_lbond_it != this->m_elbond_it)
	  {
	    do
	      {
		this->m_lbond_it++;
	      }
	    while(!this->is_valid_left_bond());
	  }

	return *this;
      }

      bool is_valid_right_bond(void)const
      {
	return this->m_rbond_it == this->m_erbond_it ||
	  (boost::target(*this->m_rbond_it, this->m_C->m_graph) != boost::source(*this->m_bond_it, this->m_C->m_graph) &&
	   boost::target(*this->m_rbond_it, this->m_C->m_graph) != boost::target(*this->m_lbond_it, this->m_C->m_graph));
      }

      Dihedral_angles_iterator_base& set_valid_right_bond(void)
      {
	while(!this->is_valid_right_bond())
	  this->m_rbond_it++;

	return *this;
      }

      Dihedral_angles_iterator_base& set_next_right_bond(void)
      {
	if(this->m_rbond_it != this->m_erbond_it)
	  {
	    do
	      {
		this->m_rbond_it++;
	      }
	    while(!this->is_valid_right_bond());
	  }
	return *this;
      }

      Dihedral_angles_iterator_base& init_r_bond(void)
      {
	if(this->m_lbond_it == this->m_elbond_it)
	  return *this;
	
	this->m_erbond_it = this->m_C->incident_bonds_end(boost::target(*this->m_bond_it, this->m_C->m_graph), this->m_with_model);
	this->m_rbond_it = this->m_C->incident_bonds_begin(boost::target(*this->m_bond_it, this->m_C->m_graph), this->m_with_model);
	this->set_valid_right_bond();

	return *this;
      }

      Dihedral_angles_iterator_base& init_lr_bonds(void)
      {
	//init the lbond
	this->m_elbond_it = this->m_C->incident_bonds_end(boost::source(*this->m_bond_it, this->m_C->m_graph), this->m_with_model);
	this->m_lbond_it = this->m_C->incident_bonds_begin(boost::source(*this->m_bond_it, this->m_C->m_graph), this->m_with_model);

	this->set_valid_left_bond();

	if(this->m_lbond_it == this->m_elbond_it)
	  return *this;

	//init the rbond : iterate until rbond is not at the end and
	//lbond is in the worst case at the end.
	this->init_r_bond();
	while(this->m_rbond_it == this->m_erbond_it && this->m_lbond_it != this->m_elbond_it)
	  {
	    this->m_lbond_it++;
	    this->init_r_bond();
	  }

	return *this;
      }
      
    public:

      static Dihedral_angles_iterator_base make_begin(const Self& C, bool with_model)
      {
	Dihedral_angles_iterator_base it(&C, C.bonds_begin(with_model), C.bonds_end(with_model), with_model);

	//Find the first bond for which each particle has at least two neighbors.
	it.set_valid_central_bond();

	if(it.m_bond_it == it.m_end_it)
	  return it;

	it.init_lr_bonds();
		
	while(it.m_lbond_it == it.m_elbond_it && it.m_bond_it != it.m_end_it)
	  {
	    it.m_bond_it++;
	    it.set_valid_central_bond();
	    if(it.m_bond_it != it.m_end_it)
	      it.init_lr_bonds();
	  }
	  
	return it;
      }

      static Dihedral_angles_iterator_base make_end(const Self& C, bool with_model)
      {
	return Dihedral_angles_iterator_base(&C, C.bonds_end(with_model), C.bonds_end(with_model), with_model);
      }
	  
      bool operator==(const Dihedral_angles_iterator_base& it)const
      {
	return (this->m_bond_it == this->m_end_it && it.m_bond_it == it.m_end_it) || (this->m_bond_it == it.m_bond_it && this->m_lbond_it == it.m_lbond_it && this->m_rbond_it == it.m_rbond_it);
      }
	
      bool operator!=(const Dihedral_angles_iterator_base& it)const
      {
	return !(*this == it);
      }
	
      Dihedral_angles_iterator_base& operator++()
      {
	//If already at the end, do nothing
	if(this->m_bond_it == this->m_end_it)
	  return *this;
	  
	//Otherwise, increments the right bond :
	this->set_next_right_bond();

	//If not at the end, returns this;
	if(this->m_rbond_it != this->m_erbond_it)
	  return *this;
	
	//Otherwise, increments the left bond and restarts the right bond :
	this->set_next_left_bond();
	this->init_r_bond();
	
	//If not at the end, returns this;
	if(this->m_lbond_it != this->m_elbond_it)
	  return *this;

	//Otherwise increments the central bond :
	this->set_next_central_bond();

	//If no more central bond, returns this, otherwise sets the
	//incident bonds.
	if(this->m_bond_it == this->m_end_it)
	  return *this;

	this->init_lr_bonds();		
	while(this->m_lbond_it == this->m_elbond_it && this->m_bond_it != this->m_end_it)
	  {
	    this->m_bond_it++;
	    this->set_valid_central_bond();
	    if(this->m_bond_it != this->m_end_it)
	      this->init_lr_bonds();
	  }

	return *this;	   
      }
	
      friend Dihedral_angles_iterator_base& operator++(Dihedral_angles_iterator_base& it, int)
      {
	return ++it;
      }
      reference operator*() const
      {
	return Torsion_angle_rep(this->m_C->get_mirror_bond_rep(*this->m_lbond_it), *this->m_bond_it, *this->m_rbond_it);
      }
    };//end class Dihedral_angles_iterator_base

    template <class ParticleInfo>
    class T_Molecular_covalent_structure<ParticleInfo>::Improper_angles_iterator_base
    {
    public:
      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Torsion_angle_rep         value_type; //almost always T
      typedef Torsion_angle_rep         reference; //almost always T& or const T&
      typedef Torsion_angle_rep*        pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:
	
      const Self* m_C;
	
      Particles_iterator m_particle_it;
	
      Incident_bonds_iterator m_bond1_it;
	
      Incident_bonds_iterator m_bond2_it;
	
      Incident_bonds_iterator m_bond3_it;
	
      Incident_bonds_iterator m_ebond_it;
	
      Particles_iterator m_end_it;

      bool           m_with_model;
	
    public:
	
      Improper_angles_iterator_base(const Improper_angles_iterator_base& it, bool with_model)
	: m_C(it.m_C),
	  m_particle_it(it.m_particle_it),
	  m_bond1_it(it.m_bond1_it),
	  m_bond2_it(it.m_bond2_it),
	  m_bond3_it(it.m_bond3_it),
	  m_ebond_it(it.m_ebond_it),
	  m_end_it(it.m_end_it),
	  m_with_model(with_model)
      {}
	
      Improper_angles_iterator_base(const Self* C, const Particles_iterator& particle_it, const Particles_iterator& end_it, bool with_model)
	: m_C(C),
	  m_particle_it(particle_it),
	  m_end_it(end_it),
	  m_with_model(with_model)
      {}
	
      Improper_angles_iterator_base& operator=(const Improper_angles_iterator_base& it)
      {
	this->m_C = it.m_C;
	this->m_particle_it = it.m_particle_it;
	this->m_bond1_it = it.m_bond1_it;
	this->m_bond2_it = it.m_bond2_it;
	this->m_bond3_it = it.m_bond3_it;
	this->m_ebond_it = it.m_ebond_it;
	this->m_end_it = it.m_end_it;
	this->m_with_model = it.m_with_model;
	return *this;
      }

    private:

      void set_next_central_particle()
      {
	while(this->m_particle_it != this->m_end_it &&
	      std::distance(this->m_C->incident_bonds_begin(*this->m_particle_it, this->m_with_model),
			    this->m_C->incident_bonds_end(*this->m_particle_it, this->m_with_model)) < 3)
	  this->m_particle_it++;
	
	if(this->m_particle_it != this->m_end_it)
	  {	
	    this->m_bond1_it = this->m_C->incident_bonds_begin(*this->m_particle_it, this->m_with_model);
	    this->m_bond2_it = this->m_bond1_it; this->m_bond2_it++;
	    this->m_bond3_it = this->m_bond2_it; this->m_bond3_it++;
	    this->m_ebond_it = this->m_C->incident_bonds_end(*this->m_particle_it, this->m_with_model);
	  }
      }


      void set_next_first_bond()
      {

	//iterate until :
	// -- a second valid bond is bound
	// -- there is no more candidate bond
	
	//At each increment, second and third bonds are reinit. Then,
	//we look for the next third valid bond. If it is found, we
	//know that the second bond is valid, and it is
	//fine. Otherwise, we look for the next second valid bond
	//(that is fixing also the third valid bond)
	do
	  {
	    this->m_bond1_it++;
	    this->m_bond2_it = this->m_C->incident_bonds_begin(*this->m_particle_it, this->m_with_model);
	    this->m_bond3_it = this->m_C->incident_bonds_begin(*this->m_particle_it, this->m_with_model);
	    this->set_next_third_bond();
	    if(this->m_bond3_it == this->m_ebond_it)
	      this->set_next_second_bond();
	  }
	while(this->m_bond1_it != this->m_ebond_it &&
	      this->m_bond2_it == this->m_ebond_it);
      }

      void set_next_second_bond()
      {

	//iterate until :
	// -- a bond different from the first one with a valid third bond is found
	// -- there is no more candidate bond
	
	//To found valid bonds, the third bond is reinit : it cannot
	//be equal to the second bond that has just been incremented,
	//so we just test if it equals the first bond. If so, we look
	//for the next valid third bond.
	do
	  {
	    this->m_bond2_it++;
	    this->m_bond3_it = this->m_C->incident_bonds_begin(*this->m_particle_it, this->m_with_model);
	    if(this->m_bond3_it == this->m_bond1_it)
	      this->set_next_third_bond();
	  }
	while(this->m_bond2_it != this->m_ebond_it &&
	      (this->m_bond2_it == this->m_bond1_it ||
	       this->m_bond3_it == this->m_ebond_it));
      }

      void set_next_third_bond()
      {
	//iterate until :
	//-- a bond different from the two first is found.
	//-- there is no more candidate bond
	do
	  {
	    this->m_bond3_it++;
	  }
	while(this->m_bond3_it != this->m_ebond_it && (this->m_bond3_it == this->m_bond1_it || this->m_bond3_it == this->m_bond2_it));
      }
      
    public:

      static Improper_angles_iterator_base make_begin(const Self& C, bool with_model)
      {
	Improper_angles_iterator_base it(&C, C.particles_begin(with_model), C.particles_end(with_model), with_model);
	it.set_next_central_particle();	  
	return it;
      }

      static Improper_angles_iterator_base make_end(const Self& C, bool with_model)
      {
	return Improper_angles_iterator_base(&C, C.particles_end(with_model), C.particles_end(with_model), with_model);
      }
	  
      bool operator==(const Improper_angles_iterator_base& it)const
      {
	return (this->m_particle_it == this->m_end_it && it.m_particle_it == it.m_end_it) || (this->m_particle_it == it.m_particle_it && this->m_bond1_it == it.m_bond1_it && this->m_bond2_it == it.m_bond2_it && this->m_bond3_it == it.m_bond3_it);
      }
	
      bool operator!=(const Improper_angles_iterator_base& it)const
      {
	return !(*this == it);
      }
	
      Improper_angles_iterator_base& operator++()
      {
	//If already at the end, do nothing
	if(this->m_particle_it == this->m_end_it)
	  return *this;
	  
	//Otherwise, increments the third bond :
	this->set_next_third_bond();

	//If not at the end, returns this;
	if(this->m_bond3_it != this->m_ebond_it)
	  return *this;
	
	//Otherwise, increments the second bond and restarts the third bond :
	this->set_next_second_bond();

	//If not at the end, returns this;
	if(this->m_bond2_it != this->m_ebond_it)
	  return *this;
	
	//Otherwise, increments the first bond and restarts the second bond :
	this->set_next_first_bond();

	//If not at the end, returns this;
	if(this->m_bond1_it != this->m_ebond_it)
	  return *this;
	
	//Otherwise increments the central particle :
	this->m_particle_it++;
	this->set_next_central_particle();

	return *this;	   
      }
	
      friend Improper_angles_iterator_base& operator++(Improper_angles_iterator_base& it, int)
      {
	return ++it;
      }
      reference operator*() const
      {
	return Torsion_angle_rep(*this->m_bond1_it, *this->m_bond2_it, *this->m_bond3_it);
      }
    };//end class Improper_angles_iterator_base

    template <class ParticleInfo>
    bool
    T_Molecular_covalent_structure<ParticleInfo>::
    are_1_2(Particle_rep p, Particle_rep q)const
    {
      return this->get_bond_rep(p, q).first;
    }

    template <class ParticleInfo>
    bool
    T_Molecular_covalent_structure<ParticleInfo>::
    are_1_3(Particle_rep p, Particle_rep q)const
    {
      for(Incident_bonds_iterator it = this->incident_bonds_begin(p); it != this->incident_bonds_end(p); it++)
	if(this->are_1_2(q, this->get_particles(*it).second))
	  return true;
      return false;
    }

    template <class ParticleInfo>
    bool
    T_Molecular_covalent_structure<ParticleInfo>::
    are_1_4(Particle_rep p, Particle_rep q)const
    {
      for(Incident_bonds_iterator it = this->incident_bonds_begin(p);
	  it != this->incident_bonds_end(p); it++)
	for(Incident_bonds_iterator jt = this->incident_bonds_begin(q);
	    jt != this->incident_bonds_end(q); jt++)
	  if(this->get_particles(*it).second != q &&
	     this->get_particles(*jt).second != p &&
	     this->are_1_2(this->get_particles(*it).second,
			   this->get_particles(*jt).second))
	    return true;
      return false;
    }
    
    template <class ParticleInfo>
    const typename T_Molecular_covalent_structure<ParticleInfo>::Covalent_structure_graph&
    T_Molecular_covalent_structure<ParticleInfo>::
    get_graph(void)const
    {
      return this->m_graph;
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Covalent_structure_graph&
    T_Molecular_covalent_structure<ParticleInfo>::
    get_graph(void)
    {
      return this->m_graph;
    }
    
    template <class ParticleInfo>
    unsigned
    T_Molecular_covalent_structure<ParticleInfo>::
    get_number_of_particles(void)const
    {
      return boost::num_vertices(this->m_graph);
    }
    
    template <class ParticleInfo>
    unsigned
    T_Molecular_covalent_structure<ParticleInfo>::
    get_number_of_modeled_particles(void)const
    {
      unsigned n = 0;
      for(unsigned i = 0; i < this->get_number_of_particles(); i++)
	if(this->has_model(i))
	  n++;
      return n;
    }

    template <class ParticleInfo>
    unsigned
    T_Molecular_covalent_structure<ParticleInfo>::
    get_number_of_bonds(void)const
    {
      return boost::num_edges(this->m_graph);
    }

    template <class ParticleInfo>
    unsigned
    T_Molecular_covalent_structure<ParticleInfo>::
    get_number_of_modeled_bonds(void)const
    {
      unsigned n = 0;
      for(Bonds_iterator it = this->bonds_begin(); it != this->bonds_end(); it++)
	n++;
      return n;
    }

    template <class ParticleInfo>
    std::pair<typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep,
	      typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep>
    T_Molecular_covalent_structure<ParticleInfo>::get_particles(Bond_rep b)const
    {
      return std::make_pair(boost::source(b, this->m_graph), boost::target(b, this->m_graph));
    }
      
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep
    T_Molecular_covalent_structure<ParticleInfo>::get_bond(T_Molecular_covalent_structure<ParticleInfo>::Bond_angle_rep b,unsigned i)const{

        assert(i < 2);
        if (i == 0) return b.template get<0>();
        else return b.template get<1>();
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep
    T_Molecular_covalent_structure<ParticleInfo>::get_bond(T_Molecular_covalent_structure<ParticleInfo>::Torsion_angle_rep b,unsigned i)const{

        assert(i < 3);
        if (i == 0) return b.template get<0>();
        else if(i == 1)return b.template get<1>();
        else if(i == 2)return b.template get<2>();
    }
      
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep
    T_Molecular_covalent_structure<ParticleInfo>::
    get_particle_rep(Bond_rep b, unsigned i)const
    {
      assert(i < 2);
      if(i == 0)
	return boost::source(b, this->m_graph);
      else
	return boost::target(b, this->m_graph);
    }
      
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep
    T_Molecular_covalent_structure<ParticleInfo>::
    get_particle_rep(Bond_angle_rep b, unsigned i)const
    {
      assert(i < 3);
      Particle_rep p;
      switch(i)
	{
	case 0 : p = boost::source(boost::get<0>(b), this->m_graph); break;
	case 1 : p = boost::target(boost::get<0>(b), this->m_graph); break;
	case 2 : p = boost::target(boost::get<1>(b), this->m_graph); break;
	default: assert(false);
	}

      return p;
    }
      
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep
    T_Molecular_covalent_structure<ParticleInfo>::
    get_particle_rep(Torsion_angle_rep b, unsigned i)const
    {
      assert(i < 4);
      Particle_rep p;
      switch(i)
	{
	case 0 : p = boost::source(boost::get<0>(b), this->m_graph); break;
	case 1 : p = boost::target(boost::get<0>(b), this->m_graph); break;
	case 2 : p = boost::target(boost::get<1>(b), this->m_graph); break;
	case 3 : p = boost::target(boost::get<2>(b), this->m_graph); break;
	default: assert(false);
	}

      return p;
    }
    
    template <class ParticleInfo>
    std::pair<bool ,typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep>
    T_Molecular_covalent_structure<ParticleInfo>::get_bond_rep(Particle_rep p, Particle_rep q)const
    {
      std::pair<Bond_rep, bool> b = boost::edge(p, q, this->m_graph);
      return std::make_pair(b.second, b.first);
    }
      
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep
    T_Molecular_covalent_structure<ParticleInfo>::get_mirror_bond_rep(Bond_rep u)const
    {
      std::pair<Particle_rep, Particle_rep> p = this->get_particles(u);
      return this->get_bond_rep(p.second, p.first).second; 
    }
      
    template <class ParticleInfo>
    std::pair<bool, typename T_Molecular_covalent_structure<ParticleInfo>::Bond_angle_rep>
    T_Molecular_covalent_structure<ParticleInfo>::get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2)const
    {
      std::pair<Particle_rep, Particle_rep> pb1 = this->get_particles(b_1);
      std::pair<Particle_rep, Particle_rep> pb2 = this->get_particles(b_2);
      if(pb1.second == pb2.first && pb1.first != pb2.second)
	return std::make_pair(true, Bond_angle_rep(b_1, b_2));
      else
	return std::make_pair(false, Bond_angle_rep());
    }
          
    template <class ParticleInfo>
    std::pair<bool, typename T_Molecular_covalent_structure<ParticleInfo>::Torsion_angle_rep>
    T_Molecular_covalent_structure<ParticleInfo>::get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3)const
    {
      std::pair<Particle_rep, Particle_rep> pb1 = this->get_particles(b_1);
      std::pair<Particle_rep, Particle_rep> pb2 = this->get_particles(b_2);
      std::pair<Particle_rep, Particle_rep> pb3 = this->get_particles(b_3);
      if(pb1.second == pb2.first && pb2.second == pb3.first && pb1.first != pb3.second && pb1.first != pb2.second && pb2.first != pb3.second)
	return std::make_pair(true, Torsion_angle_rep(b_1, b_2, b_3));
      else
	return std::make_pair(false, Torsion_angle_rep());
    }

    template <class ParticleInfo>
    int 
    T_Molecular_covalent_structure<ParticleInfo>::get_model_position(Particle_rep p)const
    {
      assert(p < this->m_vertex_to_conformation_pos.size());
      return this->m_vertex_to_conformation_pos[p];
    }
    

    template <class ParticleInfo>
    std::pair<bool,
	      typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep>
    T_Molecular_covalent_structure<ParticleInfo>::find_particle(const ParticleInfo& info)const
    {
      typename Info_map::const_iterator find = this->m_info_map.find(info);
      if(find != this->m_info_map.end())
	return std::make_pair(true, find->second);
      else
	return std::make_pair(false, Particle_rep());
    }
    
    template <class ParticleInfo>
    bool
    T_Molecular_covalent_structure<ParticleInfo>::has_model(Particle_rep p)const
    {
      return this->get_model_position(p) >= 0;
    }
      
    template <class ParticleInfo>
    template <class Conformation>
    typename SBL::Models::T_Conformation_traits<Conformation>::FT
    T_Molecular_covalent_structure<ParticleInfo>::get_x(const Conformation& C, Particle_rep p)const
    {
      assert(this->has_model(p));
      return SBL::Models::T_Conformation_traits<Conformation>::at(C, 3*this->get_model_position(p));
    }

    template <class ParticleInfo>
    template <class Conformation>
    typename SBL::Models::T_Conformation_traits<Conformation>::FT
    T_Molecular_covalent_structure<ParticleInfo>::get_y(const Conformation& C, Particle_rep p)const
    {
      assert(this->has_model(p));
      return SBL::Models::T_Conformation_traits<Conformation>::at(C, 3*this->get_model_position(p)+1);
    }

    template <class ParticleInfo>
    template <class Conformation>
    typename SBL::Models::T_Conformation_traits<Conformation>::FT
    T_Molecular_covalent_structure<ParticleInfo>::get_z(const Conformation& C, Particle_rep p)const
    {
      assert(this->has_model(p));
      return SBL::Models::T_Conformation_traits<Conformation>::at(C, 3*this->get_model_position(p)+2);
    }
    
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep
    T_Molecular_covalent_structure<ParticleInfo>::add_particle(const ParticleInfo& info)
    {
      Particle_rep p = boost::add_vertex(this->m_graph);
      this->m_graph[p] = info;
      //For finding a vertex from its name. Will be later replaced by
      //a hierarchical search with chains / residues for a
      //more efficient search.
      this->m_info_map.insert(std::make_pair(this->m_graph[p], p));
      this->m_vertex_to_conformation_pos.push_back(p);
      return p;
    }

    template <class ParticleInfo>
    std::pair<typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep, bool> 
    T_Molecular_covalent_structure<ParticleInfo>::add_bond(Particle_rep p, Particle_rep q, Bond_type bond_type)
    {
      std::pair<Bond_rep, bool>  b = boost::add_edge(p, q, this->m_graph);
      if(b.second)
	this->m_graph[b.first] = bond_type;
      return b;
    }

    template <class ParticleInfo>
    void
    T_Molecular_covalent_structure<ParticleInfo>::set_particle_position(Particle_rep p, int position)
    {
      this->m_vertex_to_conformation_pos[p] = position;
    }
    

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Particles_iterator
    T_Molecular_covalent_structure<ParticleInfo>::particles_begin(bool with_model)const
    {
      return Particles_iterator(Has_model(this, with_model), boost::vertices(this->m_graph).first, boost::vertices(this->m_graph).second);
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Particles_iterator
    T_Molecular_covalent_structure<ParticleInfo>::particles_end(bool with_model)const
    {
      return Particles_iterator(Has_model(this, with_model), boost::vertices(this->m_graph).second, boost::vertices(this->m_graph).second);
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Bonds_iterator
    T_Molecular_covalent_structure<ParticleInfo>::bonds_begin(bool with_model)const
    {
      return Bonds_iterator(Bonds_iterator_filtered(Has_model(this, with_model), boost::edges(this->m_graph).first, boost::edges(this->m_graph).second), Make_valid(this, with_model));
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Bonds_iterator
    T_Molecular_covalent_structure<ParticleInfo>::bonds_end(bool with_model)const
    {
      return Bonds_iterator(Bonds_iterator_filtered(Has_model(this, with_model), boost::edges(this->m_graph).second, boost::edges(this->m_graph).second), Make_valid(this, with_model));
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Incident_bonds_iterator
    T_Molecular_covalent_structure<ParticleInfo>::incident_bonds_begin(Particle_rep p, bool with_model)const
    {
      return Incident_bonds_iterator(Has_model(this, with_model), boost::out_edges(p, this->m_graph).first, boost::out_edges(p, this->m_graph).second);
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Incident_bonds_iterator
    T_Molecular_covalent_structure<ParticleInfo>::incident_bonds_end(Particle_rep p, bool with_model)const
    {
      return Incident_bonds_iterator(Has_model(this, with_model), boost::out_edges(p, this->m_graph).second, boost::out_edges(p, this->m_graph).second);
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Bond_angles_iterator
    T_Molecular_covalent_structure<ParticleInfo>::bond_angles_begin(bool with_model)const
    {
      return Bond_angles_iterator(Is_valid(this, with_model), Bond_angles_iterator_base::make_begin(*this, with_model), Bond_angles_iterator_base::make_end(*this, with_model));
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Bond_angles_iterator
    T_Molecular_covalent_structure<ParticleInfo>::bond_angles_end(bool with_model)const
    {
      return Bond_angles_iterator(Is_valid(this, with_model), Bond_angles_iterator_base::make_end(*this, with_model), Bond_angles_iterator_base::make_end(*this, with_model));
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Dihedral_angles_iterator
    T_Molecular_covalent_structure<ParticleInfo>::dihedral_angles_begin(bool with_model)const
    {
      return Dihedral_angles_iterator(Is_valid(this, with_model), Dihedral_angles_iterator_base::make_begin(*this, with_model), Dihedral_angles_iterator_base::make_end(*this, with_model));
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Dihedral_angles_iterator
    T_Molecular_covalent_structure<ParticleInfo>::dihedral_angles_end(bool with_model)const
    {
      return Dihedral_angles_iterator(Is_valid(this, with_model), Dihedral_angles_iterator_base::make_end(*this, with_model), Dihedral_angles_iterator_base::make_end(*this, with_model));
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Improper_angles_iterator
    T_Molecular_covalent_structure<ParticleInfo>::improper_angles_begin(bool with_model)const
    {
      return Improper_angles_iterator(Is_valid(this, with_model), Improper_angles_iterator_base::make_begin(*this, with_model), Improper_angles_iterator_base::make_end(*this, with_model));
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure<ParticleInfo>::Improper_angles_iterator
    T_Molecular_covalent_structure<ParticleInfo>::improper_angles_end(bool with_model)const
    {
      return Improper_angles_iterator(Is_valid(this, with_model), Improper_angles_iterator_base::make_end(*this, with_model), Improper_angles_iterator_base::make_end(*this, with_model));
    }

    template <class ParticleInfo>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_covalent_structure<ParticleInfo>:: get_molecules(OutputIterator out)const
    {
      std::vector<int> ccs(boost::num_vertices(this->m_graph));
      //int n = boost::connected_components(this->m_graph, &ccs[0]);
      boost::connected_components(this->m_graph, &ccs[0]);
      std::set<int> indices;
      for(unsigned i = 0; i < ccs.size(); i++)
	if(indices.find(ccs[i]) == indices.end())
	  {
	    indices.insert(ccs[i]);
	    *out = i;
	  }

      return out;
    }

    template <class ParticleInfo>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_covalent_structure<ParticleInfo>::get_particles_in_molecule(Particle_rep p, OutputIterator out)const
    {
      std::vector<int> ccs(boost::num_vertices(this->m_graph));
      // int n = boost::connected_components(this->m_graph, &ccs[0]);
      boost::connected_components(this->m_graph, &ccs[0]);
      int index = ccs[p];

      for(unsigned i = 0; i < ccs.size(); i++)
	if(ccs[i] == index)
	  *out = i;

      return out;
    }

    template <class ParticleInfo>
    template <class InputIterator>
    T_Molecular_covalent_structure<ParticleInfo>
    T_Molecular_covalent_structure<ParticleInfo>::get_sub_structure(InputIterator begin, InputIterator end)
    {
      Self S;
      S.m_graph = this->m_graph.create_subgraph();
      std::vector<Particle_rep> this_to_mol_map(std::distance(begin, end));
      for(InputIterator it = begin; it != end; it++)
	{
	  this_to_mol_map[*it] = boost::add_vertex(*it, S.m_graph);
	  S.m_info_map.insert(std::make_pair(S.m_graph[this_to_mol_map[*it]], this_to_mol_map[*it]));
	  S.m_vertex_to_conformation_pos.push_back(this_to_mol_map[*it]);
	  if(this->has_model(*it))
	    S.set_particle_position(this_to_mol_map[*it], this->get_model_position(*it));
	  else
	    S.set_particle_position(this_to_mol_map[*it], -1);
	}

      return S;
    }

    template <class ParticleInfo>
    T_Molecular_covalent_structure<ParticleInfo>
    T_Molecular_covalent_structure<ParticleInfo>::get_molecule(Particle_rep p)
    {
      std::vector<Particle_rep> particles;
      this->get_particles_in_molecule(p, std::back_inserter(particles));
      return this->get_sub_structure(particles.begin(), particles.end());
    }

    template <class ParticleInfo>
    std::ostream&
    T_Molecular_covalent_structure<ParticleInfo>::print(std::ostream& out)const
    {
      boost::write_graphviz(out, this->m_graph, 
			    Label_writer(&this->m_graph),
			    Label_writer(&this->m_graph));
      return out;
    }

  }//end namespace CSB

}//end namespace SBL

#endif
