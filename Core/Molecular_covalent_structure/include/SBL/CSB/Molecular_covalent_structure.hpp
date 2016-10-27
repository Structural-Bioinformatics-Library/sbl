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

   \li  SBL/GT/Trigonometric_interval_kernel.hpp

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

#ifndef _CGAL_NUMBER_UTILS_H_
#define _CGAL_NUMBER_UTILS_H_
#include <CGAL/number_utils.h>
#endif

#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class ParticleType, class NumberType> class T_Molecular_covalent_structure;

    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure,
       Representation of the covalent structure of a molecular conformation.,

       \details It uses a boost graph for encoding that covalent structure and offers the possibility to access internal and cartesian coordinates of the structure.

       \tparam ParticleType Type of a particle attached to a vertex of the covalent structure.

       \tparam NumberType Number type used for representing coordinates of the particle.
       }
    */
    template <class ParticleType, class NumberType = typename ParticleType::FT>
    class T_Molecular_covalent_structure
    {

      //Types

    public:

      typedef T_Molecular_covalent_structure<ParticleType, NumberType>                                                 Self;

      typedef ParticleType                                                                                 Particle_type;
  
      typedef NumberType                                                                                   FT; 

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, ParticleType, FT> Covalent_structure_graph;
      
      typedef boost::graph_traits<Covalent_structure_graph>                                                Covalent_structure_graph_traits;

      typedef typename Covalent_structure_graph_traits::vertex_descriptor                                  Particle_rep;

      typedef typename Covalent_structure_graph_traits::edge_descriptor                                    Bond_rep;

      typedef typename boost::tuple<Bond_rep, Bond_rep>                                                    Bond_angle_rep;
      
      typedef typename boost::tuple<Bond_rep, Bond_rep, Bond_rep>                                          Torsion_angle_rep;

      typedef typename Covalent_structure_graph_traits::vertex_iterator                                    Particles_iterator;

      typedef typename Covalent_structure_graph_traits::edge_iterator                                      Bonds_iterator;

      typedef typename Covalent_structure_graph_traits::out_edge_iterator                                  Incident_bonds_iterator;

      class Bond_angles_iterator;

      class Torsion_angles_iterator;

      //! \name Attributes
      //! @{

    private:

      Covalent_structure_graph m_graph;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Builds an empty covalent structure.
      inline T_Molecular_covalent_structure(void);

      //! Builds a covalent structure from a range of particles and, if is_path is true, links the particles in a path in the order of the range.
      template <class InputIterator>
      inline T_Molecular_covalent_structure(InputIterator begin, InputIterator end, bool is_path);

      //! Builds a covalent structure from a range of coordinates for particles of given dimension and, if is_path is true, links the particles in a path in the order of the range.
      template <class InputIterator>
      inline T_Molecular_covalent_structure(InputIterator begin, InputIterator end, unsigned dimension, bool is_path);

      //! @}
      //! \name Accessors
      //! @{

    public:

      inline unsigned get_number_of_particles(void)const;

      inline unsigned get_number_of_bonds(void)const;

      inline const Particle_type& get_particle(Particle_rep p)const;
      
      inline std::pair<Particle_rep, Particle_rep> get_particles(Bond_rep b)const;
      
      inline Particle_rep get_particle_rep(Bond_rep b, unsigned i)const;
      
      inline Particle_rep get_particle_rep(Bond_angle_rep b, unsigned i)const;
      
      inline Particle_rep get_particle_rep(Torsion_angle_rep b, unsigned i)const;
      
      inline std::pair<bool, Bond_rep> get_bond_rep(Particle_rep p, Particle_rep q)const;
      
      inline Bond_rep get_mirror_bond_rep(Bond_rep u)const;
      
      inline std::pair<bool, Bond_angle_rep> get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2)const;
      
      inline std::pair<bool, Torsion_angle_rep> get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3)const;
      
      //! @}
      //! \name Modifiers
      //! @{

    public:

      inline Particle_rep add_particle(const Particle_type& p);

      inline std::pair<Bond_rep, bool> add_bond(Particle_rep p, Particle_rep q);
	
      //! @}
      //! \name Traversal
      //! @{

    public:

      inline Particles_iterator particles_begin(void)const;

      inline Particles_iterator particles_end(void)const;

      inline Bonds_iterator bonds_begin(void)const;

      inline Bonds_iterator bonds_end(void)const;

      inline Incident_bonds_iterator incident_bonds_begin(Particle_rep p)const;

      inline Incident_bonds_iterator incident_bonds_end(Particle_rep p)const;

      //! Iterate over the bond angles (u, v, w) so that so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
      inline Bond_angles_iterator bond_angles_begin(void)const;

      //! Iterate over the bond angles (u, v, w) so that so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
      inline Bond_angles_iterator bond_angles_end(void)const;

      //! Iterate over the torsion angles (u, v, w, t) so that so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
      inline Torsion_angles_iterator torsion_angles_begin(void)const;

      //! Iterate over the torsion angles (u, v, w, t) so that so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
      inline Torsion_angles_iterator torsion_angles_end(void)const;
	
      //! @}
      //! \name Internal calculations
      //! @{
  
    private:

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dx(Particle_rep p, Particle_rep q)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dx(Bond_rep u)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dy(Particle_rep p, Particle_rep q)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dy(Bond_rep u)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dz(Particle_rep p, Particle_rep q)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dz(Bond_rep u)const;

      //Given four particles at i, i+1, j and j+1, get the dot product
      //between the vectors (i, i+1) and (j, j+1)
      inline FT get_dot_product(Bond_rep u, Bond_rep v)const;

      //Get the x coordinate of the cross product of the vectors (i, i+1) and (j, j+1).
      inline FT get_x_cross_product(Bond_rep u, Bond_rep v)const;

      //Get the y coordinate of cross product of the vectors (i, i+1) and (j, j+1).
      inline FT get_y_cross_product(Bond_rep u, Bond_rep v)const;

      //Get the z coordinate of the cross product of the vectors (i, i+1) and (j, j+1).
      inline FT get_z_cross_product(Bond_rep u, Bond_rep v)const;

      //Get the squared norm of the cross product of the vectors (i, i+1) and (j, j+1).
      inline FT get_squared_norm_of_cross_product(Bond_rep u, Bond_rep v)const;

      inline FT get_angle_from_signed_squared_cosine(const FT& squared_cosine)const;
      
      //! @}
      //! \name Internal coordinates
      //! @{

    public:

      //Get the squared distance between the ith and jth particle of the input conformation.
      inline FT get_squared_distance(Particle_rep p, Particle_rep q)const;

      //Get the distance between the ith and jth particle of the input conformation.
      inline FT get_distance(Particle_rep p, Particle_rep q)const;
      
      //Get the squared cosine of the bond angle designed by particles
      //(i, i+1, i+2). Since the square remove the sign, we add it to
      //remember the orientation. Note also that for bond angle, the
      //sign is always negative.
      inline FT get_signed_squared_cosine_of_bond_angle(const Bond_angle_rep& b)const;

      //Get the bond angle designed by particles (i, i+1, i+2).
      inline FT get_bond_angle(const Bond_angle_rep& b)const;

      //Get the squared sine of the torsion angle designed by
      //particles (i, i+1, i+2, i+3). Since the square remove the
      //sign, we add it to remember the orientation.
      inline FT get_signed_squared_cosine_of_torsion_angle(const Torsion_angle_rep& b)const;

      inline CGAL::Sign get_sign_of_torsion_angle(const Torsion_angle_rep& b)const;
      
      //Get the torsion angle designed by particles (i, i+1, i+2, i+3).
      inline FT get_torsion_angle(const Torsion_angle_rep& b)const;
        
      //! @}
      //! \name Approximate internal coordinates
      //! @{
      
    public:

      template <class OutputIterator>
      inline OutputIterator get_bond_distances(OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_bond_angles(OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_torsion_angles(OutputIterator out)const;

      //! @}
      //! \name Exact internal coordinates
      //! @{
        
    public:

      template <class OutputIterator>
      inline OutputIterator get_squared_bond_distances(OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_signed_squared_cosine_of_bond_angles(OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_signed_squared_cosine_of_torsion_angles(OutputIterator out)const;
      
      //! @}
  
    };//end class T_Molecular_covalent_structure

    //Implementation

    template <class ParticleType, class NumberType>
    class T_Molecular_covalent_structure<ParticleType, NumberType>::Bond_angles_iterator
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
	
    public:
	
      Bond_angles_iterator(const Bond_angles_iterator& it)
	: m_C(it.m_C),
	  m_p_it(it.m_p_it),
	  m_lbond_it(it.m_lbond_it),
	  m_rbond_it(it.m_rbond_it),
	  m_ebond_it(it.m_ebond_it),
	  m_end_it(it.m_end_it)
      {}
	
      Bond_angles_iterator(const Self* C, const Particles_iterator& p_it, const Particles_iterator& end_it)
	: m_C(C),
	  m_p_it(p_it),
	  m_end_it(end_it)
      {}
	
      Bond_angles_iterator& operator=(const Bond_angles_iterator& it)
      {
	this->m_C = it.m_C;
	this->m_p_it = it.m_p_it;
	this->m_lbond_it = it.m_lbond_it;
	this->m_rbond_it = it.m_rbond_it;
	this->m_ebond_it = it.m_ebond_it;
	this->m_end_it = it.m_end_it;
	return *this;
      }

      static Bond_angles_iterator make_begin(const Self& C)
      {
	Bond_angles_iterator it(&C, C.particles_begin(), C.particles_end());

	//Find the first particle with at least two neighbors.
	while(it.m_p_it != it.m_end_it &&
	      boost::degree(*it.m_p_it, C.m_graph) < 2)
	  it.m_p_it++;

	if(it.m_p_it == it.m_end_it)
	  return it;
	
	it.m_ebond_it = C.incident_bonds_end(*it.m_p_it);
	it.m_lbond_it = C.incident_bonds_begin(*it.m_p_it);
	it.m_rbond_it = it.m_lbond_it;
	it.m_rbond_it++;

	return it;
      }

      static Bond_angles_iterator make_end(const Self& C)
      {
	return Bond_angles_iterator(&C, C.particles_end(), C.particles_end());
      }
	  
      bool operator==(const Bond_angles_iterator& it)
      {
	return (this->m_p_it == this->m_end_it && it.m_p_it == it.m_end_it) || (this->m_p_it == it.m_p_it && this->m_lbond_it == it.m_lbond_it && this->m_rbond_it == it.m_rbond_it);
      }
	
      bool operator!=(const Bond_angles_iterator& it)
      {
	return (this->m_p_it != this->m_end_it || it.m_p_it != it.m_end_it) && (this->m_p_it != it.m_p_it || this->m_lbond_it != it.m_lbond_it || this->m_rbond_it != it.m_rbond_it);
      }
	
      Bond_angles_iterator& operator++()
      {
	//If already at the end, do nothing
	if(this->m_p_it == this->m_end_it)
	  return *this;

	//Otherwise, increments the right bond :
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
	this->m_ebond_it = this->m_C->incident_bonds_end(*this->m_p_it);
	this->m_lbond_it = this->m_C->incident_bonds_begin(*this->m_p_it);
	this->m_rbond_it = this->m_lbond_it;
	this->m_rbond_it++;  
	
	return *this;	   
      }
	
      friend Bond_angles_iterator& operator++(Bond_angles_iterator& it, int)
      {
	return ++it;
      }
      reference operator*() const
      {
	return Bond_angle_rep(this->m_C->get_mirror_bond_rep(*this->m_lbond_it), *this->m_rbond_it);
      }
    };//end class Bond_angles_iterator

    template <class ParticleType, class NumberType>
    class T_Molecular_covalent_structure<ParticleType, NumberType>::Torsion_angles_iterator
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
	
    public:
	
      Torsion_angles_iterator(const Torsion_angles_iterator& it)
	: m_C(it.m_C),
	  m_bond_it(it.m_bond_it),
	  m_lbond_it(it.m_lbond_it),
	  m_rbond_it(it.m_rbond_it),
	  m_elbond_it(it.m_elbond_it),
	  m_erbond_it(it.m_erbond_it),
	  m_end_it(it.m_end_it)
      {}
	
      Torsion_angles_iterator(const Self* C, const Bonds_iterator& bond_it, const Bonds_iterator& end_it)
	: m_C(C),
	  m_bond_it(bond_it),
	  m_end_it(end_it)
      {}
	
      Torsion_angles_iterator& operator=(const Torsion_angles_iterator& it)
      {
	this->m_C = it.m_C;
	this->m_bond_it = it.m_bond_it;
	this->m_lbond_it = it.m_lbond_it;
	this->m_rbond_it = it.m_rbond_it;
	this->m_elbond_it = it.m_elbond_it;
	this->m_erbond_it = it.m_erbond_it;
	this->m_end_it = it.m_end_it;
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

      Torsion_angles_iterator& set_valid_central_bond(void)
      {
	while(!this->is_valid_central_bond())
	  this->m_bond_it++;

	return *this;
      }

      Torsion_angles_iterator& set_next_central_bond(void)
      {
	do
	  {
	    this->m_bond_it++;
	  }
	while(!this->is_valid_central_bond());

	return *this;
      }

      bool is_valid_left_bond(void)const
      {
	return this->m_lbond_it == this->m_elbond_it ||
	  boost::target(*this->m_lbond_it, this->m_C->m_graph) != boost::target(*this->m_bond_it, this->m_C->m_graph);
      }

      Torsion_angles_iterator& set_valid_left_bond(void)
      {
	while(!this->is_valid_left_bond())
	  this->m_lbond_it++;

	return *this;
      }

      Torsion_angles_iterator& set_next_left_bond(void)
      {
	do
	  {
	    this->m_lbond_it++;
	  }
	while(!this->is_valid_left_bond());

	return *this;
      }

      bool is_valid_right_bond(void)const
      {
	return this->m_rbond_it == this->m_erbond_it ||
	  (boost::target(*this->m_rbond_it, this->m_C->m_graph) != boost::source(*this->m_bond_it, this->m_C->m_graph) &&
	   boost::target(*this->m_rbond_it, this->m_C->m_graph) != boost::target(*this->m_lbond_it, this->m_C->m_graph));
      }

      Torsion_angles_iterator& set_valid_right_bond(void)
      {
	while(!this->is_valid_right_bond())
	  this->m_rbond_it++;

	return *this;
      }

      Torsion_angles_iterator& set_next_right_bond(void)
      {
	do
	  {
	    this->m_rbond_it++;
	  }
	while(!this->is_valid_right_bond());

	return *this;
      }

      Torsion_angles_iterator& init_r_bond(void)
      {
	if(this->m_lbond_it == this->m_elbond_it)
	  return *this;
	
	this->m_erbond_it = this->m_C->incident_bonds_end(boost::target(*this->m_bond_it, this->m_C->m_graph));
	this->m_rbond_it = this->m_C->incident_bonds_begin(boost::target(*this->m_bond_it, this->m_C->m_graph));
	this->set_valid_right_bond();

	return *this;
      }

      Torsion_angles_iterator& init_lr_bonds(void)
      {
	this->m_elbond_it = this->m_C->incident_bonds_end(boost::source(*this->m_bond_it, this->m_C->m_graph));
	this->m_lbond_it = this->m_C->incident_bonds_begin(boost::source(*this->m_bond_it, this->m_C->m_graph));
	this->set_valid_left_bond();

	return this->init_r_bond();
      }
      
    public:

      static Torsion_angles_iterator make_begin(const Self& C)
      {
	Torsion_angles_iterator it(&C, C.bonds_begin(), C.bonds_end());

	//Find the first bond for which each particle has at least two neighbors.
	it.set_valid_central_bond();

	if(it.m_bond_it == it.m_end_it)
	  return it;

	it.init_lr_bonds();
			
	return it;
      }

      static Torsion_angles_iterator make_end(const Self& C)
      {
	return Torsion_angles_iterator(&C, C.bonds_end(), C.bonds_end());
      }
	  
      bool operator==(const Torsion_angles_iterator& it)
      {
	return (this->m_bond_it == this->m_end_it && it.m_bond_it == it.m_end_it) || (this->m_bond_it == it.m_bond_it && this->m_lbond_it == it.m_lbond_it && this->m_rbond_it == it.m_rbond_it);
      }
	
      bool operator!=(const Torsion_angles_iterator& it)
      {
	return (this->m_bond_it != this->m_end_it || it.m_bond_it != it.m_end_it) && (this->m_bond_it != it.m_bond_it || this->m_lbond_it != it.m_lbond_it || this->m_rbond_it != it.m_rbond_it);
      }
	
      Torsion_angles_iterator& operator++()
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

	return *this;	   
      }
	
      friend Torsion_angles_iterator& operator++(Torsion_angles_iterator& it, int)
      {
	return ++it;
      }
      reference operator*() const
      {
	return Torsion_angle_rep(this->m_C->get_mirror_bond_rep(*this->m_lbond_it), *this->m_bond_it, *this->m_rbond_it);
      }
    };//end class Torsion_angles_iterator

    template <class ParticleType, class NumberType>
    T_Molecular_covalent_structure<ParticleType, NumberType>::T_Molecular_covalent_structure(void)
    {

    }

    template <class ParticleType, class NumberType>
    template <class InputIterator>
    T_Molecular_covalent_structure<ParticleType, NumberType>::T_Molecular_covalent_structure(InputIterator begin, InputIterator end, bool is_path)
    {
      for(InputIterator it = begin; it != end; it++)
	this->add_particle(*it);
      
      if(is_path)
	for(Particles_iterator it = this->particles_begin(); it != this->particles_end(); it++)
	  {
	    Particles_iterator jt = it;
	    jt++;
	    this->add_bond(*it, *jt);
	  }
    }

    template<class ParticleType, class NumberType>
    template <class InputIterator>
    T_Molecular_covalent_structure<ParticleType, NumberType>::T_Molecular_covalent_structure(InputIterator begin, InputIterator end, unsigned dimension, bool is_path)
    {
      assert(dimension == 3);
      
      InputIterator it = begin;
      while(it != end)
	{
	  std::vector<FT> coordinates;
	  for(unsigned i = 0; i < dimension; i++)
	    {
	      coordinates.push_back(*it);it++;
	    }
	  this->add_particle(Particle_rep(coordinates[0], coordinates[1], coordinates[2]));  
	}
      
      if(is_path)
	for(Particles_iterator it = this->particles_begin(); it != this->particles_end(); it++)
	  {
	    Particles_iterator jt = it;
	    jt++;
	    this->add_bond(*it, *jt);
	  }
    }

    template <class ParticleType, class NumberType>
    unsigned
    T_Molecular_covalent_structure<ParticleType, NumberType>::
    get_number_of_particles(void)const
    {
      return boost::num_vertices(this->m_graph);
    }

    template <class ParticleType, class NumberType>
    unsigned
    T_Molecular_covalent_structure<ParticleType, NumberType>::
    get_number_of_bonds(void)const
    {
      return boost::num_edges(this->m_graph);
    }
    
    template <class ParticleType, class NumberType>
    const typename T_Molecular_covalent_structure<ParticleType, NumberType>::Particle_type&
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_particle(Particle_rep p)const
    {
      return this->m_graph[p];
    }

    template <class ParticleType, class NumberType>
    std::pair<typename T_Molecular_covalent_structure<ParticleType, NumberType>::Particle_rep,
	      typename T_Molecular_covalent_structure<ParticleType, NumberType>::Particle_rep>
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_particles(Bond_rep b)const
    {
      return std::make_pair(boost::source(b, this->m_graph), boost::target(b, this->m_graph));
    }
      
      
    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Particle_rep
    T_Molecular_covalent_structure<ParticleType, NumberType>::
    get_particle_rep(Bond_rep b, unsigned i)const
    {
      assert(i < 2);
      if(i == 0)
	return boost::source(b, this->m_graph);
      else
	return boost::target(b, this->m_graph);
    }
      
    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Particle_rep
    T_Molecular_covalent_structure<ParticleType, NumberType>::
    get_particle_rep(Bond_angle_rep b, unsigned i)const
    {
      assert(i < 3);
      switch(i)
	{
	case 0 : return boost::source(boost::get<0>(b), this->m_graph); break;
	case 1 : return boost::target(boost::get<0>(b), this->m_graph); break;
	case 2 : return boost::target(boost::get<1>(b), this->m_graph); break;
	default: assert(false);
	}
    }
      
    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Particle_rep
    T_Molecular_covalent_structure<ParticleType, NumberType>::
    get_particle_rep(Torsion_angle_rep b, unsigned i)const
    {
      assert(i < 4);
      switch(i)
	{
	case 0 : return boost::source(boost::get<0>(b), this->m_graph); break;
	case 1 : return boost::target(boost::get<0>(b), this->m_graph); break;
	case 2 : return boost::target(boost::get<1>(b), this->m_graph); break;
	case 3 : return boost::target(boost::get<2>(b), this->m_graph); break;
	default: assert(false);
	}
    }
    
    template <class ParticleType, class NumberType>
    std::pair<bool ,typename T_Molecular_covalent_structure<ParticleType, NumberType>::Bond_rep>
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_bond_rep(Particle_rep p, Particle_rep q)const
    {
      std::pair<Bond_rep, bool> b = boost::edge(p, q, this->m_graph);
      return std::make_pair(b.second, b.first);
    }
      
    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Bond_rep
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_mirror_bond_rep(Bond_rep u)const
    {
      std::pair<Particle_rep, Particle_rep> p = this->get_particles(u);
      return this->get_bond_rep(p.second, p.first).second; 
    }
      
    template <class ParticleType, class NumberType>
    std::pair<bool, typename T_Molecular_covalent_structure<ParticleType, NumberType>::Bond_angle_rep>
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2)const
    {
      std::pair<Particle_rep, Particle_rep> pb1 = this->get_particles(b_1);
      std::pair<Particle_rep, Particle_rep> pb2 = this->get_particles(b_2);
      if(pb1.second == pb2.first && pb1.first != pb2.second)
	return std::make_pair(true, Bond_angle_rep(b_1, b_2));
      else
	return std::make_pair(false, Bond_angle_rep());
    }
          
    template <class ParticleType, class NumberType>
    std::pair<bool, typename T_Molecular_covalent_structure<ParticleType, NumberType>::Torsion_angle_rep>
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3)const
    {
      std::pair<Particle_rep, Particle_rep> pb1 = this->get_particles(b_1);
      std::pair<Particle_rep, Particle_rep> pb2 = this->get_particles(b_2);
      std::pair<Particle_rep, Particle_rep> pb3 = this->get_particles(b_3);
      if(pb1.second == pb2.first && pb2.second == pb3.first && pb1.first != pb3.second && pb1.first != pb2.second && pb2.first != pb3.second)
	return std::make_pair(true, Torsion_angle_rep(b_1, b_2, b_3));
      else
	return std::make_pair(false, Torsion_angle_rep());
    }
      
    
    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Particle_rep
    T_Molecular_covalent_structure<ParticleType, NumberType>::add_particle(const Particle_type& p)
    {
      return boost::add_vertex(p, this->m_graph);
    }

    template <class ParticleType, class NumberType>
    std::pair<typename T_Molecular_covalent_structure<ParticleType, NumberType>::Bond_rep, bool> 
    T_Molecular_covalent_structure<ParticleType, NumberType>::add_bond(Particle_rep p, Particle_rep q)
    {
      return boost::add_edge(p, q, this->m_graph);
    }
    

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Particles_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::particles_begin(void)const
    {
      return boost::vertices(this->m_graph).first;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Particles_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::particles_end(void)const
    {
      return boost::vertices(this->m_graph).second;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Bonds_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::bonds_begin(void)const
    {
      return boost::edges(this->m_graph).first;

    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Bonds_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::bonds_end(void)const
    {
      return boost::edges(this->m_graph).second;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Incident_bonds_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::incident_bonds_begin(Particle_rep p)const
    {
      return boost::out_edges(p, this->m_graph).first;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Incident_bonds_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::incident_bonds_end(Particle_rep p)const
    {
      return boost::out_edges(p, this->m_graph).second;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Bond_angles_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::bond_angles_begin(void)const
    {
      return Bond_angles_iterator::make_begin(*this);
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Bond_angles_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::bond_angles_end(void)const
    {
      return Bond_angles_iterator::make_end(*this);
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Torsion_angles_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::torsion_angles_begin(void)const
    {
      return Torsion_angles_iterator::make_begin(*this);
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::Torsion_angles_iterator
    T_Molecular_covalent_structure<ParticleType, NumberType>::torsion_angles_end(void)const
    {
      return Torsion_angles_iterator::make_end(*this);
    }
      
    template <class ParticleType, class NumberType>
    template <class OutputIterator>
    OutputIterator T_Molecular_covalent_structure<ParticleType, NumberType>::get_bond_distances(OutputIterator out)const
    {
      *out = 0;
      for(Bonds_iterator it = this->bonds_begin(); it != this->bonds_end(); it++)
	{
	  std::pair<Particle_rep, Particle_rep> p = this->get_particles(*it);
	  *out = this->get_distance(p.first, p.second);
	}
	
      return out;
    }

    template <class ParticleType, class NumberType>
    template <class OutputIterator>
    OutputIterator T_Molecular_covalent_structure<ParticleType, NumberType>::get_bond_angles(OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      for(Bond_angles_iterator it = this->bond_angles_begin(); it != this->bond_angles_end(); it++)
	*out = this->get_bond_angle(*it);
	    	
      return out;
    }

    template <class ParticleType, class NumberType>
    template <class OutputIterator>
    OutputIterator T_Molecular_covalent_structure<ParticleType, NumberType>::get_torsion_angles(OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      *out = 0;
      for(Torsion_angles_iterator it = this->torsion_angles_begin(); it != this->torsion_angles_end(); it++)
	*out = this->get_torsion_angle(*it);
      return out;
    }

    template <class ParticleType, class NumberType>
    template <class OutputIterator>
    OutputIterator T_Molecular_covalent_structure<ParticleType, NumberType>::get_squared_bond_distances(OutputIterator out)const
    {
      *out = 0;
      for(Bonds_iterator it = this->bonds_begin(); it != this->bonds_end(); it++)
	{
	  std::pair<Particle_rep, Particle_rep> p = this->get_particles(*it);
	  *out = this->get_squared_distance(p.first, p.second);
	}
	
      return out;

    }

    template <class ParticleType, class NumberType>
    template <class OutputIterator>
    OutputIterator T_Molecular_covalent_structure<ParticleType, NumberType>::get_signed_squared_cosine_of_bond_angles(OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      for(Bond_angles_iterator it = this->bond_angles_begin(); it != this->bond_angles_end(); it++)
	*out = this->get_signed_squared_cosine_of_bond_angle(*it);
      return out;
    }

    template <class ParticleType, class NumberType>
    template <class OutputIterator>
    OutputIterator T_Molecular_covalent_structure<ParticleType, NumberType>::get_signed_squared_cosine_of_torsion_angles(OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      *out = 0;
      for(Torsion_angles_iterator it = this->torsion_angles_begin(); it != this->torsion_angles_end(); it++)
	*out = this->get_signed_squared_cosine_of_torsion_angle(*it);
      return out;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_dx(Particle_rep p, Particle_rep q)const
    {
      return this->get_particle(q).x() - this->get_particle(p).x();
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_dx(Bond_rep u)const
    {
      std::pair<Particle_rep, Particle_rep> p = this->get_particles(u);
      return this->get_dx(p.first, p.second);
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_dy(Particle_rep p, Particle_rep q)const
    {
      return this->get_particle(q).y() - this->get_particle(p).y();
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_dy(Bond_rep u)const
    {
      std::pair<Particle_rep, Particle_rep> p = this->get_particles(u);
      return this->get_dy(p.first, p.second);
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_dz(Particle_rep p, Particle_rep q)const
    {
      return this->get_particle(q).z() - this->get_particle(p).z();
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_dz(Bond_rep u)const
    {
      std::pair<Particle_rep, Particle_rep> p = this->get_particles(u);
      return this->get_dz(p.first, p.second);
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_squared_distance(Particle_rep p, Particle_rep q)const
    {
      FT dx = this->get_dx(p, q);
      FT dy = this->get_dy(p, q);
      FT dz = this->get_dz(p, q);
      return dx*dx + dy*dy + dz*dz;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_distance(Particle_rep p, Particle_rep q)const
    {
      return CGAL::sqrt(this->get_squared_distance(p, q));
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_dot_product(Bond_rep u, Bond_rep v)const
    {
      FT dxu = this->get_dx(u);
      FT dyu = this->get_dy(u);
      FT dzu = this->get_dz(u);
      FT dxv = this->get_dx(v);
      FT dyv = this->get_dy(v);
      FT dzv = this->get_dz(v);
      return dxu*dxv + dyu*dyv + dzu*dzv;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_x_cross_product(Bond_rep u, Bond_rep v)const
    {
      FT dyu = this->get_dy(u);
      FT dzu = this->get_dz(u);
      FT dyv = this->get_dy(v);
      FT dzv = this->get_dz(v);
      return dyu*dzv - dyv*dzu;  
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_y_cross_product(Bond_rep u, Bond_rep v)const
    {
      FT dxu = this->get_dx(u);
      FT dzu = this->get_dz(u);
      FT dxv = this->get_dx(v);
      FT dzv = this->get_dz(v);
      return dxv*dzu - dxu*dzv;  
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_z_cross_product(Bond_rep u, Bond_rep v)const
    {
      FT dxu = this->get_dx(u);
      FT dyu = this->get_dy(u);
      FT dxv = this->get_dx(v);
      FT dyv = this->get_dy(v);
      return dxu*dyv - dxv*dyu;  
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_squared_norm_of_cross_product(Bond_rep u, Bond_rep v)const
    {
      FT dot_product_uu = this->get_dot_product(u, u);
      FT dot_product_vv = this->get_dot_product(v, v);
      FT dot_product_uv = this->get_dot_product(u, v);
      return dot_product_uu*dot_product_vv - dot_product_uv*dot_product_uv;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_angle_from_signed_squared_cosine(const FT& squared_cosine)const
    {
      CGAL::Sign sign = CGAL::sign(squared_cosine);
      FT double_angle_cosine = 2*CGAL::abs(squared_cosine) - 1;
      FT angle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
      if(sign == CGAL::NEGATIVE)
	angle = CGAL_PI - angle;
      return angle;
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_signed_squared_cosine_of_bond_angle(const Bond_angle_rep& b)const
    {
      Bond_rep u = boost::get<0>(b);
      Bond_rep v = boost::get<1>(b);
      
      FT dot_product_uu = this->get_dot_product(u, u);
      FT dot_product_vv = this->get_dot_product(v, v);
      FT dot_product_uv = this->get_dot_product(u, v);

      //Note that sign of the cosine of the bond angle is removed with the square operation. We add the sign here to remember it.
      return -CGAL::sign(dot_product_uv)*dot_product_uv*dot_product_uv/(dot_product_uu*dot_product_vv);
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>:: get_bond_angle(const Bond_angle_rep& b)const
    {
      return this->get_angle_from_signed_squared_cosine(this->get_signed_squared_cosine_of_bond_angle(b));
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_signed_squared_cosine_of_torsion_angle(const Torsion_angle_rep& b)const
    {  
      //I denote u(i, i+1), v(i+1, i+2) and w(i+2, i+3).
      Bond_rep u = boost::get<0>(b);
      Bond_rep v = boost::get<1>(b);
      Bond_rep w = boost::get<2>(b);

      FT x_normal_uv = this->get_x_cross_product(u, v);
      FT y_normal_uv = this->get_y_cross_product(u, v);
      FT z_normal_uv = this->get_z_cross_product(u, v);

      FT x_normal_vw = this->get_x_cross_product(v, w);
      FT y_normal_vw = this->get_y_cross_product(v, w);
      FT z_normal_vw = this->get_z_cross_product(v, w);

      FT dot_product_uv_vw = x_normal_uv*x_normal_vw + y_normal_uv*y_normal_vw + z_normal_uv*z_normal_vw;
      FT dot_product_uv_uv = x_normal_uv*x_normal_uv + y_normal_uv*y_normal_uv + z_normal_uv*z_normal_uv;
      FT dot_product_vw_vw = x_normal_vw*x_normal_vw + y_normal_vw*y_normal_vw + z_normal_vw*z_normal_vw;

      
      return CGAL::sign(dot_product_uv_vw)*dot_product_uv_vw*dot_product_uv_vw/(dot_product_uv_uv*dot_product_vw_vw);
    }

    template <class ParticleType, class NumberType>
    CGAL::Sign
    T_Molecular_covalent_structure<ParticleType, NumberType>::get_sign_of_torsion_angle(const Torsion_angle_rep& b)const
    {
      //ADAPTED FROM Wales; original text is:
  
      // angle is returned in the range 0 to Pi.  dummy should take the
      // opposite sign from the dihedral angle. Negative values of the
      // dihedral should be subtracted from 2*pi.  This is only necessary
      // when the potential contains cos(phi+pi/4) terms because the
      // gradient is discontinuous when phi goes through pi for such terms
      // if phi is restricted to 0 < phi < pi.

      //FROM Tom
  
      //I use a slightly different calculation in order to obtain a
      //squared cosine for rational representation of internal coordinates
      //(I use dot product of normals, computed from cross products of uXv
      //and vXw). Here the trouble is that we loose the orientation of the
      //angle, so that this dummy thing allows to sign the angle
      //correctly.

      //I denote u(i, i+1), v(i+1, i+2) and w(i+2, i+3).
      Bond_rep u = boost::get<0>(b);
      Bond_rep v = boost::get<1>(b);
      Bond_rep w = boost::get<2>(b);
      FT dummy =
	this->get_dx(w)*(-this->get_dy(u)*this->get_dz(v) + this->get_dy(v)*this->get_dz(u)) +  
	this->get_dy(w)*(-this->get_dx(v)*this->get_dz(u) + this->get_dx(u)*this->get_dz(v)) +   
	this->get_dz(w)*(-this->get_dx(u)*this->get_dy(v) + this->get_dx(v)*this->get_dy(u));

      return -CGAL::sign(dummy);
    }

    template <class ParticleType, class NumberType>
    typename T_Molecular_covalent_structure<ParticleType, NumberType>::FT
    T_Molecular_covalent_structure<ParticleType, NumberType>:: get_torsion_angle(const Torsion_angle_rep& b)const
    {
      FT angle = this->get_angle_from_signed_squared_cosine(this->get_signed_squared_cosine_of_torsion_angle(b));

      return this->get_sign_of_torsion_angle(b) * angle;
    }

  }//end namespace CSB

}//end namespace SBL

#endif
