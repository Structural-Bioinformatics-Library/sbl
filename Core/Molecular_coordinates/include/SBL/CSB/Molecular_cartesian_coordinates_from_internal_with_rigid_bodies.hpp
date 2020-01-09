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
// Author(s)     : Timothée O'Donnell
//		   Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//


#ifndef _SBL_CSB_MOLECULAR_CARTESIAN_COORDINATES_FROM_INTERNAL_WITH_RIGID_BODIES_HPP_
#define _SBL_CSB_MOLECULAR_CARTESIAN_COORDINATES_FROM_INTERNAL_WITH_RIGID_BODIES_HPP_

/**
   \file Molecular_cartesian_coordinates_from_internal_with_rigid_bodies.hpp
   \brief Computes the cartesian coordinates from a set of internal coordinates, the covalent structure of a molecule, and rigid bodies.
   \author Timothée O'Donnell and Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 

   \li  SBL/GT/Trigonometric_interval_kernel.hpp

   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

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

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class ConformationType, class CovalentStructure> class T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies;

    /**
       \sbl_add_package_main_class{Molecular_coordinates, T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies,
       Computes the cartesian coordinates from a set of internal coordinates\, the covalent structure of a molecule\, and rigid bodies.,

       \details  Computes the cartesian coordinates from a set of internal coordinates\, the covalent structure of a molecule\, and rigid bodies.

       \tparam ConformationType Representation of the output conformation with cartesian coordinates.

       \tparam CovalentStructure Graph representing the covalent structure of a conformation.
       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies
    {

      //Types

    public:

      typedef T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies
      <ConformationType, CovalentStructure>                                                                Self;

      typedef CovalentStructure                                                                            Covalent_structure;

      typedef SBL::Models::T_Conformation_traits<ConformationType>                                         Conformation_traits;
      
      typedef typename Conformation_traits::FT                                                             FT;
      
      typedef typename Covalent_structure::Particle_rep                                                    Particle_rep;
      
      typedef std::vector<Particle_rep> 			           	                           Rigid_body;
      
      typedef std::vector<Particle_rep>                                                                    Context;

    private:
      
      typedef typename Covalent_structure::Bond_rep                                                        Bond_rep;
      
      typedef typename Covalent_structure::Bond_angle_rep                                                  Bond_angle_rep;
      
      typedef typename Covalent_structure::Torsion_angle_rep                                               Torsion_angle_rep;
      
      typedef typename Covalent_structure::Particles_iterator                                              Particles_iterator;
      
      typedef typename Covalent_structure::Bonds_iterator                                                  Bonds_iterator;
      
      typedef typename Covalent_structure::Bond_angles_iterator                                            Bond_angles_iterator;
      
      typedef typename Covalent_structure::Dihedral_angles_iterator                                        Dihedral_angles_iterator;
      
      typedef typename Covalent_structure::Incident_bonds_iterator                                         Incident_bonds_iterator;
      
      typedef typename std::vector<Context>::const_iterator                                                Context_iterator;
      
      typedef typename std::vector<Particle_rep>::const_iterator                                           Particle_iterator;
      
    private:

      class Context_and_particles_for_embedding;
      
      //! @}
      //! \name Attributes
      //! @{

    private:

      const Covalent_structure&           m_S;

      std::vector<Rigid_body>             m_rigid_bodies;

      Context                             m_context;

      Particle_rep                        m_p;
      
      Context_and_particles_for_embedding m_swo;

      bool                                m_has_changed;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Builds an empty covalent structure.
      inline T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies(const Covalent_structure& S);
      
      //! @}
      //! \name Building coordinates
      //! @{
  
    private:

      //Set the cartesian coordinates of the first particle of C
      inline void set_coordinates_0(const CovalentStructure& S, std::vector<FT>& Conf,Particle_rep A)const;
      
      //Set the cartesian coordinates of the second particle of C
      template < class DistanceMap>
      inline void set_coordinates_1(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const Context& A, Particle_rep B)const;
      
      //Set the cartesian coordinates of the third particle of C
      template < class DistanceMap, class BondAngleMap>
      inline void set_coordinates_2(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const Context& AB, Particle_rep C)const;
      
      //Set the cartesian coordinates of a particle given three others
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      inline void set_coordinates_n(const CovalentStructure& S, std::vector<FT>& Conf, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,  Particle_rep particleD, const Context& ABC)const;
      
      inline FT& get_x(std::vector<FT>& C, unsigned pos)const;
      
      inline FT& get_y(std::vector<FT>& C, unsigned pos)const;
      
      inline FT& get_z(std::vector<FT>& C, unsigned pos)const;
     
      template <class DistanceMap>
      inline const FT& get_distance(const CovalentStructure& C, const DistanceMap& distances, Particle_rep p, Particle_rep q)const;

      template <class BondAngleMap>
      inline const FT& get_bond_angle(const CovalentStructure& C, const BondAngleMap& bond_angles, Particle_rep p, Particle_rep q, Particle_rep r)const;

      template <class DihedralAngleMap>
      inline const FT& get_dihedral_angle(const CovalentStructure& C, const DihedralAngleMap& dihedral_angles, Particle_rep p, Particle_rep q, Particle_rep r,Particle_rep t)const;  

      //! @}
      //! \name Parameters
      //! @{

    public:

      void add_rigid_body(const Rigid_body& rigid_body);

      template <class InputIterator>
      void add_rigid_bodies(InputIterator begin, InputIterator end);

      void set_context(const Context& context, Particle_rep p);

      void reset(void);

      //! @}
      //! \name Functor
      //! @{

    public:

      //! Builds a conformation with cartesian coordinates from the input internal coordinates.
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      ConformationType
      operator()(const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,const ConformationType& Conf);
      
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      ConformationType
      operator()(const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles);

      //! @}
  
    };//end class T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies

    //Implementation
    //i===============================================================================

    template <class ConformationType, class CovalentStructure>
    class T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
      Context_and_particles_for_embedding
    {

      //Types
	
    private:

      typedef std::unordered_set<Particle_rep>       Particles_set;

      typedef typename Particles_set::const_iterator Particles_set_iterator;
	
      //Attributes

    private:
	
      Particles_set                   m_largest_rigid_body;
	
      Particles_set               	m_computed;// To check when exploring molecular covalent graph if a vertex has been visited or not
	
      std::vector<Context>  		m_contexts;// The context to place particles in Particle_vector with corresponding  indices
      std::vector<Particle_rep> 	m_particles;// Particles in the order in wich they will be embeded by an instance of T_Molecular_cartesian_coordinates_for_move_set functor
      bool		       	        m_found_path_in_rigid_body;

      //Building contexts
    public:

      //! Initialize with a range of rigid bodies
      template <class InputIterator>
      void operator()(const CovalentStructure& S, InputIterator begin, InputIterator end);

      //! Initialize without rigid body
      void operator()(const CovalentStructure& S,const Context& ABC, Particle_rep D);
	
    private:

      template <class InputIterator>
      void make_largest_rigid_body(InputIterator begin, InputIterator end);

      bool is_in_largest_rigid_body(Particle_rep p)const;
	
      bool is_computed(Particle_rep p)const;

      //Find particles in the largest rigid body that are neighbor
      //of the input particle.
      void get_rigid_body_near_particle(const CovalentStructure& S, Particle_rep p, std::vector<Particle_rep>& rigid_body)const;
	
      //Gather neighbors of the input particle.
      void get_neighbors_of_particle(const CovalentStructure& S, Particle_rep p, std::vector<Particle_rep>& neighbors)const;

      //Update the stacks with all the contexts involving A, B, C
      //and D.
      void update_stacks_for_all_contexts(const CovalentStructure& S, Particle_rep A, Particle_rep B, Particle_rep C, Particle_rep D, std::stack<Context>& contexts, std::stack<Particle_rep>& particles);

      //Update the context and particles stacks with the input ABC
      //and D particles, if D has not been yet computed
      void update_stacks(const CovalentStructure& S, Particle_rep A, Particle_rep B, Particle_rep C, Particle_rep D, std::stack<Context>& contexts, std::stack<Particle_rep>& particles);

      //Process a particle to find all the paths of three involving
      //this particle
      bool process_particle(const CovalentStructure& S, Particle_rep p, std::stack<Context>& contexts, std::stack<Particle_rep>& particles);

      //When using rigid bodies, if no path of three was found,
      //initialize a context and a particle to fill the ordered
      //contexts and particles
      void prepare_context_without_path_of_three(const CovalentStructure& S, Particle_rep p, Context& ABC, Particle_rep& D);
    	
      //Main call for filling the contexts and particles vectors by
      //recursively iterates over neighbors in the covalent
      //structures, using the input stacks
      void fill_order_vectors_from_stacks(const CovalentStructure& S, std::stack<Context>& contexts, std::stack<Particle_rep>& particles, bool with_rigid_body);
	
      //Fill Context_vector and Particle_vector data members in the order in wich particle and context are used to embed said particle
      template <class InputIterator>
      void fill_order_vectors(const CovalentStructure& S, InputIterator begin, InputIterator end);

      //Same as previous when no rigid bodies are used
      void fill_order_vectors(const CovalentStructure& S, const Context& ABC, Particle_rep D);

      //Accessors
	
    public:

      std::size_t number_of_particles()const;

      bool found_path_in_rigid_body()const;
	
      Context_iterator contexts_begin()const;
	
      Context_iterator contexts_end()const;
	
      Particle_iterator particles_begin()const;
	
      Particle_iterator particles_end()const;

      void reset(const CovalentStructure& S);
	
    };//end class Context_and_particles_for_embedding
    
    template <class ConformationType, class CovalentStructure>
    template <class InputIterator>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    operator()(const CovalentStructure& S, InputIterator begin, InputIterator end)
    {
      this->fill_order_vectors(S, begin, end);
    }
    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    operator()(const CovalentStructure& S,const Context& ABC, Particle_rep D)
    {
      this->fill_order_vectors(S,ABC,D);
    }
    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    update_stacks_for_all_contexts(const CovalentStructure& S, Particle_rep p1, Particle_rep p2, Particle_rep p3, Particle_rep p4, std::stack<Context>& contexts, std::stack<Particle_rep>& particles)
    {
      this->m_computed.insert(p1);
      this->m_computed.insert(p2);
      this->m_computed.insert(p3);
      // this->m_computed.insert(p4);

      for(Incident_bonds_iterator it = S.incident_bonds_begin(p3) ; it != S.incident_bonds_end(p3); it++)
	{			
	  Particle_rep D = S.get_particle_rep(*it, 1);
	  if(D!=p4)
	  {
	    this->update_stacks(S, p1, p2, p3, D, contexts, particles);
	  }
	}

      for(Incident_bonds_iterator it = S.incident_bonds_begin(p2) ; it != S.incident_bonds_end(p2); it++)
	{			
	  Particle_rep D = S.get_particle_rep(*it, 1);
	  this->update_stacks(S, p4, p3, p2, D, contexts, particles);
	}
      
      for(Incident_bonds_iterator it = S.incident_bonds_begin(p1) ; it != S.incident_bonds_end(p1); it++)
	{			
	  Particle_rep D = S.get_particle_rep(*it, 1);
	  this->update_stacks(S, p3, p2, p1, D, contexts, particles);
	}
      
      this->update_stacks(S, p1, p2, p3, p4, contexts, particles);
    }
    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    update_stacks(const CovalentStructure& S, Particle_rep A, Particle_rep B, Particle_rep C, Particle_rep D, std::stack<Context>& contexts, std::stack<Particle_rep>& particles)
    {
      assert(S.get_bond_rep(A, B).first);
      assert(S.get_bond_rep(B, C).first);
      assert(S.get_bond_rep(C, D).first);
      
      if(this->is_computed(D))
	return;
      
      Context context(3);
      context[0] = A;
      context[1] = B;
      context[2] = C;
      contexts.push(context);
      particles.push(D);
      this->m_computed.insert(D);
    }
    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    reset(const CovalentStructure& S)
    {
      this->m_contexts.clear();
      this->m_particles.clear();
      this->m_found_path_in_rigid_body = false;
      this->m_computed.clear();
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class InputIterator>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    make_largest_rigid_body(InputIterator begin, InputIterator end)
    {
      this->m_largest_rigid_body.clear();

      std::size_t max = 0;
      std::size_t max_i = 0;
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	if(i == 0 || max < (*it).size())
	  {
	    max = (*it).size();
	    max_i = i;
	  }

      std::advance(begin, max_i);
      for(std::size_t i = 0; i < (*begin).size(); i++)
	this->m_largest_rigid_body.insert((*begin)[i]);
	
    }
    
    template <class ConformationType, class CovalentStructure>
    bool
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    is_in_largest_rigid_body(Particle_rep p)const
    {
      return this->m_largest_rigid_body.find(p) != this->m_largest_rigid_body.end();
    }
    
    template <class ConformationType, class CovalentStructure>
    bool
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    is_computed(Particle_rep p)const
    {
      return this->m_computed.find(p) != this->m_computed.end();
    }

    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    get_rigid_body_near_particle(const CovalentStructure& S, Particle_rep p, std::vector<Particle_rep>& rigid_body)const
    {
      rigid_body.clear();
      for(Incident_bonds_iterator it = S.incident_bonds_begin(p); it != S.incident_bonds_end(p); it++)
	{
	  Particle_rep q = S.get_particle_rep(*it, 1);
	  if(this->is_in_largest_rigid_body(q))
	    rigid_body.push_back(q);
	}

    }
    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    get_neighbors_of_particle(const CovalentStructure& S, Particle_rep p, std::vector<Particle_rep>& neighbors)const
    {
      neighbors.clear();
      for(Incident_bonds_iterator it = S.incident_bonds_begin(p); it != S.incident_bonds_end(p); it++)
	{
	  Particle_rep q = S.get_particle_rep(*it, 1);
	  neighbors.push_back(q);
	}

    }

    
    template <class ConformationType, class CovalentStructure>
    bool
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    process_particle(const CovalentStructure& S, Particle_rep p, std::stack<Context>& contexts, std::stack<Particle_rep>& particles)
    {
      //search for a path of three in largest rigid body
      //necessessary to embed other particles starting with a
      //fourth in the rigid body refference frame
      std::vector<Particle_rep> rigid_body_near_starting_point;
      this->get_rigid_body_near_particle(S, p, rigid_body_near_starting_point);

      //If no rigid body around p1, do nothing
      if(rigid_body_near_starting_point.empty())
	return false;

      //If only one fixed particle around p1
      if(rigid_body_near_starting_point.size() == 1)
	{
	  Particle_rep p1 = p;
	  Particle_rep p2 = rigid_body_near_starting_point[0];
	  for(Incident_bonds_iterator it = S.incident_bonds_begin(p2) ; it != S.incident_bonds_end(p2); it++)
	    {
	      Particle_rep p3 = S.get_particle_rep(*it, 1);
	      if(p3 == p1 || !this->is_in_largest_rigid_body(p3))
		continue;
	      
	      for(Incident_bonds_iterator jt = S.incident_bonds_begin(p3) ; jt != S.incident_bonds_end(p3); jt++)
		{
		  Particle_rep p4 = S.get_particle_rep(*jt, 1);
		  if(p4 == p2)
		    continue;
		  
		  this->update_stacks_for_all_contexts(S, p1, p2, p3, p4, contexts, particles);
		  return true;
		}
	    }
	  return false;
	}

      //Otherwise, at least two fixed particles around p1
      Particle_rep p1 = rigid_body_near_starting_point.back();
      Particle_rep p2 = p;
      for(std::size_t i = 0; i + 1 < rigid_body_near_starting_point.size(); i++)
	{
	  Particle_rep p3 = rigid_body_near_starting_point[i];
	  for(Incident_bonds_iterator it = S.incident_bonds_begin(p3); it != S.incident_bonds_end(p3); it++)
	    {
	      Particle_rep p4 = S.get_particle_rep(*it, 1);
	      if(p4 == p2)
		continue;
	      
	      this->update_stacks_for_all_contexts(S, p1, p2, p3, p4, contexts, particles);
	      return true;
	    }
	}

      return false;
    }

    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    prepare_context_without_path_of_three(const CovalentStructure& S, Particle_rep p, Context& ABC, Particle_rep& D)
    {
      std::vector<Particle_rep> particles;
      this->get_neighbors_of_particle(S, p, particles);
      assert(!particles.empty());
	  
      if(particles.size() == 1)
	{
	  Particle_rep p1 = p;
	  Particle_rep p2 = particles[0];
	  for(Incident_bonds_iterator it = S.incident_bonds_begin(p2) ; it != S.incident_bonds_end(p2); it++)
	    {
	      Particle_rep p3 = S.get_particle_rep(*it, 1);
	      if(p3 == p1)
		continue;
		
	      for(Incident_bonds_iterator it = S.incident_bonds_begin(p3) ; it != S.incident_bonds_end(p3); it++)
		{
		  Particle_rep p4 = S.get_particle_rep(*it, 1);
		  if(p4 == p2)
		    continue;
			
		  ABC.clear();
		  ABC.push_back(p1);
		  ABC.push_back(p2);
		  ABC.push_back(p3);
		  D = p4;
		  return;
		}
	    }
	}
	  
      else if(particles.size() > 1)
	{
	  Particle_rep p1 = particles.back();
	  Particle_rep p2 = p;
	  for(std::size_t i = 0; i < particles.size(); i++)
	    {
	      Particle_rep p3 = particles[i];
	      for(Incident_bonds_iterator it = S.incident_bonds_begin(p3); it != S.incident_bonds_end(p3); it++)
		{
		  Particle_rep p4 = S.get_particle_rep(*it, 1);
		  if(p4 == p2)
		    continue;

		  ABC.clear();
		  ABC.push_back(p1);
		  ABC.push_back(p2);
		  ABC.push_back(p3);
		  D = p4;
		  return;
		}
	    }
	}

      assert(false);
    }
    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    fill_order_vectors_from_stacks(const CovalentStructure& S, std::stack<Context>& contexts, std::stack<Particle_rep>& particles, bool with_rigid_body)
    {
      while(!particles.empty())
	{
	  Particle_rep p = particles.top();
	  particles.pop();
	  
	  Context context = contexts.top();
	  contexts.pop();
	  
	  assert(S.get_bond_rep(p, context[2]).first);
	  
	  if(!with_rigid_body || !this->is_in_largest_rigid_body(p))
	    {
	      this->m_contexts.push_back(context);
	      this->m_particles.push_back(p);
	    }
	  
	  for(Incident_bonds_iterator it = S.incident_bonds_begin(p); it != S.incident_bonds_end(p); it++)
	    {
	      Particle_rep q = S.get_particle_rep(*it, 1);
	      if(q == context[2])
		continue;
	      this->update_stacks(S, context[1], context[2], p, q, contexts, particles);
	    }
	}
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class InputIterator>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    fill_order_vectors(const CovalentStructure& S, InputIterator begin, InputIterator end)
    {
      this->make_largest_rigid_body(begin, end);
      
      std::stack<Particle_rep> points_to_compute;
      std::stack<Context> context_to_compute_points;

      //Process particles in the largest rigid body to find paths of
      //three particles, and store them in the stacks
      for(Particles_set_iterator it = this->m_largest_rigid_body.begin(); it != this->m_largest_rigid_body.end() && !this->m_found_path_in_rigid_body; it++)
	if(this->process_particle(S, *it, context_to_compute_points, points_to_compute))
	  this->m_found_path_in_rigid_body = true;
	
      //A path of three was not found in the largest rigid body and so all
      //particles will be prepared for embedding
      if(!this->m_found_path_in_rigid_body)
	{
	  Context ABC;
	  Particle_rep D;
	  this->prepare_context_without_path_of_three(S, *this->m_largest_rigid_body.begin(), ABC, D);
	  this->reset(S);
	  this->fill_order_vectors(S, ABC, D);
	}
      //A path was found the covalent graph is traversed, context and
      //points are added to vector recursively
      else
	this->fill_order_vectors_from_stacks(S, context_to_compute_points, points_to_compute, true);
    }

    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::
    fill_order_vectors(const CovalentStructure& S,const Context& ABC,Particle_rep D)
    {      
      assert(ABC.size() == 3);
      if(ABC.size() != 3)
	return;
      
      //First point without context
      this->m_contexts.push_back(Context());
      this->m_particles.push_back(ABC[0]);

      //Second point with only 1 point in the context
      this->m_contexts.push_back(Context());
      this->m_contexts.back().push_back(ABC[0]);
      this->m_particles.push_back(ABC[1]);

      //Third point with only two points in the context
      this->m_contexts.push_back(Context());
      this->m_contexts.back().push_back(ABC[0]);
      this->m_contexts.back().push_back(ABC[1]);
      this->m_particles.push_back(ABC[2]);
      
      std::stack<Particle_rep> points_to_compute;
      std::stack<Context> context_to_compute_points;
      this->update_stacks_for_all_contexts(S, ABC[0], ABC[1], ABC[2], D, context_to_compute_points, points_to_compute);
      this->fill_order_vectors_from_stacks(S, context_to_compute_points, points_to_compute, false);
    }

    template <class ConformationType, class CovalentStructure>
    std::size_t
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::number_of_particles()const
    {
      return this->m_particles.size();
    }

    template <class ConformationType, class CovalentStructure>
    bool
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::found_path_in_rigid_body()const
    {
      return this->m_found_path_in_rigid_body;
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::Context_iterator
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::contexts_begin()const
    {
      return this->m_contexts.cbegin();
    }
    
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::Context_iterator
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::contexts_end()const
    {
      return this->m_contexts.cend();
    }
    
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::Particle_iterator
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::particles_begin()const
    {
      return this->m_particles.cbegin();
    }
    
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::Particle_iterator
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    Context_and_particles_for_embedding::particles_end()const
    {
      return this->m_particles.cend();
    }
    
    template <class ConformationType, class CovalentStructure>
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies(const Covalent_structure& S)
      : m_S(S), m_rigid_bodies(), m_context(3), m_p(), m_swo(), m_has_changed(true)
    {
      this->reset();
    }

    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    add_rigid_body(const Rigid_body& rigid_body)
    {
      this->m_rigid_bodies.push_back(rigid_body);
      this->m_context.clear();
      this->m_swo.reset(this->m_S);
      this->m_has_changed = true;
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class InputIterator>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    add_rigid_bodies(InputIterator begin, InputIterator end)
    {
      std::copy(begin, end, std::back_inserter(this->m_rigid_bodies));
      this->m_context.clear();
      this->m_swo.reset(this->m_S);
      this->m_has_changed = true;
    }

    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    set_context(const Context& context, Particle_rep p)
    {
      this->m_context.clear();
      std::copy(context.begin(), context.end(), std::back_inserter(this->m_context));
      this->m_p = p;
      this->m_rigid_bodies.clear();
      this->m_swo.reset(this->m_S);
      this->m_has_changed = true;
    }
    
    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    reset(void)
    {
      Torsion_angle_rep t = *this->m_S.dihedral_angles_begin();
      this->m_context.clear();
      this->m_context.push_back(this->m_S.get_particle_rep(t, 0));
      this->m_context.push_back(this->m_S.get_particle_rep(t, 1));
      this->m_context.push_back(this->m_S.get_particle_rep(t, 2));
      this->m_p = this->m_S.get_particle_rep(t, 3);
      this->m_rigid_bodies.clear(); 
      this->m_has_changed = true;
      this->m_swo.reset(this->m_S);
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    ConformationType
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    operator()(const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,const ConformationType& Conf)
    {      
      if(this->m_has_changed){
	if(!this->m_context.empty())
	  this->m_swo(this->m_S, this->m_context, this->m_p);
	else
	  this->m_swo(this->m_S, this->m_rigid_bodies.begin(), this->m_rigid_bodies.end());
	this->m_has_changed = false;
      }
      
      std::vector<FT> C = Conf;
      if (this->m_swo.found_path_in_rigid_body())
	{
	  for(std::pair<Context_iterator,Particle_iterator> it(this->m_swo.contexts_begin(),this->m_swo.particles_begin()); it.first!=this->m_swo.contexts_end();it.first++,it.second++)
	    {
	      set_coordinates_n(this->m_S, C, distances, bond_angles, dihedral_angles,*it.second,*it.first);
	    }
	  ConformationType c;
	  Conformation_traits::build(C.size(), C.begin(), C.end(), c);
	  return c;
	}
      else
	{
	  ConformationType c = operator()(distances,bond_angles,dihedral_angles);
	  return c;
	}

    }
    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    ConformationType
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    operator()(const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles)
    {
      if(this->m_has_changed){
	if(!this->m_context.empty())
	  this->m_swo(this->m_S, this->m_context, this->m_p);
	else
	  this->m_swo(this->m_S, this->m_rigid_bodies.begin(), this->m_rigid_bodies.end());
	this->m_has_changed = false;
      }
      
      std::vector<FT> C(this->m_S.get_number_of_modeled_particles()*3);
      std::pair<Context_iterator,Particle_iterator> it(this->m_swo.contexts_begin(),this->m_swo.particles_begin());
      set_coordinates_0(this->m_S,C,*it.second);
      it.first++,it.second++;
      set_coordinates_1(this->m_S,C,distances,*it.first,*it.second);
      it.first++,it.second++;
      set_coordinates_2(this->m_S,C,distances,bond_angles,*it.first,*it.second);
      it.first++,it.second++;
      while(it.first!=this->m_swo.contexts_end())
	{
	  set_coordinates_n(this->m_S, C, distances, bond_angles, dihedral_angles,*it.second,*it.first);
	  it.first++;it.second++;
	}
      ConformationType c;
      Conformation_traits::build(C.size(), C.begin(), C.end(), c);
      return c;
    }
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    get_x(std::vector<FT>& C, unsigned pos)const
    {
      return C[3*pos];
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    get_y(std::vector<FT>& C, unsigned pos)const
    {
      return C[3*pos + 1];
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    get_z(std::vector<FT>& C, unsigned pos)const
    {
      return C[3*pos + 2];
    }



    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap>
    const typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    get_distance(const CovalentStructure& S, const DistanceMap& distances, Particle_rep p, Particle_rep q)const
    {
      Bond_rep b = S.get_cannonized_rep(S.get_bond_rep(p, q).second);
      assert(distances.find(b) != distances.end());
      return distances.find(b)->second;
    }

    template <class ConformationType, class CovalentStructure>
    template <class BondAngleMap>
    const typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    get_bond_angle(const CovalentStructure& S, const BondAngleMap& bond_angles, Particle_rep p, Particle_rep q, Particle_rep r)const
    {
      Bond_rep b1 = S.get_bond_rep(r, q).second;
      Bond_rep b2 = S.get_bond_rep(q, p).second;
      Bond_angle_rep a = S.get_cannonized_rep(S.get_bond_angle_rep(b1, b2).second);
      assert(bond_angles.find(a) != bond_angles.end());
      return bond_angles.find(a)->second;
    }

    template <class ConformationType, class CovalentStructure>
    template <class DihedralAngleMap>
    const typename T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    get_dihedral_angle(const CovalentStructure& S, const DihedralAngleMap& dihedral_angles, Particle_rep p, Particle_rep q, Particle_rep r,Particle_rep t)const
    {
      Bond_rep b1 = S.get_bond_rep(t, r).second;
      Bond_rep b2 = S.get_bond_rep(r, q).second;
      Bond_rep b3 = S.get_bond_rep(q, p).second;
      Torsion_angle_rep a = S.get_cannonized_rep(S.get_torsion_angle_rep(b1, b2, b3).second);
      assert(dihedral_angles.find(a) != dihedral_angles.end());
      return dihedral_angles.find(a)->second;
    }

    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::set_coordinates_0(const CovalentStructure& S, std::vector<FT>& Conf,Particle_rep A)const
    {

      S.get_x(Conf, A) = 0;
      S.get_y(Conf, A) = 0;
      S.get_z(Conf, A) = 0;
    }

    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    set_coordinates_1(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const Context& A, Particle_rep B)const
    {
      assert(S.get_bond_rep(A[0], B).first);
      S.get_x(Conf, B) = 0;
      S.get_y(Conf, B) = 0;
      S.get_z(Conf, B) = this->get_distance(S, distances,A[0],B);
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap, class BondAngleMap>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    set_coordinates_2(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const Context& AB, Particle_rep C)const
    {    
      assert(S.get_bond_rep(AB[0], AB[1]).first);
      assert(S.get_bond_rep(AB[1], C).first);
      FT angle = this->get_bond_angle(S, bond_angles,AB[0],AB[1],C);
      FT dist = this->get_distance(S, distances,AB[1],C);
      S.get_x(Conf, C) = 0;
      S.get_y(Conf, C) = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(angle)*dist;
      S.get_z(Conf, C) = S.get_z(Conf, AB[1]) - SBL::GT::Trigonometric_interval_kernel::Get_cosine()(angle)*dist;
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    void
    T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies<ConformationType, CovalentStructure>::
    set_coordinates_n(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles, Particle_rep particleD, const Context& ABC)const
    {
      assert(S.get_bond_rep(ABC[0], ABC[1]).first);
      assert(S.get_bond_rep(ABC[1], ABC[2]).first);
      assert(S.get_bond_rep(particleD, ABC[2]).first);
      FT r = this->get_distance(S, distances,particleD,ABC[2]);
      FT theta = this->get_bond_angle(S, bond_angles,particleD,ABC[2],ABC[1]);
      FT psi = this->get_dihedral_angle(S,dihedral_angles,particleD,ABC[2],ABC[1],ABC[0]);     
      FT BClength = this->get_distance(S, distances,ABC[2],ABC[1]);
      FT D21 = -r*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(theta);
      FT D22 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(psi);
      FT D23 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(psi);
      FT AB1 = (S.get_x(Conf,ABC[1])-S.get_x(Conf,ABC[0]));
      FT AB2 = (S.get_y(Conf,ABC[1])-S.get_y(Conf,ABC[0]));
      FT AB3 = (S.get_z(Conf,ABC[1])-S.get_z(Conf,ABC[0]));
      FT BC1 = (S.get_x(Conf,ABC[2])-S.get_x(Conf,ABC[1]))/BClength;
      FT BC2 = (S.get_y(Conf,ABC[2])-S.get_y(Conf,ABC[1]))/BClength;
      FT BC3 = (S.get_z(Conf,ABC[2])-S.get_z(Conf,ABC[1]))/BClength;
      FT N1 = AB2*BC3 - BC2*AB3;
      FT N2 = BC1*AB3 - AB1*BC3;
      FT N3 = AB1*BC2 - BC1*AB2;
      FT DN = CGAL::sqrt(N1*N1 + N2*N2 + N3*N3);
      N1 /= DN; N2 /= DN; N3 /= DN;
      FT M11 = BC1;
      FT M21 = BC2;
      FT M31 = BC3;
      FT M12 = N2*BC3 - BC2*N3;
      FT M22 = BC1*N3 - N1*BC3;
      FT M32 = N1*BC2 - BC1*N2;
      FT M13 = N1;
      FT M23 = N2;
      FT M33 = N3;
      FT D1 = M11*D21 + M12*D22 + M13*D23 + S.get_x(Conf,ABC[2]);
      FT D2 = M21*D21 + M22*D22 + M23*D23 + S.get_y(Conf,ABC[2]);
      FT D3 = M31*D21 + M32*D22 + M33*D23 + S.get_z(Conf,ABC[2]);
      S.get_x(Conf, particleD) = D1;
      S.get_y(Conf, particleD) = D2;
      S.get_z(Conf, particleD) = D3;
    }

  }//end namespace CSB

}//end namespace SBL

#endif
