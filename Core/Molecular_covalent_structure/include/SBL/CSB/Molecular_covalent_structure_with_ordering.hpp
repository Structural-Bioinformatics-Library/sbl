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

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_WITH_ORDERING_HPP_
#define _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_WITH_ORDERING_HPP_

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
#ifndef _SBL_CSB_PARTICLE_INFO_TRAITS_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif



namespace SBL
{

  namespace CSB		
  {
    template <class CovalentStructure>    class T_Molecular_covalent_structure_with_ordering;
    template <class CovalentStructure>
    class T_Molecular_covalent_structure_with_ordering
    {
		public:
			typedef T_Molecular_covalent_structure_with_ordering<CovalentStructure>			Self;
      		typedef CovalentStructure                                                                       Covalent_structure;
			typedef typename Covalent_structure::Particle_rep					Particle_rep;
			typedef typename Covalent_structure::Bond_rep						Bond_rep;
			typedef typename Covalent_structure::Bond_angle_rep					Bond_angle_rep;
			typedef typename Covalent_structure::Torsion_angle_rep					Torsion_angle_rep;
			typedef typename std::vector<Torsion_angle_rep>						degrees_of_freedom_torsion_angles;
			typedef typename std::vector<Bond_rep>							degrees_of_freedom_Ditances;
			typedef typename std::vector<Bond_angle_rep>						degrees_of_freedom_Bond_angles;
			typedef typename std::vector<Particle_rep>                                              Context;
			typedef typename std::stack<Particle_rep>                                               Stack_Points_to_compute;
			typedef typename std::stack<Context>                                                    Stack_Context_to_compute_points;
			typedef typename std::unordered_map<Particle_rep,bool>                                  Boolean_map_for_particles;
			typedef typename std::vector<Context>::const_iterator					Context_iterator;
			typedef typename std::vector<Particle_rep>::const_iterator				Particle_iterator;
			typedef typename std::vector<std::vector<Particle_rep>>					Rigid_bodies;
		public:
			inline T_Molecular_covalent_structure_with_ordering(void);
		private:
			void				Fill_order_vectors(const CovalentStructure& S,const Rigid_bodies& Rigid_bodies);// Fill Context_vector and Particle_vector data members in the order in wich particle and context are used to embed said particle
			void    			Fill_order_vectors(const CovalentStructure& S,const Context& ABC,const Particle_rep& D);//same as previous when no rigid bodies are used
		  	Boolean_map_for_particles 	Computed_or_not;// To check when exploring molecular covalent graph if a vertex has been visited or not

		public:
		        std::vector<Context>  		Context_vector;// The context to place particles in Particle_vector with corresponding  indices
			std::vector<Particle_rep> 	Particle_vector;// Particles in the order in wich they will be embeded by an instance of T_Molecular_cartesian_coordinates_for_move_set functor
		   	Context_iterator  	Context_iterator_begin();//Context_vector.begin()
			Particle_iterator  	Particle_iterator_begin();//Particle_vector.begin()
		    	Context_iterator   	Context_iterator_end();//Context_vector.end()
			Particle_iterator  	Particle_iterator_end();//Particle_vector.end()
		    	bool			found_path_in_rigid_body;
			void			operator()(const CovalentStructure& S,const Rigid_bodies& Rigid_bodies);
			void			operator()(const CovalentStructure& S,const Context& ABC, const Particle_rep& D);
	};//end class

    template <class CovalentStructure>
    T_Molecular_covalent_structure_with_ordering<CovalentStructure>::T_Molecular_covalent_structure_with_ordering(void)
    {
    }
    template <class CovalentStructure>
	void
	T_Molecular_covalent_structure_with_ordering<CovalentStructure>::operator()(const CovalentStructure& S,const Rigid_bodies& Rigid_bodies)
	{
		this->Fill_order_vectors(S,Rigid_bodies);
	}
    template <class CovalentStructure>
	void
	T_Molecular_covalent_structure_with_ordering<CovalentStructure>::operator()(const CovalentStructure& S,const Context& ABC, const Particle_rep& D)
	{
		this->Fill_order_vectors(S,ABC,D);
	}
    template <class CovalentStructure>
	void
    T_Molecular_covalent_structure_with_ordering<CovalentStructure>::
    Fill_order_vectors(const CovalentStructure& S,const Rigid_bodies& Rigid_bodies)
	{
		this->Context_vector.resize(0);
		this->Particle_vector.resize(0);
		this->found_path_in_rigid_body=false;
	  	Stack_Points_to_compute stack_Points_to_compute;
		Stack_Context_to_compute_points stack_Context_to_compute_points;
		Particle_rep p1;
		Particle_rep p2;
		Particle_rep p3;
		Particle_rep p4;
		Particle_rep particle_to_place;
		Particle_rep next_particle;
		Context context_to_place_particle(3);
		Context context_to_place_next_particle(3);
		Context unmodified_particles_near_starting_point;
		unsigned max=0,number_of_unmodified_particles_near_starting_point=0;
		bool preprocessing_done=false;
		Boolean_map_for_particles In_largest_rigid_body;
		std::vector<Particle_rep> particles(S.particles_begin(), S.particles_end());
		for(unsigned i=0;i<particles.size();i++)
		{
			In_largest_rigid_body[particles[i]]=false;
			this->Computed_or_not[particles[i]]=false;
		}
		unsigned Largest_rigid_body_index=0;
		for(unsigned i=0; i!=Rigid_bodies.size();i++)
		{
			if(max<Rigid_bodies[i].size())
			{
				max=Rigid_bodies[i].size();
				Largest_rigid_body_index=i;
			}
			
		}
		for(unsigned i=0; i!=Rigid_bodies[Largest_rigid_body_index].size();i++)
		{
			In_largest_rigid_body[Rigid_bodies[Largest_rigid_body_index][i]]=true;
		}
		for(unsigned i=0; i!=Rigid_bodies[Largest_rigid_body_index].size();i++)
		{
			//search for a path of three in largest rigid body necessessary to embed other particles starting with a fourth in the rigid body refference frame
			if(!preprocessing_done)
			{
				number_of_unmodified_particles_near_starting_point=0;
				p1=Rigid_bodies[Largest_rigid_body_index][i];
				for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p1); it != S.incident_bonds_end(p1); it++)
				{
					next_particle=S.get_particle_rep(*it, 1);
					if(In_largest_rigid_body[next_particle])
					{
						number_of_unmodified_particles_near_starting_point+=1;
						unmodified_particles_near_starting_point.resize(number_of_unmodified_particles_near_starting_point);
						unmodified_particles_near_starting_point[number_of_unmodified_particles_near_starting_point-1]=next_particle;
					}

				}
				if(number_of_unmodified_particles_near_starting_point>1)
				{
					p2=p1;
					for( unsigned indexofp3=0; indexofp3 < unmodified_particles_near_starting_point.size() && !preprocessing_done; indexofp3++)
					{
						p3=unmodified_particles_near_starting_point[indexofp3];
						for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p3) ; !preprocessing_done && it != S.incident_bonds_end(p3); it++)
						{
							p4=S.get_particle_rep(*it, 1);
							if(p4!=p2)
							{
								preprocessing_done=true;
								if(indexofp3 < number_of_unmodified_particles_near_starting_point)
								{
									p1=unmodified_particles_near_starting_point[number_of_unmodified_particles_near_starting_point-1];
								}
								else
								{
									p1=unmodified_particles_near_starting_point[0];
								}//p1-p2-p3-p4
								Computed_or_not[p1]=true;
								Computed_or_not[p2]=true;
								Computed_or_not[p3]=true;
								Computed_or_not[p4]=true;
								for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p4) ; it != S.incident_bonds_end(p4); it++)
								{			
									next_particle=S.get_particle_rep(*it, 1);
									if(!Computed_or_not[next_particle])
									{
										//std::cout << "next to p4: " << next_particle << std::endl;
										context_to_place_next_particle[0]=p2;
										context_to_place_next_particle[1]=p3;
										context_to_place_next_particle[2]=p4;
										stack_Points_to_compute.push(next_particle);
										Computed_or_not[next_particle]=true;
										stack_Context_to_compute_points.push(context_to_place_next_particle);
										assert(S.get_bond_rep(next_particle, context_to_place_next_particle[2]).first);
									}
								}
								for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p3) ; it != S.incident_bonds_end(p3); it++)
								{			
									next_particle=S.get_particle_rep(*it, 1);
									if(!Computed_or_not[next_particle])
									{
										//std::cout << "next to p3: " << next_particle << std::endl;
										context_to_place_next_particle[0]=p1;
										context_to_place_next_particle[1]=p2;
										context_to_place_next_particle[2]=p3;
										stack_Points_to_compute.push(next_particle);
										Computed_or_not[next_particle]=true;
										stack_Context_to_compute_points.push(context_to_place_next_particle);
										assert(S.get_bond_rep(next_particle, context_to_place_next_particle[2]).first);
									}
								}
								for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p2) ; it != S.incident_bonds_end(p2); it++)
								{			
									next_particle=S.get_particle_rep(*it, 1);
									if(!Computed_or_not[next_particle])
									{
										//std::cout << "next to p2: " << next_particle << std::endl;
										context_to_place_next_particle[0]=p4;
										context_to_place_next_particle[1]=p3;
										context_to_place_next_particle[2]=p2;
										stack_Points_to_compute.push(next_particle);
										Computed_or_not[next_particle]=true;
										stack_Context_to_compute_points.push(context_to_place_next_particle);
										assert(S.get_bond_rep(next_particle, context_to_place_next_particle[2]).first);
									}
								}
								for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p1) ; it != S.incident_bonds_end(p1); it++)
								{			
									next_particle=S.get_particle_rep(*it, 1);
									if(!Computed_or_not[next_particle])
									{
										//std::cout << "next to p1: " << next_particle << std::endl;
										context_to_place_next_particle[0]=p1;
										context_to_place_next_particle[1]=p2;
										context_to_place_next_particle[2]=p3;
										stack_Points_to_compute.push(next_particle);
										Computed_or_not[next_particle]=true;
										stack_Context_to_compute_points.push(context_to_place_next_particle);
										assert(S.get_bond_rep(next_particle, context_to_place_next_particle[2]).first);
									}
								}
								context_to_place_next_particle[0]=p1;
								context_to_place_next_particle[1]=p2;
								context_to_place_next_particle[2]=p3;
								Computed_or_not[p4]=true;
								stack_Points_to_compute.push(p4);
								stack_Context_to_compute_points.push(context_to_place_next_particle);
								assert(S.get_bond_rep(p4, context_to_place_next_particle[2]).first);
							}
						}
					}
				}
				else 
				{
					if(number_of_unmodified_particles_near_starting_point==1)
					{
						p2=unmodified_particles_near_starting_point[0];
						for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p2) ; !preprocessing_done && it != S.incident_bonds_end(p2); it++)
						{
							p3=S.get_particle_rep(*it, 1);
							if(p3!=p1 && In_largest_rigid_body[p3])
							{
								for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p3) ; !preprocessing_done && it != S.incident_bonds_end(p3); it++)
								{
									p4=S.get_particle_rep(*it, 1);
									if(p4!=p2)
									{
										preprocessing_done=true;
										Computed_or_not[p1]=true;
										Computed_or_not[p2]=true;
										Computed_or_not[p3]=true;
										Computed_or_not[p4]=true;
										for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p4) ; it != S.incident_bonds_end(p4); it++)
										{			
											next_particle=S.get_particle_rep(*it, 1);
											if(!Computed_or_not[next_particle])
											{
												context_to_place_next_particle[0]=p2;
												context_to_place_next_particle[1]=p3;
												context_to_place_next_particle[2]=p4;
												stack_Points_to_compute.push(next_particle);
												Computed_or_not[next_particle]=true;
												stack_Context_to_compute_points.push(context_to_place_next_particle);
												assert(S.get_bond_rep(next_particle, context_to_place_next_particle[2]).first);

											}
										}
										for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p3) ; it != S.incident_bonds_end(p3); it++)
										{			
											next_particle=S.get_particle_rep(*it, 1);
											if(!Computed_or_not[next_particle])
											{
												context_to_place_next_particle[0]=p1;
												context_to_place_next_particle[1]=p2;
												context_to_place_next_particle[2]=p3;
												stack_Points_to_compute.push(next_particle);
												Computed_or_not[next_particle]=true;
												stack_Context_to_compute_points.push(context_to_place_next_particle);
												assert(S.get_bond_rep(next_particle, context_to_place_next_particle[2]).first);

											}
										}
										for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p2) ; it != S.incident_bonds_end(p2); it++)
										{			
											next_particle=S.get_particle_rep(*it, 1);
											if(!Computed_or_not[next_particle])
											{
												context_to_place_next_particle[0]=p4;
												context_to_place_next_particle[1]=p3;
												context_to_place_next_particle[2]=p2;
												stack_Points_to_compute.push(next_particle);
												Computed_or_not[next_particle]=true;
												stack_Context_to_compute_points.push(context_to_place_next_particle);
												assert(S.get_bond_rep(next_particle, context_to_place_next_particle[2]).first);
																						
											}
										}
										for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p1) ; it != S.incident_bonds_end(p1); it++)
										{			
											next_particle=S.get_particle_rep(*it, 1);
											if(!Computed_or_not[next_particle])
											{
												context_to_place_next_particle[0]=p1;
												context_to_place_next_particle[1]=p2;
												context_to_place_next_particle[2]=p3;
												stack_Points_to_compute.push(next_particle);
												Computed_or_not[next_particle]=true;
												stack_Context_to_compute_points.push(context_to_place_next_particle);
												assert(S.get_bond_rep(next_particle, context_to_place_next_particle[2]).first);
											}
										}
										context_to_place_next_particle[0]=p1;
										context_to_place_next_particle[1]=p2;
										context_to_place_next_particle[2]=p3;
										Computed_or_not[p4]=true;
										stack_Points_to_compute.push(p4);
										stack_Context_to_compute_points.push(context_to_place_next_particle);
										assert(S.get_bond_rep(p4, context_to_place_next_particle[2]).first);
									}
								}	
							}
						}
					}
				}
			}
		}
		if(!preprocessing_done)
		{
			//A path of three was not found in the rigid bodies and so all particles will be prepared for embedding
			number_of_unmodified_particles_near_starting_point=0;
			for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p1); it != S.incident_bonds_end(p1); it++)
			{
				next_particle=S.get_particle_rep(*it, 1);
				number_of_unmodified_particles_near_starting_point+=1;
				unmodified_particles_near_starting_point.resize(number_of_unmodified_particles_near_starting_point);
				unmodified_particles_near_starting_point[number_of_unmodified_particles_near_starting_point-1]=next_particle;


			}
			if(number_of_unmodified_particles_near_starting_point>1)
			{
				p2=p1;
				for( unsigned indexofp3=0; indexofp3 < unmodified_particles_near_starting_point.size() && !preprocessing_done; indexofp3++)
				{
					p3=unmodified_particles_near_starting_point[indexofp3];
					for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p3) ; !preprocessing_done && it != S.incident_bonds_end(p3); it++)
					{
						p4=S.get_particle_rep(*it, 1);
						if(p4!=p2)
						{
							preprocessing_done=true;
							if(indexofp3 < number_of_unmodified_particles_near_starting_point)
							{
								p1=unmodified_particles_near_starting_point[number_of_unmodified_particles_near_starting_point-1];
							}
							else
							{
								p1=unmodified_particles_near_starting_point[0];
							}//p1-p2-p3-p4

						}
					}
				}
			}
			else
			{
				if(number_of_unmodified_particles_near_starting_point==1)
				{
					p2=unmodified_particles_near_starting_point[0];
					for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p2) ; !preprocessing_done && it != S.incident_bonds_end(p2); it++)
					{
						p3=S.get_particle_rep(*it, 1);
						if(p3!=p1)
						{
							for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p3) ; !preprocessing_done && it != S.incident_bonds_end(p3); it++)
							{
								p4=S.get_particle_rep(*it, 1);
								if(p4!=p2)
								{
									preprocessing_done=true;

								}//p1-p2-p3-p4
							}	
						}
					}
				}
			}
			Context ABC(3);
			ABC[0]=p1;ABC[1]=p2;ABC[2]=p3;
			this -> Fill_order_vectors(S,ABC,p4);
		}
		else // A path was found the covalent graph is traversed, context and points are added to vector
		{
			this->found_path_in_rigid_body=true;
			while (!stack_Points_to_compute.empty())
			{
				particle_to_place=stack_Points_to_compute.top();
				context_to_place_particle=stack_Context_to_compute_points.top();
				assert(S.get_bond_rep(particle_to_place, context_to_place_particle[2]).first);
				stack_Points_to_compute.pop();
				stack_Context_to_compute_points.pop();
				assert(In_largest_rigid_body.find(particle_to_place) != In_largest_rigid_body.end());
				if(!In_largest_rigid_body[particle_to_place])
				{
					this->Context_vector.push_back(context_to_place_particle);
					this->Particle_vector.push_back(particle_to_place);
				}
	   			for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(particle_to_place); it != S.incident_bonds_end(particle_to_place); it++)
				{
					next_particle=S.get_particle_rep(*it, 1);
					if(!this->Computed_or_not[next_particle])
					{
						context_to_place_next_particle[0]=context_to_place_particle[1];
						context_to_place_next_particle[1]=context_to_place_particle[2];
						context_to_place_next_particle[2]=particle_to_place;
						stack_Context_to_compute_points.push(context_to_place_next_particle);
						stack_Points_to_compute.push(next_particle);
						this->Computed_or_not[next_particle]=true;
					}
				}
			}
		}
	}

    template <class CovalentStructure>
	void
    T_Molecular_covalent_structure_with_ordering<CovalentStructure>::
    Fill_order_vectors(const CovalentStructure& S,const Context& ABC,const Particle_rep& D)
	{
		this->Context_vector.resize(0);
		this->Particle_vector.resize(0);		
		this->found_path_in_rigid_body=false;
		Particle_rep particle_to_place;
		Particle_rep next_particle;
		Context context_to_place_particle(3);
		Context context_to_place_next_particle(3);
	  	Stack_Points_to_compute stack_Points_to_compute;
		Stack_Context_to_compute_points stack_Context_to_compute_points;
		std::vector<Particle_rep> particles(S.particles_begin(), S.particles_end());
		for(unsigned i=0;i<particles.size();i++)
		{
			this->Computed_or_not[particles[i]]=false;
		}
		this->Context_vector.resize(particles.size());
		this->Particle_vector.resize(particles.size());
		this->Particle_vector[0]=ABC[0];
		this->Particle_vector[1]=ABC[1];
		Context A(1);
		A[0]=ABC[0];
		Context AB(2);
		AB[0]=ABC[0];AB[1]=ABC[1];
		this->Context_vector[1]=A;
		this->Particle_vector[2]=ABC[2];
		this->Context_vector[2]=AB;
		this->Computed_or_not[ABC[0]]=true;
		this->Computed_or_not[ABC[1]]=true;
		this->Computed_or_not[ABC[2]]=true;
		this->Computed_or_not[D]=true;
		unsigned particles_placed=3;
	  	for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(ABC[2]); it != S.incident_bonds_end(ABC[2]); it++)
		{
		Particle_rep next_particle=S.get_particle_rep(*it, 1);
			if(!this->Computed_or_not[next_particle])
			{
				context_to_place_next_particle=ABC;
				stack_Context_to_compute_points.push(context_to_place_next_particle);
				stack_Points_to_compute.push(next_particle);
				this->Computed_or_not[next_particle]=true;
			}
		}

		for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(ABC[1]); it != S.incident_bonds_end(ABC[1]); it++)
		{
			Particle_rep next_particle=S.get_particle_rep(*it, 1);
			if(!this->Computed_or_not[next_particle])
			{
				context_to_place_next_particle[0]=D;
				context_to_place_next_particle[1]=ABC[2];
				context_to_place_next_particle[2]=ABC[1];
				stack_Context_to_compute_points.push(context_to_place_next_particle);
				stack_Points_to_compute.push(next_particle);
				this->Computed_or_not[next_particle]=true;
			}
		}
		for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(ABC[0]); it != S.incident_bonds_end(ABC[0]); it++)
		{
		Particle_rep next_particle=S.get_particle_rep(*it, 1);
			if(!this->Computed_or_not[next_particle])
			{
				context_to_place_next_particle[0]=ABC[2];
				context_to_place_next_particle[1]=ABC[1];
				context_to_place_next_particle[2]=ABC[0];
				stack_Context_to_compute_points.push(context_to_place_next_particle);
				stack_Points_to_compute.push(next_particle);
				this->Computed_or_not[next_particle]=true;
			}
		}
		stack_Context_to_compute_points.push(ABC);
		stack_Points_to_compute.push(D);
		while (!stack_Points_to_compute.empty())
		{
			particle_to_place=stack_Points_to_compute.top();
			context_to_place_particle=stack_Context_to_compute_points.top();
			stack_Points_to_compute.pop();
			stack_Context_to_compute_points.pop();
			this->Particle_vector[particles_placed]=particle_to_place;
			this->Context_vector[particles_placed]=context_to_place_particle;
			particles_placed+=1;
   			for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(particle_to_place); it != S.incident_bonds_end(particle_to_place); it++)
			{
				next_particle=S.get_particle_rep(*it, 1);
				if(!this->Computed_or_not[next_particle])
				{
					context_to_place_next_particle[0]=context_to_place_particle[1];
					context_to_place_next_particle[1]=context_to_place_particle[2];
					context_to_place_next_particle[2]=particle_to_place;
					stack_Context_to_compute_points.push(context_to_place_next_particle);
					stack_Points_to_compute.push(next_particle);
					this->Computed_or_not[next_particle]=true;
				}
			}
		}
	}

    template <class CovalentStructure>
	typename T_Molecular_covalent_structure_with_ordering<CovalentStructure>::Context_iterator
	T_Molecular_covalent_structure_with_ordering<CovalentStructure>::
	Context_iterator_begin()
	{
		return this->Context_vector.cbegin();
	}
    template <class CovalentStructure>
	typename T_Molecular_covalent_structure_with_ordering<CovalentStructure>::Context_iterator
	T_Molecular_covalent_structure_with_ordering<CovalentStructure>::
	Context_iterator_end()
	{
		return this->Context_vector.cend();
	}
    template <class CovalentStructure>
	typename T_Molecular_covalent_structure_with_ordering<CovalentStructure>::Particle_iterator
	T_Molecular_covalent_structure_with_ordering<CovalentStructure>::
	Particle_iterator_begin()
	{
		return this->Particle_vector.cbegin();
	}
    template <class CovalentStructure>
	typename T_Molecular_covalent_structure_with_ordering<CovalentStructure>::Particle_iterator
	T_Molecular_covalent_structure_with_ordering<CovalentStructure>::
	Particle_iterator_end()
	{
		return this->Particle_vector.cend();
	}

  }//end namespace CSB

}//end namespace SBL
#endif




