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


#ifndef _SBL_CSB_MOLECULAR_CARTESIAN_COORDINATES_HPP_
#define _SBL_CSB_MOLECULAR_CARTESIAN_COORDINATES_HPP_

/**
   \file Molecular_cartesian_coordinates.hpp
   \brief Computes the cartesian coordinates from a set of internal coordinates and the covalent structure of a molecular conformation using the SN-Nerf algorithm.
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

#include <vector>
#include <stack>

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

#include <SBL/CSB/Conformation_traits.hpp>

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class ConformationType, class CovalentStructure> class T_Molecular_cartesian_coordinates;

    /**
       \sbl_add_package_main_class{Molecular_coordinates, T_Molecular_cartesian_coordinates,
       Computes the cartesian coordinates from the internal coordinates and the covalent structure of a molecular conformation using the SN-Nerf algorithm.,

       \details Computes the cartesian coordinates from the internal coordinates and the covalent structure of a molecular conformation using the SN-Nerf algorithm.

       \tparam ConformationType Representation of the output conformation with cartesian coordinates.

       \tparam CovalentStructure Graph representing the covalent structure of a conformation.
       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_cartesian_coordinates
    {

      //Types

    public:

      typedef T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>                       Self;

      typedef CovalentStructure                                                                            Covalent_structure;

      typedef SBL::CSB::T_Conformation_traits<ConformationType> Conformation_traits;
      typedef typename Conformation_traits::FT                                                             FT;
      typedef typename Covalent_structure::Particle_rep                                                    Particle_rep;
      typedef typename Covalent_structure::Bond_rep                                                        Bond_rep;
      typedef typename Covalent_structure::Bond_angle_rep                                                  Bond_angle_rep;
      typedef typename Covalent_structure::Torsion_angle_rep                                               Torsion_angle_rep;
      typedef typename Covalent_structure::Particles_iterator                                              Particles_iterator;
      typedef typename Covalent_structure::Bonds_iterator                                                  Bonds_iterator;
      typedef typename Covalent_structure::Bond_angles_iterator                                            Bond_angles_iterator;
      typedef typename Covalent_structure::Dihedral_angles_iterator                                        Dihedral_angles_iterator;
      typedef typename Covalent_structure::Incident_bonds_iterator                                         Incident_bonds_iterator;
      typedef typename std::vector<Particle_rep>                                                           Context;
      typedef typename std::stack<Particle_rep>                                                            Stack_Points_to_compute;
      typedef typename std::stack<Context>                                                                 Stack_Context_to_compute_points;
      typedef typename std::unordered_map<Particle_rep,bool>                                               Boolean_map_for_particles;
      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Builds an empty covalent structure.
      inline T_Molecular_cartesian_coordinates(void);
      
      //! @}
      //! \name Cartesian calculations
      //! @{
      //! @}
      //! \name Constructors
      //! @{
  
    private:

      template <class IndexMap>

      inline Particle_rep get_last_embedded_particle(const CovalentStructure& S, Particle_rep p, const IndexMap& indices)const;
      
      //Set the cartesian coordinates of the first particle of C
      inline void set_coordinates_0(const CovalentStructure& S, std::vector<FT>& Conf,const Particle_rep& A);

      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      void expand(const CovalentStructure& S, std::vector<FT>& Conf, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,const Context& ABC,const Particle_rep& D);
      //Set the cartesian coordinates of the second particle of C
      template <class DistanceMap>
      inline void set_coordinates_1(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const Particle_rep& A, const Particle_rep& B);
      

      //Set the cartesian coordinates of the third particle of C
      template <class DistanceMap, class BondAngleMap>
      inline void set_coordinates_2(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const Particle_rep& A, const Particle_rep& B, const Particle_rep& C);
      
      //Set the cartesian coordinates of the ith particle of C, i > 2
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      inline void set_coordinates_n(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r,const Particle_rep& t);


      // misc: housekeeping
      //i===============================================================================
      // todo tom: how come we do not have the following (more friendly):      inline FT& get_x(Particle_rep& r) 
      inline FT& get_x(std::vector<FT>& C, unsigned pos)const;
      inline FT& get_y(std::vector<FT>& C, unsigned pos)const;
      inline FT& get_z(std::vector<FT>& C, unsigned pos)const;
     
      template <class DistanceMap>
      inline const FT& get_distance(const CovalentStructure& C, const DistanceMap& distances, const Particle_rep& p, const Particle_rep& q)const;

      template <class BondAngleMap>
      inline const FT& get_bond_angle(const CovalentStructure& C, const BondAngleMap& bond_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)const;

      template <class DihedralAngleMap>
      inline const FT& get_dihedral_angle(const CovalentStructure& C, const DihedralAngleMap& dihedral_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r,const Particle_rep& t)const;
	  
      Boolean_map_for_particles Computed_or_not;

      //! @}
      //! \name Functor
      //! @{

    public:

      //! Builds a conformation with cartesian coordinates from the input internal coordinates.
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      ConformationType
      operator()(const CovalentStructure& S, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles);
      //! @}
  
    };//end class T_Molecular_cartesian_coordinates





    //Implementation
    //i===============================================================================

    template <class ConformationType, class CovalentStructure>
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::T_Molecular_cartesian_coordinates(void)
    {

    }
    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    ConformationType
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    operator()(const CovalentStructure& S, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles)
    {
      std::vector<Particle_rep> particles(S.particles_begin(), S.particles_end());
      for(unsigned i = 0; i < particles.size(); i++)
        {
          this->Computed_or_not[particles[i]]=false;
        }
    std::vector<FT> C(particles.size()*3, 0);
    Torsion_angle_rep Initial_points = dihedral_angles.begin()->first;
	Particle_rep p1 = S.get_particle_rep(Initial_points,0);
	Particle_rep p2 = S.get_particle_rep(Initial_points,1);
	Particle_rep p3 = S.get_particle_rep(Initial_points,2);
	Particle_rep p4 = S.get_particle_rep(Initial_points,3);

	set_coordinates_0(S, C,p1);
	this->set_coordinates_1(S, C, distances,p1,p2);
	this->set_coordinates_2(S, C, distances, bond_angles,p1,p2,p3);
	Context ABC(3);
	ABC[0]=p1;ABC[1]=p2;ABC[2]=p3;
	this->expand(S, C, distances, bond_angles, dihedral_angles,ABC,p4);      
      ConformationType c;
      Conformation_traits::build(C.size(), C.begin(), C.end(), c);
      return c;
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_x(std::vector<FT>& C, unsigned pos)const
    {
      return C[3*pos];
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_y(std::vector<FT>& C, unsigned pos)const
    {
      return C[3*pos + 1];
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_z(std::vector<FT>& C, unsigned pos)const
    {
      return C[3*pos + 2];
    }

    template <class ConformationType, class CovalentStructure>
    template <class IndexMap>
    typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::Particle_rep
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_last_embedded_particle(const CovalentStructure& S, Particle_rep p, const IndexMap& indices)const
    {
      Particle_rep q = p;
      //Find the embedded bonded particle that is right before the current particle
      for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p); it != S.incident_bonds_end(p); it++)
	{
	  Particle_rep r = S.get_particle_rep(*it, 1);
	  if(indices.find(r) != indices.end())
	    if(q == p || q < r)
	      q = r;
	}
      return q;
    }

    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap>
    const typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_distance(const CovalentStructure& S, const DistanceMap& distances, const Particle_rep& p, const Particle_rep& q)const
    {
      Bond_rep b = S.get_canonical_rep(S.get_bond_rep(p, q).second);
      assert(distances.find(b) != distances.end());
      return distances.find(b)->second;
    }

    template <class ConformationType, class CovalentStructure>
    template <class BondAngleMap>
    const typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_bond_angle(const CovalentStructure& S, const BondAngleMap& bond_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)const
    {
      Bond_rep b1 = S.get_bond_rep(r, q).second;
      Bond_rep b2 = S.get_bond_rep(q, p).second;
      Bond_angle_rep a = S.get_canonical_rep(S.get_bond_angle_rep(b1, b2).second);
      assert(bond_angles.find(a) != bond_angles.end());
      return bond_angles.find(a)->second;
    }

    template <class ConformationType, class CovalentStructure>
    template <class DihedralAngleMap>
    const typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_dihedral_angle(const CovalentStructure& S, const DihedralAngleMap& dihedral_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r,const Particle_rep& t)const
    {
      Bond_rep b1 = S.get_bond_rep(t, r).second;
      Bond_rep b2 = S.get_bond_rep(r, q).second;
      Bond_rep b3 = S.get_bond_rep(q, p).second;
      Torsion_angle_rep a = S.get_canonical_rep(S.get_torsion_angle_rep(b1, b2, b3).second);
      assert(dihedral_angles.find(a) != dihedral_angles.end());
      return dihedral_angles.find(a)->second;
    }

    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::set_coordinates_0(const CovalentStructure& S, std::vector<FT>& Conf,const Particle_rep& A)
    {

      S.get_x(Conf, A) = 0;
      S.get_y(Conf, A) = 0;
      S.get_z(Conf, A) = 0;
    }

    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    set_coordinates_1(const CovalentStructure& S, std::vector<FT>& Conf, const DistanceMap& distances, const Particle_rep& A, const Particle_rep& B)
    {

      S.get_x(Conf, B) = 0;
      S.get_y(Conf, B) = 0;
      S.get_z(Conf, B) = this->get_distance(S, distances,A,B);
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap, class BondAngleMap>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    set_coordinates_2(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const Particle_rep& A, const Particle_rep& B, const Particle_rep& C)
    {    
      FT angle = this->get_bond_angle(S, bond_angles,A,B,C);
      FT dist = this->get_distance(S, distances,B,C);
      S.get_x(Conf, C) = 0;
      S.get_y(Conf, C) = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(angle)*dist;
      S.get_z(Conf, C) = S.get_z(Conf, B) - SBL::GT::Trigonometric_interval_kernel::Get_cosine()(angle)*dist;
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    set_coordinates_n(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles, const Particle_rep& particleD, const Particle_rep& particleC, const Particle_rep& particleB,const Particle_rep& particleA)
    {
      FT r = this->get_distance(S, distances,particleD,particleC);
      FT theta = this->get_bond_angle(S, bond_angles,particleD,particleC,particleB);
      FT psi = this->get_dihedral_angle(S, dihedral_angles,particleD,particleC,particleB,particleA);     
      FT BClength = this->get_distance(S, distances,particleC,particleB);
      FT D21 = -r*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(theta);
      FT D22 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(psi);
      FT D23 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(psi);
      FT AB1 = (S.get_x(Conf,particleB)-S.get_x(Conf,particleA));
      FT AB2 = (S.get_y(Conf,particleB)-S.get_y(Conf,particleA));
      FT AB3 = (S.get_z(Conf,particleB)-S.get_z(Conf,particleA));
      FT BC1 = (S.get_x(Conf,particleC)-S.get_x(Conf,particleB))/BClength;
      FT BC2 = (S.get_y(Conf,particleC)-S.get_y(Conf,particleB))/BClength;
      FT BC3 = (S.get_z(Conf,particleC)-S.get_z(Conf,particleB))/BClength;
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
      FT D1 = M11*D21 + M12*D22 + M13*D23 + S.get_x(Conf,particleC);
      FT D2 = M21*D21 + M22*D22 + M23*D23 + S.get_y(Conf,particleC);
      FT D3 = M31*D21 + M32*D22 + M33*D23 + S.get_z(Conf,particleC);
      S.get_x(Conf, particleD) = D1;
      S.get_y(Conf, particleD) = D2;
      S.get_z(Conf, particleD) = D3;
    }
    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    expand(const CovalentStructure& S, std::vector<FT>& Conf, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles, const Context& ABC,const Particle_rep& D)
	{
		Particle_rep particle_to_place;
		Particle_rep next_particle;
		Context context_to_place_particle(3);
		Context context_to_place_next_particle(3);
	  	Stack_Points_to_compute stack_Points_to_compute;
		Stack_Context_to_compute_points stack_Context_to_compute_points;
		this->Computed_or_not[ABC[0]]=true;
		this->Computed_or_not[ABC[1]]=true;
		this->Computed_or_not[ABC[2]]=true;
		this->Computed_or_not[D]=true;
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
			set_coordinates_n(S, Conf, distances, bond_angles, dihedral_angles,particle_to_place,context_to_place_particle[2],context_to_place_particle[1],context_to_place_particle[0]);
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

  }//end namespace CSB

}//end namespace SBL

#endif
