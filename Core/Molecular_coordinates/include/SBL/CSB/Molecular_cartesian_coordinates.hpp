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
   \brief Computes the cartesian coordinates from a set of internal coordinates and the covalent structure of a molecular conformation.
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

#include <SBL/Models/Conformation_traits.hpp>

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class ConformationType, class CovalentStructure> class T_Molecular_cartesian_coordinates;

    /**
       \sbl_add_package_main_class{Molecular_coordinates, T_Molecular_cartesian_coordinates,
       Computes the cartesian coordinates from the internal coordinates and the covalent structure of a molecular conformation.,

       \details Computes the cartesian coordinates from the internal coordinates and the covalent structure of a molecular conformation.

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

      typedef SBL::Models::T_Conformation_traits<ConformationType> Conformation_traits;
      typedef typename Conformation_traits::FT                                                                FT;

      typedef typename Covalent_structure::Particle_rep                                                    Particle_rep;

      typedef typename Covalent_structure::Bond_rep                                                        Bond_rep;

      typedef typename Covalent_structure::Bond_angle_rep                                                  Bond_angle_rep;

      typedef typename Covalent_structure::Torsion_angle_rep                                               Torsion_angle_rep;

      typedef typename Covalent_structure::Particles_iterator                                              Particles_iterator;

      typedef typename Covalent_structure::Bonds_iterator                                                  Bonds_iterator;

      typedef typename Covalent_structure::Bond_angles_iterator                                            Bond_angles_iterator;

      typedef typename Covalent_structure::Dihedral_angles_iterator                                        Dihedral_angles_iterator;

      typedef typename Covalent_structure::Incident_bonds_iterator                                         Incident_bonds_iterator;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Builds an empty covalent structure.
      inline T_Molecular_cartesian_coordinates(void);
      
      //! @}
      //! \name Cartesian calculations
      //! @{
  
    private:
      
      inline FT& get_x(std::vector<FT>& C, unsigned pos)const;
      
      inline FT& get_y(std::vector<FT>& C, unsigned pos)const;
      
      inline FT& get_z(std::vector<FT>& C, unsigned pos)const;

      template <class IndexMap>
      inline Particle_rep get_last_embedded_particle(const CovalentStructure& S, Particle_rep p, const IndexMap& indices)const;
      
      template <class ParticleMap, class DistanceMap, class IndexMap>
      inline const FT& get_distance(const CovalentStructure& C, unsigned pos, const ParticleMap& particles, const DistanceMap& distances, const IndexMap& indices)const;

      template <class ParticleMap, class BondAngleMap, class IndexMap>
      inline const FT& get_bond_angle(const CovalentStructure& C, unsigned pos, const ParticleMap& particles, const BondAngleMap& bond_angles, const IndexMap& indices)const;

      template <class ParticleMap, class DihedralAngleMap, class IndexMap>
      inline const FT& get_dihedral_angle(const CovalentStructure& C, unsigned pos, const ParticleMap& particles, const DihedralAngleMap& dihedral_angles, const IndexMap& indices)const;

      //Set the cartesian coordinates of the first particle of C
      inline void set_coordinates_0(const CovalentStructure& S, std::vector<FT>& C)const;
      
      //Set the cartesian coordinates of the second particle of C
      template <class ParticleMap, class DistanceMap, class IndexMap>
      inline void set_coordinates_1(const CovalentStructure& S, std::vector<FT>& C, const ParticleMap& particles, const DistanceMap& distances, const IndexMap& indices)const;
      
      //Set the cartesian coordinates of the third particle of C
      template <class IndexMap, class ParticleMap, class DistanceMap, class BondAngleMap>
      inline void set_coordinates_2(const CovalentStructure& S, std::vector<FT>& C, const IndexMap& indices, const ParticleMap& particles, const DistanceMap& distances, const BondAngleMap& bond_angles)const;
      
      //Set the cartesian coordinates of the ith particle of C, i > 2
      template <class IndexMap, class ParticleMap, class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      inline void set_coordinates_n(unsigned pos, const CovalentStructure& S, std::vector<FT>& C, const IndexMap& indices, const ParticleMap& particles, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles)const;
      
      //Set the cartesian coordinates of the ith particle of C
      template <class IndexMap, class ParticleMap, class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      inline void set_coordinates(unsigned pos, const CovalentStructure& S, std::vector<FT>& C, const IndexMap& indices, const ParticleMap& particles, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles)const;

      //! @}
      //! \name Functor
      //! @{

    public:

      //! Builds a conformation with cartesian coordinates from the input internal coordinates.
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      ConformationType
      operator()(const CovalentStructure& S, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles)const;

      //! @}
  
    };//end class T_Molecular_cartesian_coordinates

    //Implementation

    template <class ConformationType, class CovalentStructure>
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::T_Molecular_cartesian_coordinates(void)
    {
    }

    template <class ConformationType, class CovalentStructure>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    ConformationType
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    operator()(const CovalentStructure& S, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles)const
    {
      //Map the embedded particles to successive indices.
      std::vector<Particle_rep> particles(S.particles_begin(), S.particles_end());
      std::map<Particle_rep, unsigned> indices;
      

      //Initialize the conformation to build.
      std::vector<FT> C(particles.size()*3, 0);

      //Build each particle
      for(unsigned i = 0; i < particles.size(); i++)
	{
	  indices.insert(std::make_pair(particles[i], i));
	  this->set_coordinates(i, S, C, indices, particles, distances, bond_angles, dihedral_angles);
	}
      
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
	    if(q < r)
	      q = r;
	}
      return q;
    }

    template <class ConformationType, class CovalentStructure>
    template <class ParticleMap, class DistanceMap, class IndexMap>
    const typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_distance(const CovalentStructure& S, unsigned pos, const ParticleMap& particles, const DistanceMap& distances, const IndexMap& indices)const
    {
      Particle_rep p = particles[pos];
      Particle_rep q = this->get_last_embedded_particle(S, p, indices);
      Bond_rep b = S.get_bond_rep(p, q).second;
      if(distances.find(b) == distances.end())
	b = S.get_bond_rep(q, p).second;
      assert(distances.find(b) != distances.end());
      return distances.find(b)->second;
    }

    template <class ConformationType, class CovalentStructure>
    template <class ParticleMap, class BondAngleMap, class IndexMap>
    const typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_bond_angle(const CovalentStructure& S, unsigned pos, const ParticleMap& particles, const BondAngleMap& bond_angles, const IndexMap& indices)const
    {
      Particle_rep p = particles[pos];
      Particle_rep q = this->get_last_embedded_particle(S, p, indices);
      Particle_rep r = this->get_last_embedded_particle(S, q, indices);
      Bond_rep b1 = S.get_bond_rep(r, q).second;
      Bond_rep b2 = S.get_bond_rep(q, p).second;
      Bond_angle_rep a = S.get_bond_angle_rep(b1, b2).second;
      assert(bond_angles.find(a) != bond_angles.end());
      return bond_angles.find(a)->second;
    }

    template <class ConformationType, class CovalentStructure>
    template <class ParticleMap, class DihedralAngleMap, class IndexMap>
    const typename T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::FT&
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    get_dihedral_angle(const CovalentStructure& S, unsigned pos, const ParticleMap& particles, const DihedralAngleMap& dihedral_angles, const IndexMap& indices)const
    {
      Particle_rep p = particles[pos];
      Particle_rep q = this->get_last_embedded_particle(S, p, indices);
      Particle_rep r = this->get_last_embedded_particle(S, q, indices);
      Particle_rep t = this->get_last_embedded_particle(S, r, indices);
      Bond_rep b1 = S.get_bond_rep(t, r).second;
      Bond_rep b2 = S.get_bond_rep(r, q).second;
      Bond_rep b3 = S.get_bond_rep(q, p).second;
      Torsion_angle_rep a = S.get_torsion_angle_rep(b1, b2, b3).second;
      assert(dihedral_angles.find(a) != dihedral_angles.end());
      return dihedral_angles.find(a)->second;
    }

    template <class ConformationType, class CovalentStructure>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    set_coordinates_0(const CovalentStructure& S, std::vector<FT>& C)const
    {
      unsigned pos = 0;
      this->get_x(C, pos) = 0;
      this->get_y(C, pos) = 0;
      this->get_z(C, pos) = 0;
    }

    template <class ConformationType, class CovalentStructure>
    template <class ParticleMap, class DistanceMap, class IndexMap>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    set_coordinates_1(const CovalentStructure& S, std::vector<FT>& C, const ParticleMap& particles, const DistanceMap& distances, const IndexMap& indices)const
    {
      unsigned pos = 1;
      this->get_x(C, pos) = 0;
      this->get_y(C, pos) = 0;
      this->get_z(C, pos) = this->get_distance(S, pos, particles, distances, indices);
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class IndexMap, class ParticleMap, class DistanceMap, class BondAngleMap>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    set_coordinates_2(const CovalentStructure& S, std::vector<FT>& C, const IndexMap& indices, const ParticleMap& particles, const DistanceMap& distances, const BondAngleMap& bond_angles)const
    {      
      unsigned pos = 2;  
      FT angle = this->get_bond_angle(S, pos, particles, bond_angles, indices);
      FT dist = this->get_distance(S, pos, particles, distances, indices);
      
      Particle_rep q = this->get_last_embedded_particle(S, particles[pos], indices);
	
      this->get_x(C, pos) = 0;
      this->get_y(C, pos) = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(angle)*dist;
      this->get_z(C, pos) = this->get_z(C, indices.find(q)->second) - SBL::GT::Trigonometric_interval_kernel::Get_cosine()(angle)*dist;
    }
    
    template <class ConformationType, class CovalentStructure>
    template <class IndexMap, class ParticleMap, class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    set_coordinates_n(unsigned pos, const CovalentStructure& S, std::vector<FT>& C, const IndexMap& indices, const ParticleMap& particles, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles)const
    {
      FT r = this->get_distance(S, pos, particles, distances, indices);
      FT theta = this->get_bond_angle(S, pos, particles, bond_angles, indices);
      FT psi = this->get_dihedral_angle(S, pos, particles, dihedral_angles, indices);
      
      Particle_rep q1 = this->get_last_embedded_particle(S, particles[pos], indices);
      unsigned pos1 = indices.find(q1)->second;
      Particle_rep q2 = this->get_last_embedded_particle(S, q1, indices);
      unsigned pos2 = indices.find(q2)->second;
      Particle_rep q3 = this->get_last_embedded_particle(S, q2, indices);
      unsigned pos3 = indices.find(q3)->second;
      
      FT dm1 = this->get_distance(S, pos1, particles, distances, indices);
      FT dm2 = this->get_distance(S, pos2, particles, distances, indices);
      
      FT D21 = -r*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(theta);
      FT D22 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(psi);
      FT D23 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(psi);
      FT AB1 = (this->get_x(C, pos2)-this->get_x(C, pos3))/dm2;
      FT AB2 = (this->get_y(C, pos2)-this->get_y(C, pos3))/dm2;
      FT AB3 = (this->get_z(C, pos2)-this->get_z(C, pos3))/dm2;
      FT BC1 = (this->get_x(C, pos1)-this->get_x(C, pos2))/dm1;
      FT BC2 = (this->get_y(C, pos1)-this->get_y(C, pos2))/dm1;
      FT BC3 = (this->get_z(C, pos1)-this->get_z(C, pos2))/dm1;
      FT N1 = AB2*BC3 - BC2*AB3;
      FT N2 = BC1*AB3 - AB1*BC3;
      FT N3 = AB1*BC2 - BC1*AB2;
      FT DN = CGAL::sqrt(N1*N1 + N2*N2 + N3*N3);
      N1 /= DN; N2 /= DN; N3 /= DN;
      FT Y1 = N2*BC3 - BC2*N3;
      FT Y2 = BC1*N3 - N1*BC3;
      FT Y3 = N1*BC2 - BC1*N2;
      FT M11 = BC1;
      FT M21 = BC2;
      FT M31 = BC3;
      FT M12 = Y1;
      FT M22 = Y2;
      FT M32 = Y3;
      FT M13 = N1;
      FT M23 = N2;
      FT M33 = N3;
      FT D1 = M11*D21 + M12*D22 + M13*D23;
      FT D2 = M21*D21 + M22*D22 + M23*D23;
      FT D3 = M31*D21 + M32*D22 + M33*D23;

      this->get_x(C, pos) = this->get_x(C, pos1) + D1;
      this->get_y(C, pos) = this->get_y(C, pos1) + D2;
      this->get_z(C, pos) = this->get_z(C, pos1) + D3;
    }

    template <class ConformationType, class CovalentStructure>
    template <class IndexMap, class ParticleMap, class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    void
    T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    set_coordinates(unsigned pos, const CovalentStructure& S, std::vector<FT>& C, const IndexMap& indices, const ParticleMap& particles, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles)const
    {
      switch(pos)
	{
	case 0  : set_coordinates_0(S, C);break;
	case 1  : set_coordinates_1(S, C, particles, distances, indices);break;
	case 2  : set_coordinates_2(S, C, indices, particles, distances, bond_angles);break;
	default : set_coordinates_n(pos, S, C, indices, particles, distances, bond_angles, dihedral_angles);break;
	}
    }

  }//end namespace CSB

}//end namespace SBL

#endif
