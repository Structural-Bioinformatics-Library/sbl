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
    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering> class T_Molecular_cartesian_coordinates_from_internal_for_move_set;

    /**
       \sbl_add_package_main_class{Molecular_coordinates, T_Molecular_cartesian_coordinates_from_internal_for_move_set,
       Computes the cartesian coordinates from the internal coordinates and the covalent structure of a molecular conformation.,

       \details Computes the cartesian coordinates from the internal coordinates and the covalent structure of a molecular conformation.

       \tparam ConformationType Representation of the output conformation with cartesian coordinates.

       \tparam CovalentStructure Graph representing the covalent structure of a conformation.
       }
    */
    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    class T_Molecular_cartesian_coordinates_from_internal_for_move_set
    {

      //Types

    public:

      typedef T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>                      Self;

      typedef CovalentStructure                                                                            Covalent_structure;

      typedef SBL::Models::T_Conformation_traits<ConformationType> Conformation_traits;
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
      typedef typename CovalentStructureWithOrdering::Context_iterator   Context_iterator;
      typedef typename CovalentStructureWithOrdering::Particle_iterator  Particle_iterator;
      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Builds an empty covalent structure.
      inline T_Molecular_cartesian_coordinates_from_internal_for_move_set(void);
      
      //! @}
      //! \name Cartesian calculations
      //! @{
      //! @}
      //! \name Constructors
      //! @{
  
    private:

      //Set the cartesian coordinates of the first particle of C
      inline void set_coordinates_0(const CovalentStructure& S, std::vector<FT>& Conf,const Particle_rep& A)const;
      //Set the cartesian coordinates of the second particle of C
      template < class DistanceMap>
      inline void set_coordinates_1(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const Context& A, const Particle_rep& B)const;
      //Set the cartesian coordinates of the third particle of C
      template < class DistanceMap, class BondAngleMap>
      inline void set_coordinates_2(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const Context& AB, const Particle_rep& C)const;
      //Set the cartesian coordinates of a particle given three others
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      inline void set_coordinates_n(const CovalentStructure& S, std::vector<FT>& Conf, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,  const Particle_rep& particleD, const Context& ABC)const;
      inline FT& get_x(std::vector<FT>& C, unsigned pos)const;
      inline FT& get_y(std::vector<FT>& C, unsigned pos)const;
      inline FT& get_z(std::vector<FT>& C, unsigned pos)const;
     
      template <class DistanceMap>
      inline const FT& get_distance(const CovalentStructure& C, const DistanceMap& distances, const Particle_rep& p, const Particle_rep& q)const;

      template <class BondAngleMap>
      inline const FT& get_bond_angle(const CovalentStructure& C, const BondAngleMap& bond_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)const;

      template <class DihedralAngleMap>
      inline const FT& get_dihedral_angle(const CovalentStructure& C, const DihedralAngleMap& dihedral_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r,const Particle_rep& t)const;
	  

      //! @}
      //! \name Functor
      //! @{

    public:

      //! Builds a conformation with cartesian coordinates from the input internal coordinates.
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      ConformationType
      operator()(const CovalentStructure& S, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,const ConformationType& Conf,  CovalentStructureWithOrdering& Swo)const;
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      ConformationType
      operator()(const CovalentStructure& S, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,  CovalentStructureWithOrdering& Swo)const;
      //! @}
  
    };//end class T_Molecular_cartesian_coordinates_from_internal_for_move_set





    //Implementation
    //i===============================================================================

    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::T_Molecular_cartesian_coordinates_from_internal_for_move_set(void)
    {

    }
    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    ConformationType
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    operator()(const CovalentStructure& S, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,const ConformationType& Conf, CovalentStructureWithOrdering& Swo)const
    {
		std::vector<FT> C=Conf;
		if (Swo.found_path_in_rigid_body)
		{
		 	for(std::pair<Context_iterator,Particle_iterator> it(Swo.Context_iterator_begin(),Swo.Particle_iterator_begin()); it.first!=Swo.Context_iterator_end();it.first++,it.second++)
			{
				set_coordinates_n(S, C, distances, bond_angles, dihedral_angles,*it.second,*it.first);
			}
			ConformationType c;
			Conformation_traits::build(C.size(), C.begin(), C.end(), c);
			return c;
		}
		else
		{
			ConformationType c=operator()(S, distances,bond_angles,dihedral_angles,Swo);
			return c;
		}

    }
    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    ConformationType
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    operator()(const CovalentStructure& S, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles, CovalentStructureWithOrdering& Swo)const
    {
		std::vector<FT> C(Swo.Particle_vector.size()*3);
		std::pair<Context_iterator,Particle_iterator> it(Swo.Context_iterator_begin(),Swo.Particle_iterator_begin());
		set_coordinates_0(S,C,*it.second);
		it.first++,it.second++;
		set_coordinates_1(S,C,distances,*it.first,*it.second);
		it.first++,it.second++;
		set_coordinates_2(S,C,distances,bond_angles,*it.first,*it.second);
		it.first++,it.second++;
		while(it.first!=Swo.Context_iterator_end())
		{
			set_coordinates_n(S, C, distances, bond_angles, dihedral_angles,*it.second,*it.first);
			it.first++;it.second++;
		}
		ConformationType c;
		Conformation_traits::build(C.size(), C.begin(), C.end(), c);
		return c;
    }
    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    typename T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::FT&
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    get_x(std::vector<FT>& C, unsigned pos)const
    {
      return C[3*pos];
    }

    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    typename T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::FT&
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    get_y(std::vector<FT>& C, unsigned pos)const
    {
      return C[3*pos + 1];
    }

    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    typename T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::FT&
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    get_z(std::vector<FT>& C, unsigned pos)const
    {
      return C[3*pos + 2];
    }



    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    template <class DistanceMap>
    const typename T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::FT&
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    get_distance(const CovalentStructure& S, const DistanceMap& distances, const Particle_rep& p, const Particle_rep& q)const
    {
      Bond_rep b = S.get_cannonized_rep(S.get_bond_rep(p, q).second);
      assert(distances.find(b) != distances.end());
      return distances.find(b)->second;
    }

    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    template <class BondAngleMap>
    const typename T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::FT&
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    get_bond_angle(const CovalentStructure& S, const BondAngleMap& bond_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)const
    {
      Bond_rep b1 = S.get_bond_rep(r, q).second;
      Bond_rep b2 = S.get_bond_rep(q, p).second;
      Bond_angle_rep a = S.get_cannonized_rep(S.get_bond_angle_rep(b1, b2).second);
      assert(bond_angles.find(a) != bond_angles.end());
      return bond_angles.find(a)->second;
    }

    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    template <class DihedralAngleMap>
    const typename T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::FT&
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    get_dihedral_angle(const CovalentStructure& S, const DihedralAngleMap& dihedral_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r,const Particle_rep& t)const
    {
      Bond_rep b1 = S.get_bond_rep(t, r).second;
      Bond_rep b2 = S.get_bond_rep(r, q).second;
      Bond_rep b3 = S.get_bond_rep(q, p).second;
      Torsion_angle_rep a = S.get_cannonized_rep(S.get_torsion_angle_rep(b1, b2, b3).second);
      assert(dihedral_angles.find(a) != dihedral_angles.end());
      return dihedral_angles.find(a)->second;
    }

    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    void
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::set_coordinates_0(const CovalentStructure& S, std::vector<FT>& Conf,const Particle_rep& A)const
    {

      S.get_x(Conf, A) = 0;
      S.get_y(Conf, A) = 0;
      S.get_z(Conf, A) = 0;
    }

    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    template <class DistanceMap>
    void
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    set_coordinates_1(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const Context& A, const Particle_rep& B)const
    {

      S.get_x(Conf, B) = 0;
      S.get_y(Conf, B) = 0;
      S.get_z(Conf, B) = this->get_distance(S, distances,A[0],B);
    }
    
    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    template <class DistanceMap, class BondAngleMap>
    void
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    set_coordinates_2(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const Context& AB, const Particle_rep& C)const
    {    
      FT angle = this->get_bond_angle(S, bond_angles,AB[0],AB[1],C);
      FT dist = this->get_distance(S, distances,AB[1],C);
      S.get_x(Conf, C) = 0;
      S.get_y(Conf, C) = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(angle)*dist;
      S.get_z(Conf, C) = S.get_z(Conf, AB[1]) - SBL::GT::Trigonometric_interval_kernel::Get_cosine()(angle)*dist;
    }
    
    template <class ConformationType, class CovalentStructure,class CovalentStructureWithOrdering>
    template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
    void
    T_Molecular_cartesian_coordinates_from_internal_for_move_set<ConformationType, CovalentStructure, CovalentStructureWithOrdering>::
    set_coordinates_n(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles, const Particle_rep& particleD, const Context& ABC)const
    {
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
