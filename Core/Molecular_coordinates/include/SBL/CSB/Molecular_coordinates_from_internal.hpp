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
//				   Timothée O'Donnell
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


    public:

      //! Builds an empty covalent structure.
      inline T_Molecular_cartesian_coordinates(void);

    private:
      //Set the cartesian coordinates of the first particle of C
      inline void set_coordinates_0(const CovalentStructure& S, std::vector<FT>& C,const unsigned pos)const;
      template <class IndexMap, class ParticleMap, class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      void expand(const CovalentStructure& S, std::vector<FT>& Conf, const IndexMap& indices, const ParticleMap& particles, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,const Particle_rep& A,const Particle_rep& B,const Particle_rep& C,const Particle_rep& D)const;
      //Set the cartesian coordinates of the second particle of C
      template <class ParticleMap, class DistanceMap, class IndexMap>
      inline void set_coordinates_1(const CovalentStructure& S, std::vector<FT>& C, const ParticleMap& particles, const DistanceMap& distances, const IndexMap& indices, const Particle_rep& p, const Particle_rep& q,const unsigned pos)const;
      

      //Set the cartesian coordinates of the third particle of C
      template <class IndexMap, class ParticleMap, class DistanceMap, class BondAngleMap>
      inline void set_coordinates_2(const CovalentStructure& S, std::vector<FT>& C, const IndexMap& indices, const ParticleMap& particles, const DistanceMap& distances, const BondAngleMap& bond_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r,const unsigned pos)const;
      
      //Set the cartesian coordinates of the ith particle of C, i > 2
      template <class IndexMap, class ParticleMap, class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      inline void set_coordinates_n(const CovalentStructure& S, std::vector<FT>& C, const IndexMap& indices, const ParticleMap& particles, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r,const Particle_rep& t)const;

      inline FT& get_x(std::vector<FT>& C, unsigned pos)const;
      inline FT& get_y(std::vector<FT>& C, unsigned pos)const;
      inline FT& get_z(std::vector<FT>& C, unsigned pos)const;

      template <class DistanceMap>
      inline const FT& get_distance(const CovalentStructure& C, const DistanceMap& distances, const Particle_rep& p, const Particle_rep& q)const;

      template <class BondAngleMap>
      inline const FT& get_bond_angle(const CovalentStructure& C, const BondAngleMap& bond_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)const;

      template <class DihedralAngleMap>
      inline const FT& get_dihedral_angle(const CovalentStructure& C, const DihedralAngleMap& dihedral_angles, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r,const Particle_rep& t)const;

    public:

      //! Builds a conformation with cartesian coordinates from the input internal coordinates.
      template <class DistanceMap, class BondAngleMap, class DihedralAngleMap>
      ConformationType
      operator()(const CovalentStructure& S, const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles)const;
      //! @}
  
    };//end class T_Molecular_cartesian_coordinates


























