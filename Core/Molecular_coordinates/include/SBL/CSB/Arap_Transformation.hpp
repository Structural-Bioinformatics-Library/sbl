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
    template <class ConformationType, class CovalentStructure, class Weights> class T_Arap_transformation;

    /**
       \sbl_add_package_main_class{Molecular_coordinates, T_Arap_transformation,
       Computes the cartesian coordinates from a set of internal coordinates\, the covalent structure of a molecule\, and rigid bodies.,

       \details  Computes the cartesian coordinates from a set of internal coordinates\, the covalent structure of a molecule\, and rigid bodies.

       \tparam ConformationType Representation of the output conformation with cartesian coordinates.

       \tparam CovalentStructure Graph representing the covalent structure of a conformation.
       }
    */
    template <class ConformationType, class CovalentStructure, class Weights>
    class T_Arap_transformation
    {

      //Types

    public:

      typedef T_Arap_transformation
      <ConformationType, CovalentStructure, Weights>                                                                Self;

      typedef CovalentStructure                                                                            Covalent_structure;

      typedef SBL::Models::T_Conformation_traits<ConformationType>                                         Conformation_traits;
      
      typedef typename Conformation_traits::FT                                                             FT;
      
      typedef typename Covalent_structure::Particle_rep                                                    Particle_rep;
      
      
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

      typedef typename std::pair<Particle_rep,Matrix>                                                      Cell;

      typedef typename std::vector<Cell>                                                                   Cells;

      typedef Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>                                            Matrix;

  
    private:

      inline FT& get_x(std::vector<FT>& C, unsigned pos)const;
      
      inline FT& get_y(std::vector<FT>& C, unsigned pos)const;
      
      inline FT& get_z(std::vector<FT>& C, unsigned pos)const;




    public:

      //! Builds a conformation with cartesian coordinates from the input internal coordinates.
      ConformationType
      operator()(const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles,const ConformationType& Conf);
      void operator()(const CovalentStructure& S,const Context& ABC, Particle_rep D);
      Cell ComputeCell(const CovalentStructure& S, const ConformationType& Initial_conformation,i);
      Matrix ComputeRotation(Cell Initial_cell, Cell Updated_cell);
      void UpdatePositions(std::vector<Matrix>& Rotations,ConformationType Target_conformation,Matrix Initial_positions,std::vector<Particle_rep>& Constrained_vertices,Matrix& L);
      //! @}
  
    };//end class T_Arap_transformation


    
    template <class ConformationType, class CovalentStructure, class Weights>
    void
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    operator()(const CovalentStructure& S,const ConformationType& Initial_conformation,ConformationType& Target_conformation,const std::vector<Particle_rep>& Constrained_vertices,const unsigned& num_iter,Weights W)
    {
        Matrix Initial_Positions=this->Vector_to_matrix(Initial_conformation);
        Matrix Updated_Positions=this->Vector_to_matrix(Target_conformation);
        Cells Cells_initial;
        Cells Cells_mod(Initial_conformation.size()/3);
        std::vector<Matrix> Rotations;
        for(unsigned i=0; i<Initial_conformation.size()/3;i++)
        {
            Cells_initial.push_back(this->ComputeCell(S,Initial_Positions,i));
        }
        Matrix L(Cells_initial.size(), Cells_initial.size());
        This->Fill_Laplacian_matrix(L,W,S);
        Matrix PP(3, Cells_initial.size());
        Matrix B(3, Cells_initial.size());
        for(unsigned k=0;k<num_iter;k++)
        {
            for(unsigned i=0;i<Initial_conformation.size()/3;i++)
            {
                Cells_mod[i]=this->ComputeCell(S,Updated_Positions,i);
                Rotations.push_back(this->ComputeRotation(Cells_initial[i],Cells_mod[i]));
            }
            this->UpdatePositions(Rotations,Updated_Positions,Initial_Positions,Constrained_vertices,L);
        }
        Target_conformation=this->Matrix_to_vector(Updated_Positions);
    }
    template <class ConformationType, class CovalentStructure, class Weights>
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    Cell
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    ComputeCell(const CovalentStructure& S, const ConformationType& Initial_conformation,i)
    {
        Cell Celli;
        Matrix Position(3,1);
        for(Incident_bonds_iterator it = S.incident_bonds_begin(particles[pnum]); it != S.incident_bonds_end(particles[pnum]); it++)
        {
          Cell Celli;
          Particle_rep q = S.get_particle_rep(*it, 1);
          Celli->first=q;
          Position(0,0)=Initial_conformation[q*3];
          Position(1,0)=Initial_conformation[q*3+1];
          Position(2,0)=Initial_conformation[q*3+2];
          Celli->second=Position;
        }
        return Celli;
    }

    template <class ConformationType, class CovalentStructure, class Weights>
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    Matrix
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    ComputeRotation(Cell Initial_cell, Cell Updated_cell)
    {
        unsigned dimension=3;
        Matrix X(3, Initial_cell.size());
        Matrix Y(3, Initial_cell.size());
        for(unsigned i = 0; i < Cells[pnum].size(); i++)
        {

            for(unsigned j = 0; j < 3; j++)
            {
                X(j, i) = (Initial_cell[i]->second[j] - C[particles[pnum]+j]);
                Y(j, i) = (Updated_cell[i]->second[j] - C2[particles[pnum]+j]);
            }
        }
        Matrix C(dimension, dimension);
        C = Y * X.transpose();
        Eigen::JacobiSVD<Matrix> svd(C, Eigen::ComputeFullU | Eigen::ComputeFullV);
        Matrix V = svd.matrixU();
        Matrix W = svd.matrixV();
        Matrix E(dimension,dimension);
        for(unsigned i = 0; i < dimension; i++)
        {
            for(unsigned j = 0; j < dimension; j++)
            {
                if(i == j && i + 1 < dimension)
                  E(i, j) = 1;
                else if(i == j && i + 1 == dimension)
                  E(i, j) = CGAL::sign(C.determinant());
                else
                  E(i, j) = 0;
            }

        }

        Matrix R = W * E * V.transpose();
        return R;
    }
    template <class ConformationType, class CovalentStructure, class Weights>
    void
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    Fill_Laplacian_Matrix(Matrix& L,Weights W,CovalentStructure S)
    {
        Matrix D(W.rows(),W.cols());
        for(unsigned i=0;i<W.rows();i++)
        {
            for(usigned j=0;j<W.cols();j++)
            {
                D(i,i)+=W(i,j);
            }
        }
        L=D-W;
    }
    template <class ConformationType, class CovalentStructure, class Weights>
    void
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    UpdatePositions(std::vector<Matrix>& Rotations,Matrix& Updated_Positions,Matrix& Initial_positions,std::vector<Particle_rep>& Constrained_vertices,Matrix& L)
    {
        Matrix B(3,L.rows());
        for(unsigned i=0;i<W.rows();i++)
        {
            for(unsigned j=0;j<W.rows();j++)
            {
                B.row(i)+=W(i,j)/2(Rotations[i]+Rotations[j])*(Initial_positions.row(i)-Initial_positions.row(j));
            }
        }
        Updated_Positions=L.inverse()*B;
    }
    template <class ConformationType, class CovalentStructure, class Weights>
    void
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    Vector_to_matrix(ConformationType& Positions)
    {
        Matrix P(3,Positions.size()/3);
        for(unsigned i=0;i<Positions.size();i++)
        {
            P(i/3,i%3)=Positions[i];
        }
    }
    template <class ConformationType, class CovalentStructure, class Weights>
    void
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    Matrix_to_vector(Matrix& P)
    {
        ConformationType Positions(P.size());
        for(unsigned i=0;i<Positions.size();i++)
        {
            Positions[i]=P(i/3,i%3);
        }
    }
  }//end namespace CSB

}//end namespace SBL

#endif
