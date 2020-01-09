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

/* Todo

* naming of classes
* refs and const refs
* restraints
* comments

*/
namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class ConformationType, class CovalentStructure, class Weights> class T_Arap_transformation;

    /**
       \sbl_add_package_main_class{Molecular_coordinates, T_Arap_transformation,
       Computes the updated positions of a conformation given the initial ones\, the covalent structure of a molecule\, the constrained vertices\, the weights \, and the number of iterative steps.,

       \details  Computes the updated positions of a conformation given the initial ones\, the covalent structure of a molecule\, the constrained vertices\, the weights \, and the number of iterative steps..

       \tparam Molecular Covalent structure
       \tparam constrained vertices
       \tparam number of iterative steps
       \tparam weights of corresponding edges in a matrix
       \tparam The initial conformation
       \tparam Conformation for the updated conformation with the position of constrained vertices

       }
    */
    template <class ConformationType, class CovalentStructure, class Weights>
    class T_Arap_transformation
    {

      //Types

    public:

      typedef T_Arap_transformation
      <ConformationType, CovalentStructure, Weights>                                                       Self;

      typedef CovalentStructure                                                                            Covalent_structure;

      typedef SBL::Models::T_Conformation_traits<ConformationType>                                         Conformation_traits;
      
      typedef typename Conformation_traits::FT                                                             FT;
      
      typedef typename Covalent_structure::Particle_rep                                                    Particle_rep;
      
      
    private:
      
      typedef typename Covalent_structure::Bond_rep                                                        Bond_rep;
      //typedef typename Covalent_structure::Bond_angle_rep                                                  Bond_angle_rep;
      //typedef typename Covalent_structure::Torsion_angle_rep                                               Torsion_angle_rep;
      typedef typename Covalent_structure::Particles_iterator                                              Particles_iterator;
      typedef typename Covalent_structure::Bonds_iterator                                                  Bonds_iterator;
      //typedef typename Covalent_structure::Bond_angles_iterator                                            Bond_angles_iterator;
      //typedef typename Covalent_structure::Dihedral_angles_iterator                                        Dihedral_angles_iterator;
      typedef typename Covalent_structure::Incident_bonds_iterator                                         Incident_bonds_iterator; 
      typedef typename std::vector<Particle_rep>::const_iterator                                           Particle_iterator;
      typedef typename Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>                                   Positions;//3 by n matrix storing positions
      typedef typename Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>                                   Laplacian;//This corresponds to the discrete Laplace-Beltrami operator
      typedef typename Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>                                   Matrix;
      typedef typename Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>                                   Atom_coordinates;//3 by one matrix defining positions
      // do not copy information!!!!!!!!!!!!!!!!!!!!!!!!!!!1
      //typedef typename std::pair<Particle_rep,Atom_coordinates>                                            Cell;
      typedef typename std::pair<Particle_rep&,Matrix>                                                      Cell;//Coresponds to all atom and their positions with an edge to a common centre atom
      //typedef typename std::pair<Particle_rep*,Matrix>                                                      Cell;


      typedef typename std::vector<Cell>                                                                   Cells;//vector of Cells

  





    public:

      //! Updates the coordinates of a conformation using an initial one by performing a given k iterative steps of the ARAP transformation in accordance with specific constraints.
      
      void operator()(const CovalentStructure& S,const ConformationType& Initial_conformation,ConformationType& Target_conformation,const std::vector<Particle_rep>& Constrained_vertices,const unsigned& num_iter,Weights W);

      // Computes the Cell composed of atom ids and positions direcly connected to an atom i.
      Cell compute_cell(const CovalentStructure& S, const Matrix& Initial_conformation,Particle_rep& Centre);

      // Updates positions in a Cell.
      void compute_cell(const CovalentStructure& S, const Matrix& Updated_conformation,Particle_rep& Centre,Cell& Celli);

      // Fills the given laplacian Matrix L using the given weights.
      void fill_laplacian_matrix(Laplacian& L,Weights& W);

      // Computes the rotation that minimises local ARAP energy between initial and updated cells.
      Matrix compute_rotation(Cell& Initial_cell, Cell& Updated_cell);

      // Updates the Rotation in a given matrix.
      void compute_rotation(Cell& Initial_cell, Cell& Updated_cell,Matrix& R);

      // Updates the positions to those that minimise ARAP energy given the corresponding rotations.
      void update_positions(std::vector<Matrix>& Rotations,Matrix& Updated_Positions,Matrix& Initial_positions,std::vector<Particle_rep>& Constrained_vertices,Laplacian& L, Matrix& B);

      //Takes a ConformationType and puts coordinates in a 3 by n matrix.
      void vector_to_matrix(ConformationType& Positions,Matrix& P);

      //Takes a 3 by n matrix and puts coordinates in a ConformationType.
      void matrix_to_vector(Matrix& P,ConformationType& Positions);
      //! @}
  
    };//end class T_Arap_transformation


    
    template <class ConformationType, class CovalentStructure, class Weights>
    void
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    operator()(const CovalentStructure& S,const ConformationType& Initial_conformation,ConformationType& Target_conformation,const std::vector<Particle_rep>& Constrained_vertices,const unsigned& num_iter,Weights W)
    {
        Matrix Initial_Positions=this->Vector_to_matrix(Initial_conformation);
        Matrix Updated_Positions=this->Vector_to_matrix(Target_conformation);
        Cells Cells_initial(Initial_conformation.size()/3);
        Cells Cells_mod(Initial_conformation.size()/3);
        std::vector<Matrix> Rotations;
        for(unsigned i=0; i<Initial_conformation.size()/3;i++)
        {
            Cells_initial.push_back(this->compute_cell(S,Initial_Positions,i));
        }
        Laplacian L(Cells_initial.size(), Cells_initial.size());
        this->fill_laplacian_matrix(L,W);
        Matrix B(3, Cells_initial.size());
        for(unsigned k=0;k<num_iter;k++)
        {
            for(Particle_iterator Centre=S.particles_begin();Centre!=S.particles_end();Centre++)
            {
                this->compute_cell(S,Updated_Positions,Centre,Cells_mod[Centre]);
                Rotations.push_back(this->compute_rotation(Cells_initial[Centre],Cells_mod[Centre]));
            }
            this->update_positions(Rotations,Updated_Positions,Initial_Positions,Constrained_vertices,L,B);
        }
        Target_conformation=this->Matrix_to_vector(Updated_Positions);
    }
    template <class ConformationType, class CovalentStructure, class Weights>
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    Cell
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    compute_cell(const CovalentStructure& S, const Positions& Initial_conformation,Particle_rep& Centre)
    {
        Cell Celli;
        unsigned i=0;
        for(Incident_bonds_iterator it = S.incident_bonds_begin(Centre); it != S.incident_bonds_end(Centre); it++)
        {
          Particle_rep& q = S.get_particle_rep(*it, 1);
          Atom_coordinates Position(0,3);
          Celli[i]->first=q;
          Position(0,1)=Initial_conformation(q,0);
          Position(0,2)=Initial_conformation(q,1);
          Position(0,3)=Initial_conformation(q,2);
          Celli[i]->second=Position;
        }
        return Celli;
    }

    template <class ConformationType, class CovalentStructure, class Weights>
    void
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    compute_cell(const CovalentStructure& S, const Positions& Updated_conformation,Particle_rep& Centre,Cell& Celli)
    {
        Matrix Position(3,1);
        unsigned i=0;
        for(Incident_bonds_iterator it = S.incident_bonds_begin(Centre); it != S.incident_bonds_end(Centre); it++)
        {
          //Celli[i]->first=S.get_particle_rep(*it, 1);
          Celli[i]->second(0,1)=Updated_conformation(q,0);
          Celli[i]->second(0,2)=Updated_conformation(q,1);
          Celli[i]->second(0,3)=Updated_conformation(q,2);
          i++;
        }
    }

    template <class ConformationType, class CovalentStructure, class Weights>
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    Matrix
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    compute_rotation(Cell& Initial_cell, Cell& Updated_cell)
    {
        // The rotation minimizing local ARAP Cell deformation enrgy is determined using svd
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
    compute_rotation(Cell& Initial_cell, Cell& Updated_cell,Matrix& R)
    {
        // The rotation minimizing local ARAP Cell deformation enrgy is determined using svd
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

        R = W * E * V.transpose();
    }
    template <class ConformationType, class CovalentStructure, class Weights>
    void
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    fill_laplacian_matrix(Laplacian& L,Weights& W)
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
    update_positions(std::vector<Matrix>& Rotations,Matrix& Updated_Positions,Matrix& Initial_positions,std::vector<Particle_rep>& Constrained_vertices,Laplacian& L, Matrix& B)
    {
        //L is the discrete Laplace Beltrami operator that follows : L*Updated_Positions=B This equation is used to determine the position vector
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
    vector_to_matrix(ConformationType& Positions,Matrix& P)
    {
        for(unsigned i=0;i<Positions.size();i++)
        {
            P(i/3,i%3)=Positions[i];
        }
    }
    template <class ConformationType, class CovalentStructure, class Weights>
    void
    T_Arap_transformation<ConformationType, CovalentStructure, Weights>::
    matrix_to_vector(Matrix& P,ConformationType& Positions)
    {
        for(unsigned i=0;i<Positions.size();i++)
        {
            Positions[i]=P(i/3,i%3);
        }
    }
  }//end namespace CSB

}//end namespace SBL

#endif
