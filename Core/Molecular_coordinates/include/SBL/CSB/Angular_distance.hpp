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
// Author(s)     : Timothée O'Donnell and Fréderic Cazals
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _ANGULAR_DISTANCE_H_
#define _ANGULAR_DISTANCE_H_
#ifndef _MATH_H_
#define _MATH_H_
#include <math.h>
#endif
namespace SBL
{

  namespace CSB
  {
template<class Eigen_coordinates_Matrix_type>   class T_angular_to_euclidian_converter;
    /**
     \sbl_add_package_main_class{Molecular_coordinates, T_angular_distance_metric,
     Computes Euclidian cloud point from angular one.,

     \details Euclidian cloud point coordinates from angular one.

     \tparam Eigen matrix type to store coordinates.
     }
    */
  template<class Eigen_coordinates_Matrix_type>
  class T_angular_to_euclidian_converter
  {
  public:
      typedef T_angular_to_euclidian_converter<Eigen_coordinates_Matrix_type> self;
      typedef Eigen_coordinates_Matrix_type Point;
      typedef Eigen_coordinates_Matrix_type Matrix;
      typedef typename Eigen_coordinates_Matrix_type::Scalar FT;
      const Matrix&  operator()(const Eigen_coordinates_Matrix_type& Angular_coordinates)const;
  };
  template<class Eigen_coordinates_Matrix_type>
  const
  typename T_angular_to_euclidian_converter<Eigen_coordinates_Matrix_type>::Matrix&
  T_angular_to_euclidian_converter<Eigen_coordinates_Matrix_type>::operator()(const Eigen_coordinates_Matrix_type& Angular_coordinates)const
  {
    unsigned nrows=Angular_coordinates.rows();
    unsigned ncols=Angular_coordinates.cols();

    Matrix Converted_coordinates(nrows,ncols*2);
    for(unsigned i=0;i<nrows;i++)
    {
        for(unsigned j=0;j<ncols;j++)
        {
            Converted_coordinates(i,j*2)=cos(Angular_coordinates(i,j));
            Converted_coordinates(i,j*2+1)=sin(Angular_coordinates(i,j));
        }
    }
    return Converted_coordinates;
  }
  }
}
#endif
