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
#ifndef _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_
#define _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_

/** \file Point_cloud_rigid_registration_3.hpp
   \brief Model of Distances for defining a distance between conformations.
   \author F. Cazals
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None

*/

#ifndef EIGEN_NO_DEBUG
#define EIGEN_NO_DEBUG
#endif


/*
==
transpose, covariance_matrix, product, determinant, svd_solve

Eigen tutorial:
http://eigen.tuxfamily.org/dox/TutorialCore.html#TutorialCoreSimpleExampleFixedSize
 */

#ifndef _CGAL_CENTROID_H_
#define _CGAL_CENTROID_H_
#include <CGAL/centroid.h>
#endif

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _CGAL_NT_CONVERTER_H_
#define _CGAL_NT_CONVERTER_H_
#include <CGAL/NT_converter.h>
#endif

#ifndef _EIGEN3_EIGEN_CORE_H_
#define _EIGEN3_EIGEN_CORE_H_
#include <eigen3/Eigen/Core>
#endif

#ifndef _EIGEN3_EIGEN_LU_H_
#define _EIGEN3_EIGEN_LU_H_
#include <eigen3/Eigen/LU>  // for determinant
#endif

#ifndef _EIGEN3_EIGEN_SVD_H_
#define _EIGEN3_EIGEN_SVD_H_
#include <eigen3/Eigen/SVD> // SVD for least squares problem
#endif


namespace SBL
{

  namespace GT
  {

    //List of classes 
    template <class FT>
    class T_Point_cloud_rigid_registration_3;

    /**
       \sbl_add_package_main_class{Point_cloud_rigid_registration_3, T_Point_cloud_rigid_registration_3,
       Model of Distances for defining distance between two point clouds,

       \details Computes the least-Root Mean Squared Distance between two
       conformations. We use the Kabsch algorithm for finding the optimal
       rotation matrix that minimizes the $RMSD$*.  Models for
       templates:Data_kernel: a linear kernel from CGAL defining points
       used for $l-RMSD$; Point_container: a stl container of points from
       Data_kernel (e.g a list); Local_kernel: a kernel from CGAL for the
       output $l-RMSD$

       FT: Works with primitive types only

       }
    */

    template <class FT = double>
    class T_Point_cloud_rigid_registration_3
    {

    private:

      typedef Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>         Matrix;

    public: 
  
  
      //! Make the rigid registration of the second container wrt the first container, and return it in the output iterator.
      template <class PointContainer1, class PointContainer2, class OutputIterator>
      inline OutputIterator operator()(const PointContainer1& points_1, const PointContainer2& points_2, OutputIterator out)const; 
  
      //! Same as before, but points are represented by input iterators.
      template <class InputIterator1, class InputIterator2, class OutputIterator>
      inline OutputIterator operator()(unsigned size_1, InputIterator1 begin_1, InputIterator1 end_1,
				       unsigned size_2, InputIterator2 begin_2, InputIterator2 end_2, OutputIterator out)const;
  
      //! Same as before, but points are represented by input iterators.
      template <class InputIterator1, class InputIterator2, class OutputIterator>
      inline OutputIterator operator()(InputIterator1 begin_1, InputIterator1 end_1,
				       InputIterator2 begin_2, InputIterator2 end_2, OutputIterator out)const;
  
    };//end class T_Point_cloud_rigid_registration_3

    //Implementation

    template <class FT>
    template <class PointContainer1, class PointContainer2, class OutputIterator>
    OutputIterator 
    T_Point_cloud_rigid_registration_3<FT>::operator()(const PointContainer1& y,const PointContainer2& x, OutputIterator out)const
    {
      CGAL::NT_converter<typename PointContainer1::value_type::R::FT, FT> converter_1;
      CGAL::NT_converter<FT, typename PointContainer1::value_type::R::FT> reverse_converter_1;
      CGAL::NT_converter<typename PointContainer2::value_type::R::FT, FT> converter_2;
      
      assert(!x.empty());
      assert(!y.empty());
      assert(x.front().dimension() == y.front().dimension());
      assert(x.front().dimension() == 3);
      assert(x.size() == y.size());

      unsigned dimension = x.front().dimension();

      Matrix X(dimension, x.size());
      Matrix Y(dimension, y.size());
    
      // 1a. compute the centroids, and use them to fill the matrices
      // 1b. fill the two 3xn matrices, and translate wrt to respective centroids    
      typename PointContainer1::value_type centroid_x = CGAL::centroid(x.begin(), x.end());
      typename PointContainer1::const_iterator it_x = x.begin(); 
      for(unsigned i = 0; it_x != x.end() && i < x.size(); it_x++, i++)
	for(unsigned j = 0; j < dimension; j++)
	  X(j, i) = converter_1((*it_x)[j] - centroid_x[j]); 

      typename PointContainer2::value_type centroid_y = CGAL::centroid(y.begin(), y.end());
      typename PointContainer2::const_iterator it_y = y.begin(); 
      for(unsigned i = 0; it_y != y.end() && i < y.size(); it_y++, i++)
	for(unsigned j = 0; j < dimension; j++)
	  Y(j, i) = converter_2((*it_y)[j] - centroid_y[j]); 
    
      // 2. opt translation
      // 2a. Computes covariance matrix C = X * Y^t; then, decompose C as C = V S W^t
      Matrix C  = X * Y.transpose();

      // 3 Computes SVD decomposition C = V S W^t
      Eigen::JacobiSVD<Matrix> svd(C, Eigen::ComputeFullU | Eigen::ComputeFullV);
      Matrix V = svd.matrixU();
      Matrix W = svd.matrixV();

      //4 Computes sign of determinant of covariance matrix
      //assert failed : not exact calculations...
      // assert(V.determinant() == 1);
      // assert(W.determinant() == 1);
      assert(CGAL::sign(C.determinant()) == CGAL::ZERO || CGAL::sign((W*V.transpose()).determinant()) == CGAL::sign(C.determinant()));


      //5 Computes the optimal rotation as U = W * E * V^t
      Matrix E(dimension,dimension);
      for(unsigned i = 0; i < dimension; i++)
	for(unsigned j = 0; j < dimension; j++)
	  if(i == j && i + 1 < dimension)
	    E(i, j) = 1;
	  else if(i == j && i + 1 == dimension)
	    E(i, j) = CGAL::sign(C.determinant());
	  else
	    E(i, j) = 0;
      Matrix U = W * E * V.transpose();

      //6. rotates X to Y, and translates it back from the centroid of Y
      Matrix U_X = U*X; // 2nd struct transformed 
      for(unsigned i = 0; i < x.size(); i++)
	for(unsigned j = 0; j < dimension; j++)
	  *out = reverse_converter_1(U_X(j, i)) + centroid_y[j];

      return out;
    }
  
    template <class FT>
    template <class InputIterator1, class InputIterator2, class OutputIterator>
    OutputIterator
    T_Point_cloud_rigid_registration_3<FT>::operator()(unsigned size_1, InputIterator1 begin_1, InputIterator1 end_1,
						       unsigned size_2, InputIterator2 begin_2, InputIterator2 end_2,
						       OutputIterator out)const
    {
      CGAL::NT_converter<FT, FT> converter_1;
      CGAL::NT_converter<FT, FT> reverse_converter_1;
      CGAL::NT_converter<FT, FT> converter_2;
      
      unsigned dimension = 3;
      unsigned nb_points_1 = size_1 / dimension;
      unsigned nb_points_2 = size_2 / dimension;
      Matrix X(dimension, nb_points_1);
      Matrix Y(dimension, nb_points_2);
    
      // 1a. compute the centroids, and use them to fill the matrices
      // 1b. fill the two 3xn matrices, and translate wrt to respective centroids
      unsigned i = 0;
      unsigned j = 0;
      FT x = 0; FT y = 0; FT z = 0;
      for(InputIterator1 it_1 = begin_1; it_1 != end_1; it_1++, i++)
	{
	  X(i, j) = converter_1(*it_1);
	  switch(i % 3)
	    {
	    case 0 : x += X(i, j); break;
	    case 1 : y += X(i, j); break;
	    case 2 : z += X(i, j); j++; break;
	    }
	}
      x /= nb_points_1; y /= nb_points_1; z /= nb_points_1;
      for(unsigned j = 0; j < nb_points_1; j++)
	{
	  X(0, j) -= x;
	  X(1, j) -= y;
	  X(2, j) -= z;
	}
      
      i = 0;
      j = 0;
      x = 0; y = 0; z = 0;
      for(InputIterator2 it_2 = begin_2; it_2 != end_2; it_2++, i++)
	{
	  Y(i, j) = converter_2(*it_2);
	  switch(i % 3)
	    {
	    case 0 : x += Y(i, j); break;
	    case 1 : y += Y(i, j); break;
	    case 2 : z += Y(i, j); j++; break;
	    }
	}
      x /= nb_points_2; y /= nb_points_2; z /= nb_points_2;
      for(unsigned j = 0; j < nb_points_2; j++)
	{
	  Y(0, j) -= x;
	  Y(1, j) -= y;
	  Y(2, j) -= z;
	}
	 
    
      // 2. opt translation
      // 2a. Computes covariance matrix C = X * Y^t; then, decompose C as C = V S W^t
      Matrix C  = X * Y.transpose();

      // 3 Computes SVD decomposition C = V S W^t
      Eigen::JacobiSVD<Matrix> svd(C, Eigen::ComputeFullU | Eigen::ComputeFullV);
      Matrix V = svd.matrixU();
      Matrix W = svd.matrixV();

      //4 Computes sign of determinant of covariance matrix
      //assert failed : not exact calculations...
      // assert(V.determinant() == 1);
      // assert(W.determinant() == 1);
      assert(CGAL::sign(C.determinant()) == CGAL::ZERO || CGAL::sign((W*V.transpose()).determinant()) == CGAL::sign(C.determinant()));


      //5 Computes the optimal rotation as U = W * E * V^t
      Matrix E(dimension,dimension);
      for(unsigned i = 0; i < dimension; i++)
	for(unsigned j = 0; j < dimension; j++)
	  if(i == j && i + 1 < dimension)
	    E(i, j) = 1;
	  else if(i == j && i + 1 == dimension)
	    E(i, j) = CGAL::sign(C.determinant());
	  else
	    E(i, j) = 0;
      Matrix U = W * E * V.transpose();

      //6. rotates X to Y, and translates it back from the centroid of Y
      Matrix U_X = U*X; // 2nd struct transformed 
      for(unsigned i = 0; i < nb_points_1; i++)
	{
	  *out = reverse_converter_1(U_X(0, i)) + x;
	  *out = reverse_converter_1(U_X(1, i)) + y;
	  *out = reverse_converter_1(U_X(2, i)) + z;
	}

      return out;
    }
  
    template <class FT>
    template <class InputIterator1, class InputIterator2, class OutputIterator>
    OutputIterator
    T_Point_cloud_rigid_registration_3<FT>::operator()(InputIterator1 begin_1, InputIterator1 end_1,
						       InputIterator2 begin_2, InputIterator2 end_2, OutputIterator out)const
    {
      typedef typename CGAL::Cartesian<FT>::Point_3 Point_3;

      assert(begin_1 != end_1);
      assert(begin_2 != end_2);
      assert(std::distance(begin_1, end_1) == std::distance(begin_2, end_2));
      assert(std::distance(begin_1, end_1) % 3 == 0);
    
      int n = std::distance(begin_1, end_1) / 3;

      std::vector<Point_3> points_1;
      InputIterator1 it_1 = begin_1; 
      for(unsigned i = 0; i < n; i++)
	{
	  FT x = *it_1;
	  it_1++;
	  FT y = *it_1;
	  it_1++;
	  FT z = *it_1;
	  it_1++;
	  points_1.push_back(Point_3(x, y, z));
	}
    
      std::vector<Point_3> points_2;
      InputIterator2 it_2 = begin_2; 
      for(unsigned i = 0; i < n; i++)
	{
	  FT x = *it_2;
	  it_2++;
	  FT y = *it_2;
	  it_2++;
	  FT z = *it_2;
	  it_2++;
	  points_2.push_back(Point_3(x, y, z));
	}

      return (*this)(points_1, points_2, out);
    }
  
  }//end namespace GT

}//end namespace SBL



#endif
