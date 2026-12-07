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
#include <Eigen/Core>
#endif

#ifndef _EIGEN3_EIGEN_LU_H_
#define _EIGEN3_EIGEN_LU_H_
#include <Eigen/LU>  // for determinant
#endif

#ifndef _EIGEN3_EIGEN_SVD_H_
#define _EIGEN3_EIGEN_SVD_H_
#include <Eigen/SVD> // SVD for least squares problem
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
    public:

      typedef Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>     Matrix;
      typedef Eigen::Matrix<FT, Eigen::Dynamic, 1>                  Vector; // used for the SVD

      typedef CGAL::Cartesian<FT>                                   K;
      typedef typename K::Point_3                                   Point_3;
      typedef typename K::Vector_3                                  Vector_3;

    private:

      bool    m_has_transformation;
      Matrix  m_U;
      Vector_3 m_translation;            // t such that the rigid motion is p -> R p + t
      Vector_3 m_centroid_displacement;  // centroid of x minus centroid of y
      Point_3 m_centroid;
      std::vector<FT> m_weights;
      bool m_use_weights;

    public:

      //! Initialize with no transformation;
      inline T_Point_cloud_rigid_registration_3(void);

      //! Initialize the transformation with from y to x (x is the reference)
      template <class PointContainer>
      inline T_Point_cloud_rigid_registration_3(const PointContainer& x, const PointContainer& y);

      //! Initialize the weighted transformation from y to x (x is the reference);
      template <class PointContainer>
      inline T_Point_cloud_rigid_registration_3(const PointContainer& x, const PointContainer& y,
                                                std::vector<double> weights);

      //! Initialize the transformation from the second set of points to the first set of points (the first set of points is the reference)
      template <class InputIterator1, class InputIterator2>
      inline T_Point_cloud_rigid_registration_3(InputIterator1 begin_1, InputIterator1 end_1,
                                                InputIterator2 begin_2, InputIterator2 end_2);

      //! Initialize the weighted transformation from the second set of points to the first set of points (the first set of points is the reference)
      template <class InputIterator1, class InputIterator2>
      inline T_Point_cloud_rigid_registration_3(InputIterator1 begin_1, InputIterator1 end_1,
                                                InputIterator2 begin_2, InputIterator2 end_2,
                                                std::vector<double> weights);


    private:

      //! Make the rigid registration from y to x
      template <class PointContainer1, class PointContainer2>
      inline void compute_transformation(const PointContainer1& x, const PointContainer2& y); 
      
      //! Set the translation of the rigid motion, and the displacement of the centroids,
      //! once the rotation and the reference centroid are known.
      inline void compute_translation(const Point_3& centroid_y);

      //! Make the rigid registration from the two centered matrices Y_cent to X_cent
      inline void _compute_transformation(const Matrix& X_cent, const Matrix& Y_cent, unsigned dimension); 

      //! Make the rigid registration of X w.r.t the stored transformation and the given centroid.
      template <class OutputIterator>
      inline OutputIterator _apply_transformation(const Matrix& X_cent, unsigned size, unsigned dimension, const Point_3& ref_centroid, OutputIterator out)const; 
            
      //! Make the rigid registration of X w.r.t the stored transformation.
      template <class OutputIterator>
      inline OutputIterator apply_transformation(const Matrix& X_cent, unsigned size, unsigned dimension, OutputIterator out)const; 

      //! Compute the center of mass of x
      template <class PointContainer>
      inline Point_3 compute_centroid(const PointContainer& x)const; 

      //! Compute the center of mass of x, possibly weighted by stored weights
      template <class PointContainer>
      inline Point_3 compute_centroid(const PointContainer& x, bool use_weights)const;

      //! Compute the weighted center of mass of x with stored weights
      template <class PointContainer>
      inline Point_3 compute_weighted_centroid(const PointContainer& x)const;

      //! Compute a centered matrix 3xN from the set of N 3D points x
      template <class PointContainer>
      inline Matrix compute_data_centered_matrix(const PointContainer& x, const Point_3& centroid)const; 

      //! Transform a set of 3D points into a container of concatenated coordinates
      template <class PointContainer, class OutputIterator>
      inline OutputIterator points_to_coordinates(const PointContainer& x, OutputIterator out)const;
      
      //! Hard copy a set of 3D points
      template <class PointContainer, class OutputIterator>
      inline OutputIterator points_to_points(const PointContainer& x, OutputIterator out)const; 

    public: 
    
      //! Return the reference centroid if any
      inline const Point_3& get_reference_centroid(void)const; 
    
      //! Make the rigid registration of the input points w.r.t the internal transformation, and output the transformed points.
      template <class PointContainer, class OutputIterator>
      inline OutputIterator transform(const PointContainer& points, OutputIterator out)const; 

      //! Make the rigid registration of the input points w.r.t the internal transformation and the given centroid, and output the transformed points.
      template <class PointContainer, class OutputIterator>
      inline OutputIterator transform(const PointContainer& points, const Point_3& ref_centroid, OutputIterator out)const; 
    
      //! Same as before, but input and output are coordinates
      template <class InputIterator, class OutputIterator>
      inline OutputIterator transform(unsigned size, InputIterator begin, InputIterator end, OutputIterator out)const;
  
      //! Same as before, but points are represented by input iterators.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator transform(InputIterator begin, InputIterator end, OutputIterator out)const;  

      //! Initialize the weights (for weighted version)
      inline void set_weights(std::vector<double> weights) {this->m_weights = weights; this->m_use_weights = true; };

      //! Print the matrix.
      inline void print_transform_matrix() const;
      
      //! Access to the rotation matrix.
      inline const Matrix& get_rotation() const;

      //! Access to the translation t of the rigid motion p -> R p + t mapping the second set onto the first one.
      inline const Vector_3& get_translation() const;

      //! Access to the displacement of the centroids (centroid of the first set minus centroid of the second set).
      //! NB: this is what get_translation() returned before the translation was fixed (2025-01).
      inline const Vector_3& get_centroid_displacement() const;
      
    public:
    
      //! Make the rigid registration from y to x, and return it in the output iterator.
      template <class PointContainer1, class PointContainer2, class OutputIterator>
      inline OutputIterator operator()(const PointContainer1& x, const PointContainer2& y, OutputIterator out); 
  
      //! Same as before, but input is coordinates
      template <class InputIterator1, class InputIterator2, class OutputIterator>
      inline OutputIterator operator()(unsigned size_1, InputIterator1 begin_1, InputIterator1 end_1,
				       unsigned size_2, InputIterator2 begin_2, InputIterator2 end_2, OutputIterator out);
  
      //! Same as before, but points are represented by input iterators.
      template <class InputIterator1, class InputIterator2, class OutputIterator>
      inline OutputIterator operator()(InputIterator1 begin_1, InputIterator1 end_1,
				       InputIterator2 begin_2, InputIterator2 end_2, OutputIterator out);
  
    };//end class T_Point_cloud_rigid_registration_3

    //Implementation
  
    template <class FT>
    T_Point_cloud_rigid_registration_3<FT>::
    T_Point_cloud_rigid_registration_3(void)
    {
      this->m_use_weights = false;
      this->m_has_transformation = false;
    }
  
    template <class FT>
    template <class PointContainer>
    T_Point_cloud_rigid_registration_3<FT>::
    T_Point_cloud_rigid_registration_3(const PointContainer& x, const PointContainer& y)
    {
      this->m_use_weights = false;
      this->m_has_transformation = true;

      this->compute_transformation(x, y);
    }
    
    template <class FT>
    template <class PointContainer>
    T_Point_cloud_rigid_registration_3<FT>::
    T_Point_cloud_rigid_registration_3(const PointContainer& x, const PointContainer& y,
                                       std::vector<double> weights)
    {
      this->m_use_weights = true;
      this->m_has_transformation = true;
      this->m_weights = weights;

      this->compute_transformation(x, y);
    }
  
    template <class FT>
    template <class InputIterator1, class InputIterator2>
    T_Point_cloud_rigid_registration_3<FT>::
    T_Point_cloud_rigid_registration_3(InputIterator1 begin_1, InputIterator1 end_1,
                                       InputIterator2 begin_2, InputIterator2 end_2)
    {
      this->m_use_weights = false;
      this->m_has_transformation = true;

      assert(begin_1 != end_1);
      assert(begin_2 != end_2);
      assert(std::distance(begin_1, end_1) == std::distance(begin_2, end_2));
      assert(std::distance(begin_1, end_1) % 3 == 0);
    
      int n = std::distance(begin_1, end_1) / 3;

      std::vector<Point_3> x;
      InputIterator1 it_1 = begin_1; 
      for(unsigned i = 0; i < n; i++)
	{
	  FT xx = *it_1;	  it_1++;
	  FT yy = *it_1;	  it_1++;
	  FT zz = *it_1;	  it_1++;
	  x.push_back(Point_3(xx, yy, zz));
	}
    
      std::vector<Point_3> y;
      InputIterator2 it_2 = begin_2; 
      for(unsigned i = 0; i < n; i++)
	{
	  FT xx = *it_2;	  it_2++;
	  FT yy = *it_2;	  it_2++;
	  FT zz = *it_2;	  it_2++;
	  y.push_back(Point_3(xx, yy, zz));
	}

      this->compute_transformation(x,y);
    }
    
    template <class FT>
    template <class InputIterator1, class InputIterator2>
    T_Point_cloud_rigid_registration_3<FT>::
    T_Point_cloud_rigid_registration_3(InputIterator1 begin_1, InputIterator1 end_1,
                                       InputIterator2 begin_2, InputIterator2 end_2,
                                       std::vector<double> weights)
    {
      this->m_use_weights = true;
      this->m_has_transformation = true;
      this->m_weights = weights;

      assert(begin_1 != end_1);
      assert(begin_2 != end_2);
      assert(std::distance(begin_1, end_1) == std::distance(begin_2, end_2));
      assert(std::distance(begin_1, end_1) % 3 == 0);

      int n = std::distance(begin_1, end_1) / 3;

      assert(n == weights.size());

      std::vector<Point_3> x;
      InputIterator1 it_1 = begin_1; 
      for(unsigned i = 0; i < n; i++)
	{
	  FT xx = *it_1;	  it_1++;
	  FT yy = *it_1;	  it_1++;
	  FT zz = *it_1;	  it_1++;
	  x.push_back(Point_3(xx, yy, zz));
	}
    
      std::vector<Point_3> y;
      InputIterator2 it_2 = begin_2; 
      for(unsigned i = 0; i < n; i++)
	{
	  FT xx = *it_2;	  it_2++;
	  FT yy = *it_2;	  it_2++;
	  FT zz = *it_2;	  it_2++;
	  y.push_back(Point_3(xx, yy, zz));
	}

      this->compute_transformation(x,y);
    }

    
    template <class FT>
    template <class PointContainer1, class PointContainer2>
    void
    T_Point_cloud_rigid_registration_3<FT>::compute_transformation(const PointContainer1& x, const PointContainer2& y)
    {
      
      assert(!x.empty());
      assert(!y.empty());
      assert(x.front().dimension() == y.front().dimension());
      assert(x.front().dimension() == 3);
      assert(x.size() == y.size());

      unsigned dimension = x.front().dimension();

      // 1a. compute the centroids, and use them to fill the matrices
      // 1b. fill the two 3xn matrices, and translate wrt to respective centroids  
      this->m_centroid = this->compute_centroid(x);
      Matrix X_cent = this->compute_data_centered_matrix(x, this->m_centroid);
      
      Point_3 centroid_y = this->compute_centroid(y);
      Matrix Y_cent = this->compute_data_centered_matrix(y, centroid_y);
 
      this->_compute_transformation(X_cent, Y_cent, dimension);
      this->compute_translation(centroid_y);

    }
    
    template <class FT>
    void    T_Point_cloud_rigid_registration_3<FT>::_compute_transformation(const Matrix& X_cent, const Matrix& Y_cent, unsigned dimension)
    {
      // 2. opt translation
      // 2a. Computes covariance matrix C = X_cent * Y_cent^t; then, decompose C as C = V S W^t
      // Or in case of weighted compute the weighted covariance matrix
      Matrix C(dimension, dimension);
      if(!this->m_use_weights)
        C = Y_cent * X_cent.transpose();
      else
        {
          C = Matrix::Zero(dimension, dimension);
	  std::size_t cols = Y_cent.cols();
          for (std::size_t i = 0; i < cols; i++)
            C += this->m_weights[i] * Y_cent.col(i) * (X_cent.col(i)).transpose();
        }

      // 3 Computes SVD decomposition C = V S W^t
      Eigen::JacobiSVD<Matrix> svd(C, Eigen::ComputeFullU | Eigen::ComputeFullV);
      Matrix V = svd.matrixU();
      Matrix W = svd.matrixV();
      Vector s = svd.singularValues();//xfc
      
      //4 Computes sign of determinant of covariance matrix
      //assert failed : not exact calculations...
      // xfc: removed so as to refine test and make err msg more explicit
      // assert(CGAL::sign(C.determinant()) == CGAL::ZERO || CGAL::sign((W*V.transpose()).determinant()) == CGAL::sign(C.determinant()));
      
      // check that we are in the coplanar - non colinear case. See paper "Least-squares fitting of two 3-D point sets", by Arun Huang and Blostein
      if ( CGAL::sign((W*V.transpose()).determinant()) != CGAL::sign(C.determinant())){
	if ( ! ( s[0]>0  && s[1] > 0 && s[2] == 0. )){
	  std::cout << "Point_cloud_rigid_registration: facing a degeneracy, exiting:\n";
	  std::cout << "Sign for determinant of C:" << CGAL::sign(C.determinant()) << "\n";
	  std::cout << "Sign for determinant of W*V^t:" << CGAL::sign((W*V.transpose()).determinant()) << "\n";
	  std::cout << "Singular values:" <<  s << "\n" << std::flush;
	  
	  std::cout << "Centered 3xN matrix X_cent:\n" << X_cent << std::flush;
	  std::cout << "\nCentered3xN  matrix Y_cent:\n" << Y_cent << std::flush;

	  assert(0);//debug
	}
      }
      assert(CGAL::sign(C.determinant()) != CGAL::ZERO);
      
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

      this->m_U = W * E * V.transpose();
    }
    
    template <class FT>
    template <class OutputIterator>
    OutputIterator
    T_Point_cloud_rigid_registration_3<FT>::apply_transformation(const Matrix& X_cent, unsigned size, unsigned dimension, OutputIterator out)const
    {      
      return this->_apply_transformation(X_cent, size, dimension, this->m_centroid, out);
    }

    template <class FT>
    template <class OutputIterator>
    OutputIterator
    T_Point_cloud_rigid_registration_3<FT>::_apply_transformation(const Matrix& X_cent, unsigned size, unsigned dimension,const Point_3& ref_centroid, OutputIterator out)const
    {      
      Matrix U_X = this->m_U*X_cent; // 2nd struct transformed 
      for(unsigned i = 0; i < size; i++)
        for(unsigned j = 0; j < dimension; j++)
          *out = U_X(j, i) + ref_centroid[j];
      return out;
    }

    template <class FT>
    const typename T_Point_cloud_rigid_registration_3<FT>::Matrix&
    T_Point_cloud_rigid_registration_3<FT>::get_rotation()const
    {
      return this->m_U;
    }

    template <class FT>
    const typename T_Point_cloud_rigid_registration_3<FT>::Vector_3&
    T_Point_cloud_rigid_registration_3<FT>::get_translation()const
    {
      return this->m_translation;
    }

    template <class FT>
    const typename T_Point_cloud_rigid_registration_3<FT>::Vector_3&
    T_Point_cloud_rigid_registration_3<FT>::get_centroid_displacement()const
    {
      return this->m_centroid_displacement;
    }

    template <class FT>
    void
    T_Point_cloud_rigid_registration_3<FT>::compute_translation(const Point_3& centroid_y)
    {
      // The registration maps p to R (p - c_y) + c_x = R p + (c_x - R c_y)
      Vector c_x(3), c_y(3);
      for(int i = 0; i < 3; i++){
        c_x(i) = this->m_centroid[i];
        c_y(i) = centroid_y[i];
      }
      Vector t = c_x - this->m_U * c_y;
      this->m_translation = Vector_3(t(0), t(1), t(2));
      this->m_centroid_displacement = this->m_centroid - centroid_y;
    }

    template <class FT>
    void
    T_Point_cloud_rigid_registration_3<FT>::print_transform_matrix()const
    {
      for(unsigned i = 0; i < 3; i++)
        {
          for(unsigned j = 0; j < 3; j++)
            std::cout << "\t" << this->m_U(i, j);
          std::cout << std::endl;
        }
      std::cout << std::endl << std::endl;
    }

    template <class FT>
    template <class PointContainer>
    typename T_Point_cloud_rigid_registration_3<FT>::Point_3
    T_Point_cloud_rigid_registration_3<FT>::compute_centroid(const PointContainer& x)const
    {
      return this->compute_centroid(x, this->m_use_weights);
    }

    template <class FT>
    template <class PointContainer>
    typename T_Point_cloud_rigid_registration_3<FT>::Point_3
    T_Point_cloud_rigid_registration_3<FT>::compute_weighted_centroid(const PointContainer& x)const
    {
      CGAL::NT_converter<typename PointContainer::value_type::R::FT, FT> converter;
      std::size_t w_index = 0;
      FT total_weight = 0;
      FT c_x = 0;
      FT c_y = 0;
      FT c_z = 0;
      for(typename PointContainer::const_iterator it = x.begin();
          it != x.end();
          it++)
        {
          c_x += (*it)[0] * this->m_weights[w_index];
          c_y += (*it)[1] * this->m_weights[w_index];
          c_z += (*it)[2] * this->m_weights[w_index];
          total_weight+=this->m_weights[w_index++];
        }
      return Point_3(converter(c_x/total_weight),converter(c_y/total_weight),converter(c_z/total_weight));
    }

    template <class FT>
    template <class PointContainer>
    typename T_Point_cloud_rigid_registration_3<FT>::Point_3
    T_Point_cloud_rigid_registration_3<FT>::compute_centroid(const PointContainer& x, bool use_weights)const
    {
      CGAL::NT_converter<typename PointContainer::value_type::R::FT, FT> converter;
      typename PointContainer::value_type c;
      if(use_weights)
        return this->compute_weighted_centroid(x);
        //c = CGAL::weighted_centroid(x.begin(), x.end(), this->m_weights);
      else
        c = CGAL::centroid(x.begin(), x.end());
      return Point_3(converter(c[0]),converter(c[1]),converter(c[2]));
    }

    template <class FT>
    template <class PointContainer>
    typename T_Point_cloud_rigid_registration_3<FT>::Matrix
    T_Point_cloud_rigid_registration_3<FT>::compute_data_centered_matrix(const PointContainer& x, const Point_3& centroid)const
    {
      CGAL::NT_converter<typename PointContainer::value_type::R::FT, FT> converter;
      unsigned dimension = x.front().dimension();
      Matrix X(dimension, x.size());
      typename PointContainer::const_iterator it_x = x.begin(); 
      for(unsigned i = 0; it_x != x.end() && i < x.size(); it_x++, i++)
	for(unsigned j = 0; j < dimension; j++)
	  X(j, i) = converter((*it_x)[j] - centroid[j]);
      
      return X;
    }
      
    template <class FT>
    template <class PointContainer, class OutputIterator>
    OutputIterator
    T_Point_cloud_rigid_registration_3<FT>::points_to_coordinates(const PointContainer& x, OutputIterator out)const
    {
      typename PointContainer::const_iterator it_x = x.begin(); 
      for(unsigned i = 0; it_x != x.end() && i < x.size(); it_x++, i++)
	for(unsigned j = 0; j < it_x->dimension(); j++)
	  *out = (*it_x)[j];
      return out;
    }
      
    template <class FT>
    template <class PointContainer, class OutputIterator>
    OutputIterator
    T_Point_cloud_rigid_registration_3<FT>::points_to_points(const PointContainer& x, OutputIterator out)const
    {
      typename PointContainer::const_iterator it_x = x.begin(); 
      for(; it_x != x.end(); it_x++)
	*out = *it_x;
      return out;
    }
    
    template <class FT>
    const typename T_Point_cloud_rigid_registration_3<FT>::Point_3&
    T_Point_cloud_rigid_registration_3<FT>::get_reference_centroid(void)const
    {
      return this->m_centroid;
    }
    
    template <class FT>
    template <class PointContainer, class OutputIterator>
    OutputIterator 
    T_Point_cloud_rigid_registration_3<FT>::transform(const PointContainer& x, OutputIterator out)const
    {
      if(!this->m_has_transformation)
        return this->points_to_points(x, out);

      Point_3 centroid_x = this->compute_centroid(x, false);
      Matrix X_cent = this->compute_data_centered_matrix(x, centroid_x);

      //6. rotates X_cent to Y, and translates it back from the centroid of Y
      std::vector<FT> T;
      this->apply_transformation(X_cent, x.size(), x.front().dimension(), std::back_inserter(T));
      for(std::size_t i = 0; i < T.size()/3; i++)
	*out = typename PointContainer::value_type(T[3*i], T[3*i+1], T[3*i+2]);
	
      return out;
    }
    
    template <class FT>
    template <class PointContainer, class OutputIterator>
    OutputIterator 
    T_Point_cloud_rigid_registration_3<FT>::transform(const PointContainer& x, const Point_3& ref_centroid, OutputIterator out)const
    {
      if(!this->m_has_transformation)
        return this->points_to_points(x, out);

      assert(!x.empty());
      assert(x.front().dimension() == 3);

      // 1a. compute the centroids, and use them to fill the matrices
      // 1b. fill the two 3xn matrices, and translate wrt to respective centroids
      //Point_3 centroid_x = this->compute_centroid(x, false);
      Matrix X_cent = this->compute_data_centered_matrix(x, ref_centroid);

      //6. rotates X to Y, and translates it back from the centroid of Y
      std::vector<FT> T;
      this->apply_transformation(X_cent, x.size(), x.front().dimension(), std::back_inserter(T));
      for(std::size_t i = 0; i < T.size()/3; i++)
	*out = typename PointContainer::value_type(T[3*i], T[3*i+1], T[3*i+2]);	
      return out;
    }

    template <class FT>
    template <class InputIterator, class OutputIterator>
    OutputIterator 
    T_Point_cloud_rigid_registration_3<FT>::transform(unsigned size, InputIterator begin, InputIterator end, OutputIterator out)const
    {
      if(!this->m_has_transformation)
	return std::copy(begin, end, out);

      std::vector<Point_3> points;
      InputIterator it = begin;
      for(std::size_t i = 0; i < size/3; i++)
	{
	  FT x = *it; 	  it++;
	  FT y = *it;	  it++;
	  FT z = *it;	  it++;
	  points.push_back(Point_3(x, y, z));
	}

      return this->transform(points, out);
    }
    
    template <class FT>
    template <class InputIterator, class OutputIterator>
    OutputIterator 
    T_Point_cloud_rigid_registration_3<FT>::transform(InputIterator begin, InputIterator end, OutputIterator out)const
    {
      std::vector<Point_3> points(begin, end);
      return this->transform(points, out);
    }
    
    template <class FT>
    template <class PointContainer1, class PointContainer2, class OutputIterator>
    OutputIterator 
    T_Point_cloud_rigid_registration_3<FT>::operator()(const PointContainer1& x,const PointContainer2& y, OutputIterator out)
    {
      this->m_has_transformation = true;
      
      assert(!x.empty());
      assert(!y.empty());
      assert(x.front().dimension() == y.front().dimension());
      assert(x.front().dimension() == 3);
      assert(x.size() == y.size());
      
      unsigned dimension = y.front().dimension();
      
      this->m_centroid = this->compute_centroid(x);
      Matrix X_cent = this->compute_data_centered_matrix(x, this->m_centroid);
      
      Point_3 centroid_y = this->compute_centroid(y);
      Matrix Y_cent = this->compute_data_centered_matrix(y, centroid_y);
      
      this->_compute_transformation(X_cent, Y_cent, dimension);
      this->compute_translation(centroid_y);

      std::vector<FT> T;
      this->apply_transformation(Y_cent, y.size(), dimension, std::back_inserter(T));
      for(std::size_t i = 0; i < T.size()/3; i++)
	*out = typename PointContainer1::value_type(T[3*i], T[3*i+1], T[3*i+2]);
      return out;
    }
  
    template <class FT>
    template <class InputIterator1, class InputIterator2, class OutputIterator>
    OutputIterator
    T_Point_cloud_rigid_registration_3<FT>::operator()(unsigned size_1, InputIterator1 begin_1, InputIterator1 end_1,
						       unsigned size_2, InputIterator2 begin_2, InputIterator2 end_2,
						       OutputIterator out)
    {
      std::vector<Point_3> x;
      std::vector<Point_3> y;
      InputIterator1 it_1 = begin_1;
      InputIterator2 it_2 = begin_2;
      for(std::size_t i = 0; i < size_1/3; i++)
	{
	  FT ax = *it_1;
	  it_1++;
	  FT ay = *it_1;
	  it_1++;
	  FT az = *it_1;
	  it_1++;
	  x.push_back(Point_3(ax, ay, az));
	  ax = *it_2;
	  it_2++;
	  ay = *it_2;
	  it_2++;
	  az = *it_2;
	  it_2++;
	  y.push_back(Point_3(ax, ay, az));
	}

      this->m_has_transformation = true;
      
      assert(!x.empty());
      assert(!y.empty());
      assert(x.front().dimension() == y.front().dimension());
      assert(x.front().dimension() == 3);
      assert(x.size() == y.size());
      
      this->m_centroid = this->compute_centroid(x);
      Matrix X_cent = this->compute_data_centered_matrix(x, this->m_centroid);

      unsigned dimension = y.front().dimension();
      Point_3 centroid_y = this->compute_centroid(y);
      Matrix Y_cent = this->compute_data_centered_matrix(y, centroid_y);

      this->_compute_transformation(X_cent, Y_cent, dimension);
      this->compute_translation(centroid_y);

      return this->apply_transformation(Y_cent, y.size(), dimension, out);
    }
  
    template <class FT>
    template <class InputIterator1, class InputIterator2, class OutputIterator>
    OutputIterator
    T_Point_cloud_rigid_registration_3<FT>::operator()(InputIterator1 begin_1, InputIterator1 end_1,
                                                       InputIterator2 begin_2, InputIterator2 end_2, OutputIterator out)
    {
      std::vector<Point_3> x(begin_1, end_1);
      std::vector<Point_3> y(begin_2, end_2);
      return (*this)(x, y, out);
    }
  
  }//end namespace GT
}//end namespace SBL



#endif
