#ifndef _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_
#define _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_

/** \file Point_cloud_rigid_registration_3.hpp
   \brief Model of Distances for defining a distance between conformations.
   \author F. Cazals
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li boost/serialization
*/

#ifndef EIGEN_NO_DEBUG
#define EIGEN_NO_DEBUG
#endif

//for eigen3 include
#ifndef EIGEN3_SUPPORT
#define EIGEN2_SUPPORT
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

#ifndef _EIGEN_CORE_H_
#define _EIGEN_CORE_H_
#include <Eigen/Core>
#endif

#ifndef _EIGEN_LU_H_
#define _EIGEN_LU_H_
#include <Eigen/LU>  // for determinant
#endif

#ifndef _EIGEN_SVD_H_
#define _EIGEN_SVD_H_
#include <Eigen/SVD> // SVD for least squares problem
#endif


namespace SBL
{

  namespace GT
  {

    //List of classes 
    template <class FT>
    struct T_Point_cloud_rigid_registration_3;

    /**
       \addPackageComponent{Point_cloud_rigid_registration_3,

       \struct T_Point_cloud_rigid_registration_3

       \brief  Model of Distances for defining distance between two point clouds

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
    struct T_Point_cloud_rigid_registration_3
    {

    private:

      typedef Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>         Matrix;

    public: 
  
      //Distance between two list of points
      template <class PointContainer1, class PointContainer2>
      inline FT operator()(const PointContainer1& points_1,const PointContainer2& points_2)const;
  
      //Distance betwwen two list of points of the input dimension such
      //that the coordinates are concatenated
      template <class InputIterator1, class InputIterator2>
      inline FT operator()(InputIterator1 begin_1, InputIterator1 end_1,
			   InputIterator2 begin_2, InputIterator2 end_2)const;
  
    };//end struct T_Point_cloud_rigid_registration_3

    //Implementation
  
    template <class FT>
    template <class PointContainer1, class PointContainer2>
    FT
    T_Point_cloud_rigid_registration_3<FT>::operator()(const PointContainer1& points_1,const PointContainer2& points_2)const
    {
      CGAL::NT_converter<typename PointContainer1::value_type::R::FT, FT> converter_1;
      CGAL::NT_converter<typename PointContainer2::value_type::R::FT, FT> converter_2;
      
      assert(!points_1.empty());
      assert(!points_2.empty());
      assert(points_1.size() == points_2.size());
      assert(points_1.front().dimension() == points_2.front().dimension());
      assert(points_1.front().dimension() == 3);

      int n = points_1.size();
      int dimension = points_1.front().dimension();

      Matrix M1(dimension, n);
      Matrix M2(dimension, n);
    
      // 1a. compute the centroids, and use them to fill the matrices
      // 1b. fill the two 3xn matrices, and translate wrt to respective centroids    
      typename PointContainer1::value_type centroid_1 = CGAL::centroid(points_1.begin(), points_1.end());
      typename PointContainer2::value_type centroid_2 = CGAL::centroid(points_2.begin(), points_2.end());
      unsigned i = 0;
      typename PointContainer1::const_iterator it_1 = points_1.begin(); 
      typename PointContainer2::const_iterator it_2 = points_2.begin(); 
      for(; it_1 != points_1.end() && it_2 != points_2.end() && i < n; it_1++, it_2++, i++)
	for(unsigned j = 0; j < dimension; j++)
	  {
	    M1(j, i) = converter_1((*it_1)[j] - centroid_1[j]); 
	    M2(j, i) = converter_2((*it_2)[j] - centroid_2[j]); 
	  }   
    
      // 2. opt translation
      // 2a. Covariance matrix C = M1 * M2^t; then, decompose C as C = V S W^t
      Matrix C  = M1 * M2.transpose();

      // Computes / recomputes the SVD decomposition C = V S W^*
      Eigen::SVD<Matrix> svd(C);
      Matrix V = svd.matrixU();
      Matrix W = svd.matrixV();
    
      // 2b. make sure we have a proper rotation: determinant positive:  T = V * W^t
      Matrix T = V * W.transpose();
      FT d = T.determinant();

      Matrix pos_neg(dimension,dimension);
      for(unsigned i = 0; i < dimension; i++)
	for(unsigned j = 0; j < dimension; j++)
	  if(i == j && i + 1 < dimension)
	    pos_neg[i, j] = 1;
	  else if(i == j && i + 1 == dimension)
	    pos_neg[i, j] = d;
	  else
	    pos_neg[i, j] = 0;
    
      // Finally, the optimation rigid motion
      Matrix T_pos_neg = W * pos_neg * V.transpose();
    
      //3. the l-rmsd
      Matrix T_M2 = T*M2; // 2nd struct transformed 
      FT distance = 0.;
      for(unsigned i = 0; i < n; i++)
	for(unsigned j = 0; j < dimension; j++)
	  {
	    FT xij = M1(j, i) - T_M2(j, i);
	    distance += xij*xij;
	  }

      return CGAL::sqrt(distance / n);
    }
  
    template <class FT>
    template <class InputIterator1, class InputIterator2>
    FT
    T_Point_cloud_rigid_registration_3<FT>::operator()(InputIterator1 begin_1, InputIterator1 end_1,
						       InputIterator2 begin_2, InputIterator2 end_2)const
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

      return (*this)(points_1, points_2);
    }

  }//end namespace GT

}//end namespace SBL



#endif
