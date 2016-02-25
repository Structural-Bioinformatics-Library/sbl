#ifndef _LRMSD_H_
#define _LRMSD_H_

#define EIGEN_NO_DEBUG

//for eigen3 include
#define EIGEN2_SUPPORT

/*
==
transpose, covariance_matrix, product, determinant, svd_solve

Eigen tutorial:
http://eigen.tuxfamily.org/dox/TutorialCore.html#TutorialCoreSimpleExampleFixedSize
 */

#include <CGAL/Cartesian.h>
#include <CGAL/eigen.h>
#include <CGAL/Cartesian_converter.h>
#include <CGAL/centroid.h>

#include <Eigen/Core>
#include <Eigen/LU>  // for determinant
#include <Eigen/SVD> // SVD for least squares problem


//using namespace CGAL;
/** Computes the least-Root Mean Squared Distance between
    two conformations. We use the Kabsch algorithm for finding the optimal rotation matrix that minimizes the $RMSD$*.
    Models for templates:Data_kernel: a linear kernel from CGAL defining points used for
  $l-RMSD$; Point_container: a stl container of points from
  Data_kernel (e.g a list); Local_kernel: a kernel from CGAL for the
  output $l-RMSD$*/

template <class DataKernel, class PointContainer, class LocalKernel = CGAL::Cartesian<double> >  
struct T_lRMSD {

 public: 
  // types used to run internal computations
  typedef DataKernel            Data_kernel;
  typedef LocalKernel           Local_kernel;
  
  typedef typename Local_kernel::FT       FT;
  typedef typename Local_kernel::Point_3  Point_3;
  typedef typename Local_kernel::Vector_3  Vector_3;
  
  typedef CGAL::NT_converter<typename Local_kernel::FT, typename  Data_kernel::FT> D2L_NTconverter;
  //CGAL::Cartesian_converter<Data_kernel, Local_kernel> D2L_converter; 

  double operator()(PointContainer& structure_a, PointContainer& structure_b)const{
    ;
    unsigned na = structure_a.size(), nb  = structure_b.size();
    assert(na == nb); //same # of pts is mandatory
    
    Eigen::MatrixXd Ma(3, na), Mb(3, nb);//the two structures
    
    // 1a. compute the centroids, and use them to fill the matrices
    // 1b. fill the two 3xn matrices, and translate wrt to respective centroids    
    Point_3 sa_centroid = CGAL::centroid(structure_a.begin(), structure_a.end());
    typename PointContainer::iterator sa_b = structure_a.begin(), sa_e = structure_a.end();
    for(unsigned col_count=0; sa_b != sa_e; sa_b++, col_count++){
      Ma(0, col_count) = D2L_NTconverter()(sa_b->x()) - sa_centroid.x();
      Ma(1, col_count) = D2L_NTconverter()(sa_b->y()) - sa_centroid.y();
      Ma(2, col_count) = D2L_NTconverter()(sa_b->z()) - sa_centroid.z();
    }
    
    // 1b. second structure
    Point_3 sb_centroid = CGAL::centroid(structure_b.begin(), structure_b.end());
    typename PointContainer::iterator sb_b = structure_b.begin(), sb_e = structure_b.end();
    for(unsigned col_count=0; sb_b != sb_e; sb_b++, col_count++){
      Mb(0, col_count) = D2L_NTconverter()(sb_b->x()) - sb_centroid.x();
      Mb(1, col_count) = D2L_NTconverter()(sb_b->y()) - sb_centroid.y();
      Mb(2, col_count) = D2L_NTconverter()(sb_b->z()) - sb_centroid.z();
    }
    
    // 2. opt translation
    // 2a. Covariance matrix C = Ma * Mb^t; then, decompose C as C = V S W^t
    Eigen::MatrixXd C  = Ma * Mb.transpose();

    // Computes / recomputes the SVD decomposition C = V S W^*
    Eigen::SVD<Eigen::MatrixXd> svd(C);
    Eigen::MatrixXd V = svd.matrixU();
    Eigen::MatrixXd W = svd.matrixV();
    
    //test
    //test
    //std::cout << "centroid a " << sa_centroid << "\n";
    //std::cout << "centroid b " << sb_centroid << "\n";
    //std::cout << "sa->\n" << Ma << "\n";
    //std::cout << "sb->\n" << Mb << "\n";
    //std::cout << "covariance matrix\n" << C << "\n";
    //std::cout << "V is\n" << V << "\n";
    //std::cout << "Wt is\n" << W.transpose() << "\n";
    
    // 2b. make sure we have a proper rotation: determinant positive:  T = V * W^t
    Eigen::MatrixXd T = V * W.transpose();
    double d = T.determinant();

    Eigen::MatrixXd pos_neg(3,3);
    pos_neg[0,0] = 1; pos_neg[0,1] = 0; pos_neg[0,2] = 0;
    pos_neg[1,0] = 0; pos_neg[1,1] = 1; pos_neg[1,2] = 0;
    pos_neg[2,0] = 0; pos_neg[2,1] = 0; pos_neg[2,2] = d;
    
    // Finally, the optimation rigid motion
    Eigen::MatrixXd T_pos_neg = W * pos_neg * V.transpose();
    
    //3. the l-rmsd
     Eigen::MatrixXd T_Mb = T*Mb; // 2nd struct transformed 
    double lrmsd = 0.;
    for(unsigned i=0; i<nb; i++){
      double px = pow(Ma(0,i)-T_Mb(0,i), 2);
      double py = pow(Ma(1,i)-T_Mb(1,i), 2);
      double pz = pow(Ma(2,i)-T_Mb(2,i), 2);
      lrmsd += px+py+pz;
    }
    lrmsd /= na;
    lrmsd = sqrt(lrmsd);
   
    return lrmsd;
  }
};



#endif
