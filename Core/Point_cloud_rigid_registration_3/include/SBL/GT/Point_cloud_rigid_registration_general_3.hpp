#pragma once


#include <CGAL/optimal_bounding_box.h>
#include <CGAL/Simple_cartesian.h>
#include <Eigen/Core>
#include<CGAL/centroid.h>
#include<CGAL/barycenter.h>

#include <vector>
#include <algorithm>

namespace SBL
{
  namespace GT
  {
/**
\sbl_add_package_main_class{Point_cloud_registration_3,  T_Point_cloud_rigid_registration_with_bbox_3,
Registration of two point clouds using the rigid motion bringing the second orthonormal frame onto the first,
    \details Each orthonormal frame is computed using the optimal bounding box from CGAL. The rigid motion
    is defined from Eigen matrix and vector types.
    
    \tparam FT: Works with primitive types only
}
*/

// InternalNT: number type used for internal calculations
template <class K3Input, class InternalNT>
class T_Point_cloud_rigid_registration_with_bbox_3{
public:
  typedef T_Point_cloud_rigid_registration_with_bbox_3<K3Input,InternalNT> Self;
  
  typedef typename K3Input::FT FT;
  typedef typename K3Input::Point_3                                   Point_3; // CGAL
  typedef typename K3Input::Vector_3                                  Vector_3;// CGAL

  typedef Eigen::Vector<InternalNT, 3>                              Vector; // Eigen  
  typedef Eigen::Matrix<InternalNT, 3, 3>                           Matrix; // Eigen


public:
  template <class PointContainer, class OutputIterator>
  T_Point_cloud_rigid_registration_with_bbox_3(const PointContainer& x, const PointContainer& y, OutputIterator out);

  template <class PointContainer>
  static FT Hausdorff_distance_one_sided(const PointContainer& x, const PointContainer& y);

  template <class PointContainer>
  static FT Hausdorff_distance(const PointContainer& x, const PointContainer& y){
    return std::max(Self::Hausdorff_distance_one_sided(x,y), Hausdorff_distance_one_sided(y,x));}

  // F1, F2:orthonormal frames associated to the 2 bboxes
  template <class PointContainer>
  static void compute_com_and_frames(const PointContainer& x, const PointContainer& y, 
				     Vector& com1, Vector& com2, Matrix& F1, Matrix& F2);
};

template <class K3Input, class InternalNT>
template <class PointContainer>
void T_Point_cloud_rigid_registration_with_bbox_3<K3Input,InternalNT>::
compute_com_and_frames(const PointContainer& x, const PointContainer& y, 
		       Vector& com1, Vector& com2, Matrix& F1, Matrix& F2){
 // https://doc.cgal.org/latest/BGL/group__PkgBGLHelperFct.html#gad9df350e98780f0c213046d8a257358e
  // bbox represented by 8 points for the corners
  // NB: for the indices of the corners, see comment "order in make_hexahedron()"in oriented_bounding_box.h
  // It is corner of index 5 (and not 4) which makes up the 3 vector from which we define the bbox frame
  std::array<Point_3,8> bbox1;
  std::array<Point_3,8> bbox2;
  
  CGAL::oriented_bounding_box(x, bbox1);
  CGAL::oriented_bounding_box(y, bbox2);

  // centroids
  Point_3 com1_cgal = CGAL::centroid(bbox1.begin(), bbox1.end()); // centroid: uniform center of mass
  com1 = Vector(com1_cgal.x(), com1_cgal.y(), com1_cgal.z());
  
  Point_3 com2_cgal = CGAL::centroid(bbox2.begin(),bbox2.end());
  com2 = Vector(com2_cgal.x(), com2_cgal.y(), com2_cgal.z());

  // orthonormal frames
  std::vector<unsigned> col_i = {0,1,2}, // column indices for the matrices used thereafter
    corn_i = {1,3,5}; // corner indices
  
  std::vector< Vector > tmp1, tmp2;
  InternalNT vol1=1, vol2=1;
  for(unsigned i : col_i){
    Vector_3 u = bbox1[ corn_i[i] ]-bbox1[0]; tmp1.push_back( Vector( u[0], u[1], u[2])); // CGAL and Eigen formats
    Vector_3 v = bbox2[ corn_i[i] ]-bbox2[0]; tmp2.push_back( Vector( v[0], v[1], v[2]));
    vol1 *= sqrt(u*u);
    vol2 *= sqrt(v*v);
  }
  // std::cerr << "bbox volumes " << vol1 << " " << vol2 << "\n";
  // to make canonical: sort vectors by increasing length
  std::sort( tmp1.begin(), tmp1.end(), [ ](const Vector& a, const Vector& b) { return a.squaredNorm() < b.squaredNorm();});
  std::sort( tmp2.begin(), tmp2.end(), [ ](const Vector& a, const Vector& b) { return a.squaredNorm() < b.squaredNorm();});

  // create the orthonormal frames
  for(unsigned i : col_i){
    tmp1[i].normalize(); F1.col(i) = tmp1[i];
    tmp2[i].normalize(); F2.col(i) = tmp2[i];
  }
  // make sure they are right handed, by respecting the ordering of vectors just defined
  InternalNT unit_vol1 = F1.col(2).dot(F1.col(0).cross(F1.col(1)));
  if (unit_vol1<0) F1.col(0) *= -1;
  InternalNT unit_vol2 = F2.col(2).dot(F2.col(0).cross(F2.col(1)));
  if (unit_vol2<0) F2.col(0) *= -1;
}

template <class K3Input, class InternalNT>
template <class PointContainer>
typename K3Input::FT T_Point_cloud_rigid_registration_with_bbox_3<K3Input,InternalNT>::
Hausdorff_distance_one_sided(const PointContainer& x, const PointContainer& y){
  FT hd = -1;
  for(auto px : x){
    FT hd_x = -1;
    for(auto py: y){
      FT d = CGAL::squared_distance(px, py);
	if (hd_x<0 || d<hd_x) hd_x = d;
    }//py
    if (hd < 0 || hd_x>hd) hd = hd_x;
  }//px
  return sqrt(hd);
}

template <class K3Input, class InternalNT>
template <class PointContainer, class OutputIterator>
T_Point_cloud_rigid_registration_with_bbox_3<K3Input,InternalNT>::
 T_Point_cloud_rigid_registration_with_bbox_3(const PointContainer& x, const PointContainer& y, OutputIterator out){
  Vector com1, com2;
  Matrix F1, F2;
  FT hd_best = -1;
  
  Self::compute_com_and_frames(x, y, com1, com2, F1, F2);

  PointContainer y_moved, y_best; 
  y_moved.reserve(y.size()); // set capacity
  int signs[] = {-1, 1}; // to explore the 4 possible alignments
  for(int s1: signs){
    F1.col(0) *= s1; F1.col(1) *= s1;
    
    for (int s2: signs){
      F2.col(0) *= s2; F2.col(1) *= s2;

      // with the 2 matrices F1 and F2, compute the positions of the points in y
      y_moved.resize(0);
      for (Point_3 p : y){
	Vector p_vector = Vector(p.x()-com2[0], p.y()-com2[1], p.z()-com2[2]);
	Vector rotated_vec = F1 * (F2.transpose() * p_vector); // rewrite p_vec in F2, then move to F1
	Vector transformed_vector = rotated_vec + com1;
	Point_3 pp(transformed_vector[0],transformed_vector[1], transformed_vector[2]);
	y_moved.push_back(pp);
      }// p in y
      FT hd = Self::Hausdorff_distance(x, y_moved);	
      std::cerr << "Hausdorff " << hd << "\n";
      if (hd_best < 0 || hd<hd_best){
	hd_best = hd; y_best = y_moved;
      }
      // restore F2
      F2.col(0) *= s2; F2.col(1) *= s2;
    }//s2
    // restore F1
    F1.col(0) *= s1; F1.col(1) *= s1;
  }// s1

  // final transfer
  for(auto p : y_best) *out = p;
/*
  // compute rotation + apply to point + dump into ostream
  for (Point_3 p : y){
    Vector p_vector = Vector(p.x()-com2[0], p.y()-com2[1], p.z()-com2[2]);
    Vector rotated_vec = F1 * (F2.transpose() * p_vector); // rewrite p_vec in F2, then move to F1
    Vector transformed_vector = rotated_vec + com1;
    *out = Point_3(transformed_vector[0],transformed_vector[1], transformed_vector[2]);
  }
*/
}


  }//end namespace GT
}//end namespace SBL
