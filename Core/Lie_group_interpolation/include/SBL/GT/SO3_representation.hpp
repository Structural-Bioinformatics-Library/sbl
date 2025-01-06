#pragma once

#include <cmath>
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Geometry>
#include <SBL/GT/SE3_representation.hpp>

namespace SBL {
  namespace GT {

/**
\sbl_add_package_main_class{Lie_group_interpolation, T_SO3_representation,SE3,
    \details Rotations in 3D
    \tparam InputNT    Number type used in inputs
    \tparam InternalNT Number type used for internal calculations
}
*/

template <class INT, class ONT>
class T_SO3_representation : public T_SE3_representation<INT, ONT>{
  public:
  typedef ONT FT;
  typedef T_SE3_representation<INT, ONT> SE3;
  typedef T_SO3_representation<INT, ONT> SO3;
  typedef Eigen::Matrix<ONT, 3, 3> SO3_Matrix;
  typedef Eigen::Vector<ONT,3> Vector3;
  typedef Eigen::Quaternion<ONT> Quaternion;
  typedef Eigen::AngleAxis<ONT> AngleAxis;

  SO3_Matrix matrix;
  Quaternion quaternion;
  SE3 se3_rep;

  protected:
  
  public:

  //todo: add constructors from Euler angles, angle axis, quaternion
  //constructor from Rotation matrix
  T_SO3_representation(const Eigen::Matrix<INT,3,3>& R) : se3_rep(SE3(Eigen::Vector<INT,3>::Zero(), R)), matrix(R.template cast<FT>()), quaternion(Quarternion(matrix)){};
  
  //constructor from quaternion
  T_SO3_representation(const Eigen::Quaternion<INT>& q) : quaternion(q.template cast<FT>()), matrix(quaternion.toRotationMatrix()), se3_rep(SE3(Eigen::Vector<INT,3>::Zero(), q.toRotationMatrix())){};
  
  //constructor from two vectors: should change it to two pairs of 2 vectors
  // T_SO3_representation(const Vector3& vector1, const Vector3& vector2) : se3_rep(SE3(Vector3::Zero(), Quaternion::FromTwoVectors(vector1, vector2).toRotationMatrix())), quaternion(Quaternion::FromTwoVectors(vector1, vector2)), matrix(quaternion.toRotationMatrix()){};
  
  //constructor from four scalars for the quaternion
  T_SO3_representation(const INT& x, const INT& y, const INT& z, const INT& w) : quaternion(Quaternion(w, x, y, z).template cast<FT>()), matrix(quaternion.toRotationMatrix()), se3_rep(SE3 (Eigen::Vector<INT,3>::Zero(), matrix.template cast<INT>())){};
  
  //constructor from Euler angles
   T_SO3_representation(const INT& roll, const INT& pitch, const INT& yaw) : 
   quaternion(Quaternion(AngleAxis(roll, Eigen::Vector<INT,3>::UnitX()) * AngleAxis(pitch, Eigen::Vector<INT,3>::UnitY()) * AngleAxis(yaw, Eigen::Vector<INT,3>::UnitZ())).template cast<FT>()), 
   matrix(quaternion.toRotationMatrix()), 
   se3_rep(SE3(Vector3::Zero(), matrix.template cast<INT>())){};

  // NB: check https://eigen.tuxfamily.org/dox/group__TutorialGeometry.html

  // see paper Metrics for 3D Rotations: Comparison and Analysis for these distances
  public:

  INT phi2(const SO3& other) const {
    Quaternion q1 = quaternion;
    Quaternion q2 = other.quaternion;
    Quaternion q_diff = q2 - q1, q_sum = q2 + q1;
    return min(q_diff.norm(), q_sum.norm()).template cast<INT>();
  }
  INT phi3(const SO3& other) const{
    Quaternion q1 = quaternion;
    Quaternion q2 = other.quaternion;
    ONT dot = abs(q1.dot(q2));
    return acos(dot).template cast<INT>();
  }
  INT phi4(const SO3& other) const{
    Quaternion q1 = quaternion;
    Quaternion q2 = other.quaternion;
    ONT dot = abs(q1.dot(q2));
    return (1-dot).template cast<INT>();
  }
  INT phi5(const SO3& other) const{
    SO3_Matrix R1 = matrix;
    SO3_Matrix R2 = other.matrix;
    SO3_Matrix R_prod = R1 * R2.transpose(), X = SO3_Matrix::Identity() - R_prod;
    return(X.norm()).template cast<INT>();
  }
  INT phi6(const SO3& other) const{
    SO3_Matrix R1 = matrix;
    SO3_Matrix R2 = other.matrix;
    SO3_Matrix R_prod = R1 * R2.transpose(), X = SO3_Matrix::Identity() - R_prod;
    return abs(log(X.norm())).template cast<INT>();
  }

  //interpolate between two SO3 matrices
  template <typename InputIterator>
  void interpolate(const SO3& other, unsigned n, InputIterator begin, InputIterator end) const{
    se3_rep.interpolate(other.se3_rep, n, begin, end);
  }
  
  // overload the out operator
  friend std::ostream& operator<<(std::ostream& os, const T_SO3_representation& so3) {
        os << "Matrix:\n" << so3.matrix.template cast<INT>() << "\nQuaternion:\n" << (so3.quaternion.template cast<INT>()).coeffs() << "\n";
        return os;
    }

};

  }//end namespace CSB
}//end namespace GT
