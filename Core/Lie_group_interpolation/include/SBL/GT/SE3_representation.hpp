#pragma once

#include <Eigen/Core>
#include <CGAL/Gmpfr.h>

// Trigonometric_interval_kernel.hpp choses between 2 options: _mpfi and _boost
#include <SBL/GT/Trigonometric_interval_kernel.hpp>

namespace SBL {
  namespace GT {

/**
\sbl_add_package_main_class{Lie_group_interpolation, T_SE3_representation,SE3,
    \details Ridig motion in 3D
    \tparam InputNT    Number type used in inputs
    \tparam InternalNT Number type used for internal calculations
}
*/

template <class InputNT, class InternalNT> class T_SE3_representation;

//i===============================================================================
// Functions used in the class
//i===============================================================================

// Utility for calculating the angle of a rotation matrix
template <class FT>
FT get_theta (Eigen::Matrix<FT, 3, 3>& S){
  std::vector<FT> s(3); s[0] = S(2,1); s[1] = S(0,2); s[2] = S(1,0);
  FT theta = CGAL::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
  assert(theta>=0 && theta<=M_PI); // properties of skew-sym matrices
  return theta;
}

// Utility for calculating the Vinverse of a rotation matrix (refer paper)
template <class FT>
Eigen::Matrix<FT, 3, 3> get_Vinverse(Eigen::Matrix<FT, 3, 3>& matrix){
  FT theta = get_theta(matrix);
  FT sinTheta = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta);
  FT cosTheta = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(theta);
  FT theta2 = theta * theta;
  Eigen::Matrix<FT, 3, 3> Vinverse = Eigen::Matrix<FT, 3, 3>::Identity();
  if (theta > 0) {
    // Page 5 Equation 20 of Eberly's paper
    FT c = (1-((theta*sinTheta)/(2-2*cosTheta)))/theta2;
    Vinverse = Eigen::Matrix<FT, 3, 3>::Identity() - 0.5 * matrix + c * matrix * matrix;
  }
  return Vinverse;
}


//Utility for calculating the Logarithm of a rotation matrix
template <class FT> 
Eigen::Matrix<FT, 3, 3> SO3log(Eigen::Matrix<FT, 3, 3>& matrix){
  Eigen::Matrix<FT, 3, 3>  S;
  // Validate that the input is a proper rotation matrix (R^T R ≈ I, det ≈ 1)
  {
    Eigen::Matrix<FT, 3, 3> RtR = matrix.transpose() * matrix;
    Eigen::Matrix<FT, 3, 3> I = Eigen::Matrix<FT, 3, 3>::Identity();
    FT orth_err = (RtR - I).norm();
    FT det = matrix.determinant();
    FT det_err = det - static_cast<FT>(1);
    if (det_err < 0) det_err = -det_err;
    if (CGAL::to_double(orth_err) > 1e-6 || CGAL::to_double(det_err) > 1e-6) {
      std::cerr << "SO3log ERROR: input is not a valid rotation matrix!"
                << " ||R^T R - I||=" << CGAL::to_double(orth_err)
                << " |det(R)-1|=" << CGAL::to_double(det_err)
                << " trace=" << CGAL::to_double(matrix.trace()) << std::endl;
    }
  }
  FT arg = static_cast<FT>(0.5) * (matrix.trace() - 1);
  assert(arg >-1);
  if (arg>-1){
    // angle < pi
    if (arg<1){
      // non zero angle
      FT angle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg);
      FT sinAngle = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(angle);
      FT preFactor = angle/(2*sinAngle);  
      // Page 4 Equation 11 of Eberly's paper
      S = preFactor * (matrix - matrix.transpose());
    }
    else{
      // angle is zero
      S = Eigen::Matrix<FT, 3, 3>::Zero();
    }
    return S;
    }
  else{
    // todo pi-case: fix this case; see pragraph after Eq 11 in Eberly's paper
    std::cerr<<"ANGLE IS PI: arg=" << CGAL::to_double(arg)
             << " trace=" << CGAL::to_double(matrix.trace()) << std::endl;
    // The procedure for angle pi is different; copied from the pseudo code in the paper given at the last page
    // angle is pi
    // knowing R+I is symmetric and wanting to avoid bias, we use R(i,j)+R(j,i)/2 for the off-diagonal elements rather than R(i,j)
    std::vector<FT> s(3);
    if (matrix(0,0) >= matrix(1,1))
    {
      if (matrix(0,0)>=matrix(2,2))
      {s[0] = static_cast<FT>(1) + matrix(0,0); s[1] = static_cast<FT>(0.5) * (matrix(0,1) + matrix(1,0)); s[2] = static_cast<FT>(0.5) * (matrix(0,2) + matrix(2,0));}
      else 
      {s[0] = static_cast<FT>(0.5) * (matrix(2,0) + matrix(0,2)); s[1] = static_cast<FT>(0.5) * (matrix(1,2) + matrix(2,1)); s[2] = static_cast<FT>(1) + matrix(2,2);}
    }
    else
    {
      if (matrix(1,1)>=matrix(2,2))
      {s[0] = static_cast<FT>(0.5) * (matrix(0,1) + matrix(1,0)); s[1] = static_cast<FT>(1) + matrix(1,1); s[2] = static_cast<FT>(0.5) * (matrix(1,2) + matrix(2,1));}
      else
      {s[0] = static_cast<FT>(0.5) * (matrix (0,2) + matrix (2,0)); s[1] = static_cast<FT>(0.5) * (matrix (1,2) + matrix (2,1)); s[2] = static_cast<FT>(1) + matrix (2,2);}
    }
    // normalization. todo TODO: add a proper explanation
    FT norm = CGAL::sqrt(s[0]*s[0] + s[1]*s[1] + s[2]*s[2]);
    if (norm > 0){
      // Potentially problematic to compute this way
      FT adjustFactor = static_cast<FT>(FT(M_PI)*CGAL::sqrt(static_cast<FT>(0.5))/norm);
      for (int idx = 0; idx<3; idx++) s[idx] *= adjustFactor;
    }
    else {
      for (int idx = 0; idx<3; idx++) s[idx] = 0;
    }
    // fill in the skew symmetric matrix 
    S(0,0) = 0;         S(0,1) = -1*s[2];    S(0,2) = s[1];
    S(1,0) = s[2];      S(1,1) = 0;          S(1,2) = -1*s[0];
    S(2,0) = -1*s[1];   S(2,1) = s[0];       S(2,2) = 0;
  }
  return S;
}

// Class
//i===============================================================================
// InputNT: Input Number Type; InternalNT: Operation Number Type
template <class InputNT, class InternalNT>
class T_SE3_representation{
  public:
  typedef InternalNT FT;
  typedef Eigen::Matrix<FT, 4, 4> SE3_Matrix_internal;
  typedef Eigen::Matrix<FT, 3, 3> SO3_Matrix_internal;
  typedef Eigen::Vector<FT, 3> Vector3_internal;

  typedef Eigen::Vector<InputNT, 3> Vector3_input;
  typedef Eigen::Matrix<InputNT, 3, 3> Matrix3_input;
  typedef Eigen::Matrix<InputNT, 4, 4> Matrix4_input;

  typedef T_SE3_representation<InputNT, InternalNT> SE3;
  
  SO3_Matrix_internal m_rotation_matrix;
  Vector3_internal m_translation_vector;

  // empty constructor
  T_SE3_representation() : m_rotation_matrix(SO3_Matrix_internal::Identity()), m_translation_vector(Vector3_internal::Zero()) {};
  
  // constructor from rigid body (center of mass + axes vectors)
  T_SE3_representation(const Vector3_input& center, const Matrix3_input& axes);

  // constructor from frames, centers and axes
  T_SE3_representation(const Vector3_input& center1, const Matrix3_input& axes1, const Vector3_input& center2, const Matrix3_input& axes2);

  // constructor from SE3 matrix 
  T_SE3_representation(const SE3_Matrix_internal& matrix);

  // constructor from SO3 matrix and translation vector internal rep
  T_SE3_representation(const SO3_Matrix_internal& matrix, const Vector3_internal& translation);

  // internal SE3 matrix representation
  SE3_Matrix_internal se3matrix() const { SE3_Matrix_internal M = SE3_Matrix_internal::Identity(); for (int i = 0; i<3; i++) { M(i, 3) = m_translation_vector(i); for (int j=0; j<3; j++) M(i, j) = m_rotation_matrix(i, j);} return M;}
  
  // return the rotation part
  Matrix3_input rotation() const { Matrix3_input R; for (int i = 0; i<3; i++) for (int j=0; j<3; j++) R(i,j) = m_rotation_matrix(i,j).to_double(); return R;};
  
  // return the translation part
  Vector3_input translation() const { Vector3_input T; for (int i = 0; i<3; i++) T(i) = m_translation_vector(i).to_double(); return T;};
  
  // return the matrix
  Matrix4_input matrix() const { SE3_Matrix_internal se3 = se3matrix(); Matrix4_input M; for (int i = 0; i<4; i++) for (int j=0; j<4; j++) M(i,j) = se3(i,j).to_double(); return M; };

  
  // return the resultant SE3 matrix; i.e interpolating between this SE3_rep and other, find the SE3 matrix at time t (0<=t<=1)
  SE3 interpolate(SE3& other, InputNT time);

  // overload the = operator
  T_SE3_representation& operator=(const T_SE3_representation& other) {
    m_rotation_matrix = other.m_rotation_matrix;
    m_translation_vector = other.m_translation_vector;
    return *this;
  }

  public:
  // add distances
  // xfc: ref for formulae
  InputNT transform_distance(const SE3& other) const;
  
  // xfc relation to get_resultant() ???
  //interpolate between two SE3 matrices with the InputIterator
  template <typename OutputIterator>
  void interpolate(const SE3& other, unsigned n, OutputIterator iterator, int factordiv = 1);

  // overload the out operator 
  friend std::ostream& operator<<(std::ostream& os, const T_SE3_representation& se3) { 
    for (int idx = 0; idx < 3; ++idx) os << se3.m_translation_vector(idx).to_double() << "\n";
    for (int idx = 0; idx < 3; ++idx) {for (int jdx = 0; jdx < 3; ++jdx) os << se3.m_rotation_matrix(idx, jdx).to_double() << " "; os << "\n";}
    return os;
  }

};

// xfc: check; from discussion in stackexchange
template<class InputNT, class InternalNT>
InputNT T_SE3_representation<InputNT, InternalNT>::transform_distance(const SE3& other ) const{
  // Get the rotation matrices
  SO3_Matrix_internal R0 = m_rotation_matrix;
  SO3_Matrix_internal R1 = other.m_rotation_matrix;
  // Get the translation vectors
  Vector3_internal t0 = m_translation_vector;
  Vector3_internal t1 = other.m_translation_vector;
  // Get the inverse of the rotation matrices
  SO3_Matrix_internal R0inv = R0.transpose();
  SO3_Matrix_internal R1inv = R1.transpose();
  // compute difference from positions
  Vector3_internal tdiff_1 = t0 - R1inv * t1;
  Vector3_internal tdiff_2 = t1 - R0inv * t0;
  return static_cast<InputNT>((tdiff_1.norm() + tdiff_2.norm())/2);
}

template <class InputNT, class InternalNT>
T_SE3_representation<InputNT,InternalNT>::T_SE3_representation(const SE3_Matrix_internal& matrix) {
    for (int idx = 0; idx < 3; ++idx) {
        m_translation_vector(idx) = matrix(idx, 3);
        for (int jdx = 0; jdx < 3; ++jdx) {
            m_rotation_matrix(idx, jdx) = matrix(idx, jdx);
        }
    }
}

template <class InputNT, class InternalNT>
T_SE3_representation<InputNT,InternalNT>::T_SE3_representation(const SO3_Matrix_internal& matrix, const Vector3_internal& translation) {
    m_rotation_matrix = matrix;
    m_translation_vector = translation;
}


template <class InputNT, class InternalNT>
T_SE3_representation<InputNT,InternalNT>::T_SE3_representation(const Vector3_input& center, const Matrix3_input& axes) {
    for (int idx = 0; idx < 3; ++idx) {
        m_translation_vector(idx) = static_cast<InternalNT>(center(idx));
        for (int jdx = 0; jdx < 3; ++jdx) m_rotation_matrix(idx, jdx) = static_cast<InternalNT>(axes(idx, jdx)); 
    }
}


template <class InputNT, class InternalNT>
T_SE3_representation<InputNT,InternalNT>::T_SE3_representation(const Vector3_input& center1, const Matrix3_input& axes1, const Vector3_input& center2, const Matrix3_input& axes2) {
    Matrix3_input R = axes1 * axes2.transpose();
    Vector3_input t = center1 - center2;
    for (int idx = 0; idx < 3; ++idx) {
        m_translation_vector(idx) = static_cast<InternalNT>(t(idx));
        for (int jdx = 0; jdx < 3; ++jdx) m_rotation_matrix(idx, jdx) = static_cast<InternalNT>(R(idx, jdx));  
    }
}

template <class InputNT, class InternalNT>
template <typename OutputIterator>
void T_SE3_representation<InputNT,InternalNT>::interpolate(const SE3& other, unsigned n, OutputIterator iterator, int factordiv) { 
    // Check the input
    assert(n > 1);
    // Get the rotation matrices
    SO3_Matrix_internal R0 = m_rotation_matrix; SO3_Matrix_internal R1 = other.m_rotation_matrix;
    // Get the translation vectors
    Vector3_internal t0 = m_translation_vector; Vector3_internal t1 = other.m_translation_vector;
    // Get the inverse of the first rotation matrix
    SO3_Matrix_internal R0inv = R0.transpose();
    // Net rotation matrix and tinv (Refer paper)
    SO3_Matrix_internal R = R1 * R0inv;
    Vector3_internal tinv = -1 * R0inv * t0;
    // Get the logarithm of the rotation matrix from SO3
    SO3_Matrix_internal S = SO3log(R);
    // Get the angle and V inverse
    FT theta = get_theta(S);
    SO3_Matrix_internal Vinverse = get_Vinverse(S);
    // Net translation difference
    Vector3_internal t_diff = t1 - (R1*R0.transpose())*t0;
    Vector3_internal U = Vinverse * t_diff;

    // Compute the interpolation as [exp(tS), tV(t)U; 0,0,0,1]
    for (unsigned idx = 0; idx < (n+1)/factordiv; idx++) {
        FT time = (static_cast<FT>(idx)) / (static_cast<FT>(n));
        FT tTheta = time * theta;
        FT tTheta2 = tTheta * tTheta; FT theta2 = theta * theta;
        FT tTheta3 = tTheta2 * tTheta; FT theta3 = theta2 * theta;
        FT sinTTheta = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(tTheta); 
        FT cosTTheta = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(tTheta);
        // we call exp(tS) as F
        SO3_Matrix_internal F = SO3_Matrix_internal::Identity();
        if (theta > 0) {
          // Page 4 Equation 14 of Eberly's paper
            F = SO3_Matrix_internal::Identity() + (sinTTheta / theta) * S + ((1 - cosTTheta) / (theta2)) * S * S;
        }
        SO3_Matrix_internal P = SO3_Matrix_internal::Identity();
        if (tTheta > 0) {
            // Page 6 Equation 24 of Eberly's paper, we call V(t) as P here to avoid confusion
            P = SO3_Matrix_internal::Identity() + ((1 - cosTTheta) / (time*theta2)) * S + ((tTheta - sinTTheta) / (time*theta3)) * S * S;
        }
        SO3_Matrix_internal G = F * R0;
        Vector3_internal t = F * t0 + time * P * U;
        SE3 newse3 = SE3(G, t);
        *iterator++ = newse3;
    }
}


//TODO: Integrate this function and the interpolate function into a single function
template <class InputNT,class InternalNT>
typename T_SE3_representation<InputNT,InternalNT>::SE3 T_SE3_representation<InputNT,InternalNT>::interpolate(SE3& other, InputNT time) {
  assert((time>=0) and (time<=1));
  // Get the rotation matrices
  SO3_Matrix_internal R0 = m_rotation_matrix; SO3_Matrix_internal R1 = other.m_rotation_matrix;
  // Get the translation vectors
  Vector3_internal t0 = m_translation_vector; Vector3_internal t1 = other.m_translation_vector;
  // Get the inverse of the first rotation matrix
  SO3_Matrix_internal R0inv = R0.transpose();
  // Net rotation matrix and tinv (Refer paper)
  SO3_Matrix_internal R = R1 * R0inv;
  Vector3_internal tinv = -1 * R0inv * t0;
  // Get the logarithm of the rotation matrix from SO3
  SO3_Matrix_internal S = SO3log(R);
  // Get the angle and V inverse
  FT theta = get_theta(S);
  SO3_Matrix_internal Vinverse = get_Vinverse(S);
  // Net translation difference
  Vector3_internal t_diff = t1 - (R1*R0.transpose())*t0;
  Vector3_internal U = Vinverse * t_diff;
  FT tTheta = static_cast<InternalNT>(time) * theta;
  FT tTheta2 = tTheta * tTheta; FT theta2 = theta * theta;
  FT tTheta3 = tTheta2 * tTheta; FT theta3 = theta2 * theta;
  FT sinTTheta = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(tTheta);  
  FT cosTTheta = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(tTheta);
  SO3_Matrix_internal F = SO3_Matrix_internal::Identity();
  if (theta > 0) {
    F = SO3_Matrix_internal::Identity() + (sinTTheta / theta) * S + ((1 - cosTTheta) / (theta2)) * S * S;
  }
  SO3_Matrix_internal P = SO3_Matrix_internal::Identity();
  if (tTheta > 0) {
    P = SO3_Matrix_internal::Identity() + ((1 - cosTTheta) / (static_cast<InternalNT>(time)*theta2)) * S + ((tTheta - sinTTheta) / (static_cast<InternalNT>(time)*theta3)) * S * S;
  }
  SO3_Matrix_internal G = F * R0;
  Vector3_internal t = F * t0 + static_cast<InternalNT>(time) * P * U;
  SE3 newse3 = SE3(G, t);
  return newse3;
}


  }//end namespace CSB
}//end namespace GT
