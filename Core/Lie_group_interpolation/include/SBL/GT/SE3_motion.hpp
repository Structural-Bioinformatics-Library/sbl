#pragma once

#include <SBL/GT/SE3_representation.hpp>

namespace SBL {
  namespace GT {

/**
\sbl_add_package_main_class{Lie_group_interpolation, T_SE3_motion,Rigid motion in 3D,
    \details Ridig motion in 3D
    \tparam InputNT    Number type used in inputs
    \tparam InternalNT Number type used for internal calculations
}
*/

template <class InputNT, class InternalNT> class T_SE3_motion;

template <class InputNT, class InternalNT>
class T_SE3_motion : public T_SE3_representation<InputNT, InternalNT> {
public:
    typedef typename T_SE3_representation<InputNT, InternalNT>::FT                            FT;
    typedef typename T_SE3_representation<InputNT, InternalNT>::SE3_Matrix_internal           SE3_Matrix_internal;
    typedef typename T_SE3_representation<InputNT, InternalNT>::SO3_Matrix_internal           SO3_Matrix_internal;
    typedef typename T_SE3_representation<InputNT, InternalNT>::Vector3_internal              Vector3_internal;
    typedef typename T_SE3_representation<InputNT, InternalNT>::Vector3_input                 Vector3_input;
    typedef typename T_SE3_representation<InputNT, InternalNT>::Matrix3_input                 Matrix3_input;
    typedef typename T_SE3_representation<InputNT, InternalNT>::SE3                           SE3;

    SO3_Matrix_internal m_S_matrix;
    Vector3_internal m_U_vector;
    FT m_theta;

    Vector3_internal m_com_1; SO3_Matrix_internal m_axes_1;
    Vector3_internal m_com_2; SO3_Matrix_internal m_axes_2;

    T_SE3_motion(){
        m_com_1 = Vector3_internal::Zero();
        m_com_2 = Vector3_internal::Zero();
        m_axes_1 = SO3_Matrix_internal::Identity();
        m_axes_2 = SO3_Matrix_internal::Identity();
        this->m_rotation_matrix = m_axes_2 * m_axes_1.transpose();
        this->m_translation_vector = m_com_2 - m_com_1;
        m_theta = get_theta(this->m_rotation_matrix);
        m_S_matrix = SO3log(this->m_rotation_matrix);
        m_U_vector = get_Vinverse(m_S_matrix) * this->m_translation_vector;
    }

    T_SE3_motion(Vector3_input com_1, Matrix3_input axes_1, Vector3_input com_2, Matrix3_input axes_2) {
        for (int i = 0; i < 3; i++){
            m_com_1[i] = static_cast<FT>(com_1[i]);
            m_com_2[i] = static_cast<FT>(com_2[i]);
            for (int j = 0; j < 3; j++){
                m_axes_1(i, j) = static_cast<FT>(axes_1(i, j));
                m_axes_2(i, j) = static_cast<FT>(axes_2(i, j));
            }
        }
	// bringing m_axes_1 into m_axes_2
        this->m_rotation_matrix = m_axes_2 * m_axes_1.transpose();
	
        this->m_translation_vector = m_com_2 - m_com_1;
        m_theta = get_theta(this->m_rotation_matrix);
        m_S_matrix = SO3log(this->m_rotation_matrix);
        m_U_vector = get_Vinverse(m_S_matrix) * this->m_translation_vector;
    }

    T_SE3_motion(Vector3_input com, Matrix3_input axes){
        for (int i = 0; i < 3; i++){
            m_com_1[i] = 0;
            m_com_2[i] = static_cast<FT>(com[i]);
            for (int j = 0; j < 3; j++){
                m_axes_1(i, j) = static_cast<FT>(1) ? (i == j) : static_cast<FT>(0);
                m_axes_2(i, j) = static_cast<FT>(axes(i, j));
            }
        }
        this->m_rotation_matrix = m_axes_2;
        this->m_translation_vector = m_com_2;
        m_theta = get_theta(this->m_rotation_matrix);
        m_S_matrix = SO3log(this->m_rotation_matrix);
        m_U_vector = get_Vinverse(m_S_matrix) * this->m_translation_vector;
    }

    public:

    // Accessors for the member variables m_S_matrix, m_U_vector, and m_theta
    Vector3_input u_vector() const { return Vector3_input(static_cast<InputNT>(m_U_vector[0].to_double()), static_cast<InputNT>(m_U_vector[1].to_double()), static_cast<InputNT>(m_U_vector[2].to_double())); }
    Matrix3_input s_matrix() const { Matrix3_input M;
        for (int i = 0; i < 3; i++){
            for (int j = 0; j < 3; j++){
                M(i, j) = static_cast<InputNT>(m_S_matrix(i, j).to_double());
            }
        }
        return M;
    }
    InputNT theta() const { return static_cast<InputNT>(m_theta.to_double()); }

  // Indices: 1: initial 2: final
    template <class Point>
    Point transform_point (const Point& point) const {
      // could we have more variations here? what does this correspond to if we have different frame here? TO DO: add more details 
      //  return transform_point (point, m_com_1, m_axes_1);
      
      Vector3_internal point_vector = Vector3_internal(static_cast<FT>(point.x()), static_cast<FT>(point.y()), static_cast<FT>(point.z()));
      // two equivalent formulae; the latter used the pre-computed rotation matrix
      // Vector3_internal transformed_point_vector = this->m_axes_2 * (this->m_axes_1.transpose()*(point_vector-m_com_1)) + m_com_2;
      Vector3_internal transformed_point_vector = this->m_rotation_matrix * (point_vector-m_com_1) + m_com_2;
      return Point(transformed_point_vector[0].to_double(), transformed_point_vector[1].to_double(), transformed_point_vector[2].to_double());
    }

  /*
    template <class Point>
    Point transform_point (const Point& point, const Vector3_internal& com, const SO3_Matrix_internal& axes) const {
        Vector3_internal point_vector = Vector3_internal(static_cast<FT>(point.x()), static_cast<FT>(point.y()), static_cast<FT>(point.z()));
        //Vector3_internal transformed_point_vector = this->m_rotation_matrix * (point_vector-com) + this->m_translation_vector + com;
        // TODO: the formula should probably similar to, m_rotation_matrix * axes.transpose() * point_vector + m_translation_vector + com, will check 
      Vector3_internal transformed_point_vector = this->m_axes_2 * (this->m_axes_1.transpose()*(point_vector-com)) + m_com_2;
      return Point(transformed_point_vector[0].to_double(), transformed_point_vector[1].to_double(), transformed_point_vector[2].to_double());
    }
  */
};


  }//end namespace CSB
}//end namespace GT
