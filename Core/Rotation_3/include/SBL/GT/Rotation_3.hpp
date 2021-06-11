#ifndef _ROTATION_3_HPP_
#define _ROTATION_3_HPP_
#include <Eigen/Geometry>
#include <iostream>
/** \file Rotation_3.hpp
    \brief Low level classes and static methods for 3d rotations.
    \author Timothée O'Donnell
    \details
        <b>Namespace</b>: GT

        <b>Dependency level</b>: 0\n

        <b>Dependency list</b> :None\n
        <b>External Dependency list</b> :
        \li Eigen
*/
namespace SBL
{

  namespace GT
  {

  /**
  \sbl_add_package_main_class{Rotation_3, T_Rotation_3, static 3d rotation methods.,
      \details  static 3d rotation methods.
      \tparam iterator for the points in to rotate
      \tparam Matrixtype used in operations
      \tparam Number type
  }
  */
        template <class Point_container_iterator,class NT,class Back_inserter>

        class T_Rotation_3;
        template <class Point_container_iterator,class NT,class Back_inserter>

        class T_Rotation_3{
        public:
            typedef Eigen::Matrix<NT,3,1> point;
            typedef Eigen::Matrix<NT,3,1> vector;
            typedef Eigen::Matrix<NT, 3, 3> Matrix33;
            //! @}
            //! \name Static functions
            //! @{
      public:
            //! \fn static void Axis_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,Matrixtype Axis_of_rotation,NT angle,const Back_inserter& Rotated_points_begin)
            //! \brief Rotates points around axis by a specified angle
            static void Axis_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                                   vector Axis_of_rotation,NT angle,
                                                                                   Back_inserter& Rotated_points_begin);

            //! \fn static void Axis_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,Matrixtype Center_of_rotation,Matrixtype Axis_of_rotation,NT angle,const Back_inserter& Rotated_points_begin)
            //! \brief Centers and Rotates points around axis by a specified angle
            static void Axis_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                                   point Center_of_rotation,vector Axis_of_rotation,NT angle,
                                                                                   Back_inserter& Rotated_points_begin);
            //! \fn static void Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,Matrixtype Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, Matrixtype x,Matrixtype y,Matrixtype z,const Back_inserter& Rotated_points_begin)
            //! \brief Centers and Rotates points around 3 specied orthogonal axes
            static void Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                      point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, vector x,vector y,vector z,
                                      Back_inserter& Rotated_points_begin);
            //! \fn static void Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,Matrixtype Center_of_rotation, NT angle_x, NT angle_y, NT angle_z,const Back_inserter& Rotated_points_begin)
            //! \brief Centers and Rotates points around  x y z unity axes
            static void Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                      point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z,
                                      Back_inserter& Rotated_points_begin);
            //! \fn static void Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end, NT angle_x, NT angle_y, NT angle_z,const Back_inserter& Rotated_points_begin)
            //! \brief Rotates points around x y z unity axes
            static void Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                       NT angle_x, NT angle_y, NT angle_z,
                                      Back_inserter& Rotated_points_begin);
            //! \fn static Eigen::Quaternion<NT> Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end, NT angle_x, NT angle_y, NT angle_z, Matrixtype x,Matrixtype y,Matrixtype z,const Back_inserter& Rotated_points_begin)
            //! \brief Rotates points around 3 specfied orthogonal axes
            static void Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                      NT angle_x, NT angle_y, NT angle_z, vector x,vector y,vector z,
                                      Back_inserter& Rotated_points_begin);
            //! \fn static Eigen::Quaternion<NT> get_quaternion(NT angle,vector axis)
            //! \brief get quaternions from angle and axis
            static Eigen::Quaternion<NT> get_quaternion(NT angle,vector axis);
            //! \fn static Matrix33 get_rotationmatrix(NT angle, vector axis)
            //! \brief get rotation matrix from angle and axis
            static Matrix33 get_rotationmatrix(NT angle, vector axis);
            //! @}
        };
        template <class Point_container_iterator,class NT,class Back_inserter>

        Eigen::Quaternion<NT> T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::get_quaternion(NT angle, vector axis)
        {
            return Eigen::AngleAxis<NT>(angle, axis);
        }
        template <class Point_container_iterator,class NT,class Back_inserter>

        typename T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::Matrix33
       T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::get_rotationmatrix(NT angle, vector axis)
        {
            return Eigen::AngleAxis<NT>(angle, axis);
        }

        template <class Point_container_iterator,class NT,class Back_inserter>

        void T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::Axis_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                               vector Axis_of_rotation,NT angle,
                                                                               Back_inserter& Rotated_points_begin)
        {
            Matrix33 R = get_quaternion(angle,Axis_of_rotation).normalized().toRotationMatrix();
            for(Point_container_iterator it=Points_to_rotate_begin;it!=Points_to_rotate_end;it++,Rotated_points_begin++)
            {
                *Rotated_points_begin=R*(*Points_to_rotate_begin);
            }
        }


        template <class Point_container_iterator,class NT,class Back_inserter>

        void T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::Axis_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                               point Center_of_rotation, vector Axis_of_rotation,NT angle,
                                                                               Back_inserter& Rotated_points_begin)
        {
            Matrix33 R = get_quaternion(angle,Axis_of_rotation).normalized().toRotationMatrix();
            for(Point_container_iterator it=Points_to_rotate_begin;it!=Points_to_rotate_end;it++,Rotated_points_begin++)
            {
                *Rotated_points_begin=R*((*Points_to_rotate_begin)-(*Center_of_rotation));
            }
        }
        template <class Point_container_iterator,class NT,class Back_inserter>
        void T_Rotation_3<Point_container_iterator, NT, Back_inserter>
        ::Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                                                point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, vector x,vector y,vector z,
                                                                                                Back_inserter& Rotated_points_begin)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, x)
              * Eigen::AngleAxisf(angle_y,  y)
              * Eigen::AngleAxisf(angle_z, z);
            for(Point_container_iterator it=Points_to_rotate_begin;it!=Points_to_rotate_end;it++,Rotated_points_begin++)
            {
                *Rotated_points_begin=R*((*Points_to_rotate_begin)-(*Center_of_rotation));
            }
        }
        template <class Point_container_iterator,class NT,class Back_inserter>
        void T_Rotation_3<Point_container_iterator, NT, Back_inserter>
        ::Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                                                point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z,
                                                                                                Back_inserter& Rotated_points_begin)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, Eigen::Matrix<NT,3,1>::UnitX())
              * Eigen::AngleAxisf(angle_y,  Eigen::Matrix<NT,3,1>::UnitY())
              * Eigen::AngleAxisf(angle_z, Eigen::Matrix<NT,3,1>::UnitZ());
            for(Point_container_iterator it=Points_to_rotate_begin;it!=Points_to_rotate_end;it++,Rotated_points_begin++)
            {
                *Rotated_points_begin=R*((*Points_to_rotate_begin)-(*Center_of_rotation));
            }
        }
        template <class Point_container_iterator,class NT,class Back_inserter>
        void T_Rotation_3<Point_container_iterator, NT, Back_inserter>
        ::Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                                                NT angle_x, NT angle_y, NT angle_z, vector x,vector y,vector z,
                                                                                                Back_inserter& Rotated_points_begin)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, x)
              * Eigen::AngleAxisf(angle_y,  y)
              * Eigen::AngleAxisf(angle_z, z);
            for(Point_container_iterator it=Points_to_rotate_begin;it!=Points_to_rotate_end;it++,Rotated_points_begin++)
            {
                *Rotated_points_begin=R*(*Points_to_rotate_begin);
            }
        }

        template <class Point_container_iterator,class NT,class Back_inserter>
        void T_Rotation_3<Point_container_iterator, NT, Back_inserter>
        ::Euler_angles_rotation(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                                                NT angle_x, NT angle_y, NT angle_z,
                                                                                                Back_inserter& Rotated_points_begin)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, Eigen::Vector3f::UnitX())
              * Eigen::AngleAxisf(angle_y,  Eigen::Vector3f::UnitY())
              * Eigen::AngleAxisf(angle_z, Eigen::Vector3f::UnitZ());
            std::cout << R <<std::endl;
            for(Point_container_iterator it=Points_to_rotate_begin;it!=Points_to_rotate_end;it++,Rotated_points_begin++)
            {
                *Rotated_points_begin=R*(*Points_to_rotate_begin);
            }
        }

  }
}
#endif
