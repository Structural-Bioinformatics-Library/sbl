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
            //! \fn void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end, vector Axis_of_rotation,NT angle, Back_inserter& Rotated_points_begin)
            //! \brief Rotates points around axis by a specified angle
            void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                                   vector Axis_of_rotation,NT angle,
                                                                                   Back_inserter& Rotated_points_begin);

            //! \fn void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end, point Center_of_rotation,vector Axis_of_rotation,NT angle, Back_inserter& Rotated_points_begin)
            //! \brief Centers and Rotates points around axis by a specified angle
            void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                                                                   point Center_of_rotation,vector Axis_of_rotation,NT angle,
                                                                                   Back_inserter& Rotated_points_begin);
            //! \fn void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end, point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, vector x,vector y,vector z, Back_inserter& Rotated_points_begin)
            //! \brief Centers and Rotates points around 3 specied orthogonal axes
            void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                      point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, vector x,vector y,vector z,
                                      Back_inserter& Rotated_points_begin);
            //! \fn void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end, point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, Back_inserter& Rotated_points_begin)
            //! \brief Centers and Rotates points around  x y z unity axes
            void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                      point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z,
                                      Back_inserter& Rotated_points_begin);
            //! \fn void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end, NT angle_x, NT angle_y, NT angle_z, Back_inserter& Rotated_points_begin)
            //! \brief Rotates points around x y z unity axes
            void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                       NT angle_x, NT angle_y, NT angle_z,
                                      Back_inserter& Rotated_points_begin);
            //! \fn void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,NT angle_x, NT angle_y, NT angle_z, vector x,vector y,vector z,Back_inserter& Rotated_points_begin)
            //! \brief Rotates points around 3 specfied orthogonal axes
            void operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
                                      NT angle_x, NT angle_y, NT angle_z, vector x,vector y,vector z,
                                      Back_inserter& Rotated_points_begin);
            //! \fn Eigen::Quaternion<NT> get_quaternion(NT angle,vector axis)
            //! \brief get quaternions from angle and axis
            Eigen::Quaternion<NT> get_quaternion(NT angle,vector axis);
            //! \fn Matrix33 get_rotation_matrix(NT angle, vector axis)
            //! \brief get rotation matrix from angle and axis
            Matrix33 get_rotation_matrix(NT angle, vector axis);
            //! \fn Eigen::AngleAxis<NT> get_angle_axis(Eigen::Quaternion<NT> q)
            //! \brief get rotation as angle axis
            Eigen::AngleAxis<NT> get_angle_axis(Eigen::Quaternion<NT> q);
            //! \fn Eigen::Quaternion<NT> get_quaternion(NT angle_x, NT angle_y, NT angle_z)
            //! \brief get quaternions from angle and axis
            Eigen::Quaternion<NT> get_quaternion(NT angle_x, NT angle_y, NT angle_z);
            //! \fn Matrix33 get_rotation_matrix(NT angle_x, NT angle_y, NT angle_z)
            //! \brief get rotation matrix from angle and axis
            Matrix33 get_rotation_matrix(NT angle_x, NT angle_y, NT angle_z);
            //! \fn Eigen::AngleAxis<NT> get_angle_axis(NT angle_x, NT angle_y, NT angle_z)
            //! \brief get rotation as angle axis
            Eigen::AngleAxis<NT> get_angle_axis(NT angle_x, NT angle_y, NT angle_z);
            //! \fn Eigen::Quaternion<NT> get_quaternion(NT angle_x, NT angle_y, NT angle_z,vector x,vector y,vector z)
            //! \brief get quaternions from angle and axis
            Eigen::Quaternion<NT> get_quaternion(NT angle_x, NT angle_y, NT angle_z,vector x,vector y,vector z);
            //! \fn Matrix33 get_rotation_matrix(NT angle_x, NT angle_y, NT angle_z,vector x,vector y,vector z)
            //! \brief get rotation matrix from angle and axis
            Matrix33 get_rotation_matrix(NT angle_x, NT angle_y, NT angle_z,vector x,vector y,vector z);
            //! \fn Eigen::AngleAxis<NT> get_angle_axis(NT angle_x, NT angle_y, NT angle_z,vector x,vector y,vector z)
            //! \brief get rotation as angle axis
            Eigen::AngleAxis<NT> get_angle_axis(NT angle_x, NT angle_y, NT angle_z,vector x,vector y,vector z);

            //! @}
        };
        template <class Point_container_iterator,class NT,class Back_inserter>

        Eigen::Quaternion<NT> T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::get_quaternion(NT angle, vector axis)
        {
            return Eigen::AngleAxis<NT>(angle, axis);
        }
        template <class Point_container_iterator,class NT,class Back_inserter>

        Eigen::AngleAxis<NT> T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::get_angle_axis(Eigen::Quaternion<NT> q)
        {
            return Eigen::AngleAxis<NT>(q);
        }
        template <class Point_container_iterator,class NT,class Back_inserter>

        typename T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::Matrix33
       T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::get_rotation_matrix(NT angle, vector axis)
        {
            return Eigen::AngleAxis<NT>(angle, axis);
        }

        template <class Point_container_iterator,class NT,class Back_inserter>

        void T_Rotation_3<Point_container_iterator, NT, Back_inserter>
::operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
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
::operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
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
        ::operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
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
        ::operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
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
        ::operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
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
        ::operator()(const Point_container_iterator& Points_to_rotate_begin,const Point_container_iterator& Points_to_rotate_end,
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
        template <class Point_container_iterator,class NT,class Back_inserter>
        Eigen::Quaternion<NT>
        T_Rotation_3<Point_container_iterator, NT, Back_inserter>::get_quaternion(NT angle_x, NT angle_y, NT angle_z)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, Eigen::Vector3f::UnitX())
              * Eigen::AngleAxisf(angle_y,  Eigen::Vector3f::UnitY())
              * Eigen::AngleAxisf(angle_z, Eigen::Vector3f::UnitZ());
            return Eigen::Quaternion<NT>(R);
        }
        template <class Point_container_iterator,class NT,class Back_inserter>
        typename T_Rotation_3<Point_container_iterator, NT, Back_inserter>::Matrix33
        T_Rotation_3<Point_container_iterator, NT, Back_inserter>::get_rotation_matrix(NT angle_x, NT angle_y, NT angle_z)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, Eigen::Vector3f::UnitX())
              * Eigen::AngleAxisf(angle_y,  Eigen::Vector3f::UnitY())
              * Eigen::AngleAxisf(angle_z, Eigen::Vector3f::UnitZ());
            return R;
        }
        template <class Point_container_iterator,class NT,class Back_inserter>
        Eigen::AngleAxis<NT>
        T_Rotation_3<Point_container_iterator, NT, Back_inserter>::get_angle_axis(NT angle_x, NT angle_y, NT angle_z)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, Eigen::Vector3f::UnitX())
              * Eigen::AngleAxisf(angle_y,  Eigen::Vector3f::UnitY())
              * Eigen::AngleAxisf(angle_z, Eigen::Vector3f::UnitZ());
            return Eigen::AngleAxis<NT>(R);
        }
        template <class Point_container_iterator,class NT,class Back_inserter>
        Eigen::Quaternion<NT>
        T_Rotation_3<Point_container_iterator, NT, Back_inserter>::get_quaternion(NT angle_x, NT angle_y, NT angle_z,vector x,vector y ,vector z)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, x)
              * Eigen::AngleAxisf(angle_y,  y)
              * Eigen::AngleAxisf(angle_z, z);
            return Eigen::Quaternion<NT>(R);
        }
        template <class Point_container_iterator,class NT,class Back_inserter>
        typename T_Rotation_3<Point_container_iterator, NT, Back_inserter>::Matrix33
        T_Rotation_3<Point_container_iterator, NT, Back_inserter>::get_rotation_matrix(NT angle_x, NT angle_y, NT angle_z,vector x,vector y ,vector z)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, x)
              * Eigen::AngleAxisf(angle_y,  y)
              * Eigen::AngleAxisf(angle_z, z);
            return R;
        }
        template <class Point_container_iterator,class NT,class Back_inserter>
        Eigen::AngleAxis<NT>
        T_Rotation_3<Point_container_iterator, NT, Back_inserter>::get_angle_axis(NT angle_x, NT angle_y, NT angle_z,vector x,vector y ,vector z)
        {
            Matrix33 R;
            R = Eigen::AngleAxisf(angle_x, x)
              * Eigen::AngleAxisf(angle_y,  y)
              * Eigen::AngleAxisf(angle_z, z);
            return Eigen::AngleAxis<NT>(R);
        }
  }
}
#endif
