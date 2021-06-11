#include <Eigen/Geometry>


namespace SBL
{

  namespace CSB
  {
        template <class Point_container_iterator,class Point,class Vector,class NT>
        class Rigid_motions;
        template <class Point_container_iterator,class Point,class Vector,class NT>
        class Rigid_motions{

            void Axis_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                               Vector Axis_of_rotation, NT angle, Point Center_of_rotation,
                               Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end);

            void Quaternion_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                Point Center_of_rotation, Eigen::Quaternion<NT> q,
                                Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end);

            void Euler_angles_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                      Point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, Vector x,Vector y,Vector z,
                                      Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end);
            Eigen::Quaternion<NT> get_quaternion(NT angle,Vector axis);
        };
        template <class Point_container_iterator,class Point,class Vector,class NT>
        Eigen::Quaternion<NT> Rigid_motions<Point_container_iterator,Point,Vector,NT>::get_quaternion(NT angle,Vector axis)
        {
            return Eigen::AngleAxis<NT>(angle, axis);
        }




        template <class Point_container_iterator,class Point,class Vector,class NT>
        void Rigid_motions<Point_container_iterator,Point,Vector,NT>::Axis_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                                                               Vector Axis_of_rotation,NT angle, Point Center_of_rotation,
                                                                               Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end)
        {

        }

        template <class Point_container_iterator,class Point,class Vector,class NT>
        void Rigid_motions<Point_container_iterator,Point,Vector,NT>::Euler_angles_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                                                                                Point Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, Vector x,Vector y,Vector z,
                                                                                                Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end)
        {

        }

        template <class Point_container_iterator,class Point,class Vector,class NT>
        void Rigid_motions<Point_container_iterator,Point,Vector,NT>::Quaternion_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                                                                                Point Center_of_rotation, Eigen::Quaternion<NT> q,
                                                                                                Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end)
        {

        }

  }
}
