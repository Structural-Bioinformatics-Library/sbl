#include <SBL/GT/Rotation_3.hpp>
#include <math.h>
#include <vector>
#include <iostream>

int main(int argc, char *argv[])
{
    std::vector<Eigen::Matrix<float,3,1>> points(10);
    std::vector<Eigen::Matrix<float,3,1>> rotated_points;
    rotated_points.reserve(10);
    for(unsigned i=0;i<points.size();i++)
    {
        points[i][0]=static_cast <float> (rand()) / static_cast <float> (RAND_MAX);
        points[i][1]=static_cast <float> (rand()) / static_cast <float> (RAND_MAX);
        points[i][2]=static_cast <float> (rand()) / static_cast <float> (RAND_MAX);
    }
    typedef SBL::GT::T_Rotation_3<std::vector<Eigen::Matrix<float,3,1>>::iterator,float,std::back_insert_iterator< std::vector<Eigen::Matrix<float,3,1>>>> rot;
    std::back_insert_iterator< std::vector<Eigen::Matrix<float,3,1>>> back (rotated_points);
    rot::Euler_angles_rotation(points.begin(),points.end(),M_PI/2,M_PI/2,M_PI/2,back);
    for(unsigned i=0;i<points.size();i++)
    std::cout << "original:" <<std::endl <<points[i][0] << " " << points[i][1] << " "  << points[i][2] << " "  << std::endl
              << "rotated:" <<std::endl << rotated_points[i][0] << " " << rotated_points[i][1] << " " << rotated_points[i][2]  <<std::endl;

 return 0;
}
