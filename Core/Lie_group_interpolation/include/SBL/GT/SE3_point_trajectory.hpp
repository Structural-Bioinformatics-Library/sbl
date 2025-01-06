#pragma once

#include <CGAL/Gmpfr.h>
#include <eigen3/Eigen/Core>
#include <SBL/GT/Trigonometric_interval_kernel.hpp> 

namespace SBL {
  namespace GT {


/**
\sbl_add_package_main_class{Lie_group_interpolation, T_Trajectory,Trajectory of a point undergoing a motion in 3D,
    \details TBA
    \tparam SE3 The class used to represent the group of rigid motions SE3
}
*/

// Class computing the trajectory of a point undergoing a helix motion on SE(3)
template<class SE3>
class T_Trajectory{
public:
    typedef CGAL::Gmpfr                                    NT;
    typedef T_Trajectory<SE3>                              Trajectory;
    typedef Eigen::Matrix<NT, 3, 1>                        Vector3_internal;
    typedef typename SE3::Vector3_input                    Vector3_eigen;
    typedef typename SE3::Matrix3_input                    Matrix3_eigen;

public:
    // Internal types
    // the coefficient of the ball trajectory, see paper
    Vector3_internal           sin_coeff;
    Vector3_internal           cos_coeff;
    Vector3_internal           t_coeff;
    Vector3_internal           constant;
    NT                         theta;

    // empty constructor
    T_Trajectory(){
        sin_coeff = Vector3_eigen::Zero().template cast<NT>();
        cos_coeff = Vector3_eigen::Zero().template cast<NT>();
        t_coeff = Vector3_eigen::Zero().template cast<NT>();
        constant = Vector3_eigen::Zero().template cast<NT>();
        theta = 0;
    }

    // constructor from SE3 representation, frame center and initial position
    T_Trajectory(SE3& se3_rep, Vector3_eigen frame_center, Vector3_eigen initial_position){
        const Matrix3_eigen S = se3_rep.s_matrix();
        const Vector3_eigen U = se3_rep.u_vector();
        const double m_theta = se3_rep.theta();
        const Vector3_eigen point_vector = initial_position - frame_center;
        const double theta2 = m_theta * m_theta, theta3 = theta2 * m_theta;
        const Vector3_eigen Sr = S * point_vector, S2r = S * Sr, Su = S * U, S2u = S * Su;
        const Vector3_eigen _sin_coeff = (1 / m_theta) * Sr - (1 / theta3) * S2u;
        const Vector3_eigen _cos_coeff = (-1 / theta2) * S2r - (1 / theta2) * Su;
        const Vector3_eigen _t_coeff = U + (1 / theta2) * S2u;
        const Vector3_eigen _const_coeff = point_vector + (1 / theta2) * S2r + (1 / theta2) * Su + frame_center;

        sin_coeff = _sin_coeff.template cast<NT>();
        cos_coeff = _cos_coeff.template cast<NT>();
        t_coeff = _t_coeff.template cast<NT>();
        constant = _const_coeff.template cast<NT>();
        theta = static_cast<NT>(m_theta);
    }

    // constructor from sin coefficient, cos coefficient, t coefficient, constant and theta
    T_Trajectory(Vector3_eigen s, Vector3_eigen c, Vector3_eigen t, Vector3_eigen cons, double the){
        sin_coeff = s.template cast<NT>();
        cos_coeff = c.template cast<NT>();
        t_coeff = t.template cast<NT>();
        constant = cons.template cast<NT>();
        theta = static_cast<NT>(the);
    }

    Vector3_eigen sin_coefficient() const { Vector3_eigen ans; for (int i = 0; i<3; i++) ans(i) = sin_coeff(i).to_double(); return ans; }
    Vector3_eigen cos_coefficient() const { Vector3_eigen ans; for (int i = 0; i<3; i++) ans(i) = cos_coeff(i).to_double(); return ans; }
    Vector3_eigen t_coefficient() const { Vector3_eigen ans; for (int i = 0; i<3; i++) ans(i) = t_coeff(i).to_double(); return ans; }
    Vector3_eigen constant_vector() const { Vector3_eigen ans; for (int i = 0; i<3; i++) ans(i) = constant(i).to_double(); return ans; }

    Eigen::Matrix<CGAL::Gmpfr, 3, 1> position_at_time(double t, double dir, double init_pos  = 0.0){
        assert((t * dir + init_pos) <= 1 and (t * dir + init_pos) >= 0);
        CGAL::Gmpfr time = static_cast<CGAL::Gmpfr>(t * dir + init_pos) * theta;
        CGAL::Gmpfr sinTime = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(time);
        CGAL::Gmpfr cosTime = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(time);
        Eigen::Matrix<CGAL::Gmpfr, 3, 1> pos = sin_coeff * sinTime + cos_coeff * cosTime + t_coeff * static_cast<CGAL::Gmpfr>(t) + constant;
        return pos;
    }
    
    Vector3_eigen position(double t, double dir = 1.0, double init_pos = 0.0){
        Vector3_internal pos = position_at_time(t, dir, init_pos);
       // std::cout << t << " " << dir << " " << init_pos << std::endl;
        Vector3_eigen ans; for (int i = 0; i<3; i++) ans(i) = pos(i).to_double(); return ans;
    }

    double intersection_time(Trajectory& other, double init_pos_1, double init_pos_2, double dir_1, double dir_2, double dist_constraint, double time_step = 0.0001, double max_n = 10){
        double n = 1;
        while (n <= max_n && 0 < (init_pos_1 + dir_1 * n * time_step) && 0 < (init_pos_2 + dir_2 * n * time_step) && (init_pos_1 + dir_1 * n * time_step) <= 1 && (init_pos_2 + dir_2 * n * time_step) <= 1){
            Vector3_eigen pos1 = position(n * time_step, dir_1, init_pos_1);
            Vector3_eigen pos2 = other.position(n * time_step, dir_2, init_pos_2);
            if ((pos1 - pos2).norm() < dist_constraint){
                return (n - 1) * time_step; 
            }
            n++;
        }
        return 0;
    }

    bool intersect(Trajectory& other, double i_1, double i_2, double dist_constraint){
        Vector3_eigen pos1 = position(i_1);
        Vector3_eigen pos2 = other.position(i_2);
        if ((pos1 - pos2).norm() < dist_constraint){
            std::cout << "Pos1: " << pos1 << std::endl <<" Pos2: " << pos2 << std::endl <<" Dist: " << (pos1 - pos2).norm() << std::endl;
            std::cout << "Dist Constraint: "<<dist_constraint<<std::endl;
        }
        return ((pos1 - pos2).norm() < dist_constraint);
    }

    std::string equation_string(Trajectory& other, double constraint_distance){
        Vector3_eigen sin = sin_coefficient(); Vector3_eigen othersin = other.sin_coefficient();
        Vector3_eigen cos = cos_coefficient(); Vector3_eigen othercos = other.cos_coefficient();
        Vector3_eigen tthis = t_coefficient(); Vector3_eigen tother = other.t_coefficient();
        Vector3_eigen constthis = constant_vector(); Vector3_eigen constother = other.constant_vector();
        std::string x_coord = "(" + std::to_string(sin[0]) + "* sin(x*" + std::to_string(theta.to_double()) + ") - " + std::to_string(othersin[0]) + "* sin(y*" + std::to_string(other.theta.to_double()) + ") + " + std::to_string(cos[0]) + "* cos(x*" + std::to_string(theta.to_double()) + ") - " + std::to_string(othercos[0]) + "* cos(y*" + std::to_string(other.theta.to_double()) + ") + " + std::to_string(tthis[0]) + "* x - " + std::to_string(tother[0]) + "* y + " + std::to_string(constthis[0]) + " - " + std::to_string(constother[0]) + ")**2";
        std::string y_coord = "(" + std::to_string(sin[1]) + "* sin(x*" + std::to_string(theta.to_double()) + ") - " + std::to_string(othersin[1]) + "* sin(y*" + std::to_string(other.theta.to_double()) + ") + " + std::to_string(cos[1]) + "* cos(x*" + std::to_string(theta.to_double()) + ") - " + std::to_string(othercos[1]) + "* cos(y*" + std::to_string(other.theta.to_double()) + ") + " + std::to_string(tthis[1]) + "* x - " + std::to_string(tother[1]) + "* y + " + std::to_string(constthis[1]) + " - " + std::to_string(constother[1]) + ")**2";
        std::string z_coord = "(" + std::to_string(sin[2]) + "* sin(x*" + std::to_string(theta.to_double()) + ") - " + std::to_string(othersin[2]) + "* sin(y*" + std::to_string(other.theta.to_double()) + ") + " + std::to_string(cos[2]) + "* cos(x*" + std::to_string(theta.to_double()) + ") - " + std::to_string(othercos[2]) + "* cos(y*" + std::to_string(other.theta.to_double()) + ") + " + std::to_string(tthis[2]) + "* x - " + std::to_string(tother[2]) + "* y + " + std::to_string(constthis[2]) + " - " + std::to_string(constother[2]) + ")**2";
        std::string full_eq = x_coord + " + " + y_coord + " + " + z_coord + " - " + std::to_string(constraint_distance) + " == 0";
        return full_eq;
    }

    std::string trajectory_string(){
        std::string sin = "Sin Coeff: " + std::to_string(sin_coefficient()[0]) + ", " + std::to_string(sin_coefficient()[1]) + ", " + std::to_string(sin_coefficient()[2]);
        std::string cos = "Cos Coeff: " + std::to_string(cos_coefficient()[0]) + ", " + std::to_string(cos_coefficient()[1]) + ", " + std::to_string(cos_coefficient()[2]);
        std::string t = "T Coeff: " + std::to_string(t_coefficient()[0]) + ", " + std::to_string(t_coefficient()[1]) + ", " + std::to_string(t_coefficient()[2]);
        std::string cons = "Const Coeff: " + std::to_string(constant_vector()[0]) + ", " + std::to_string(constant_vector()[1]) + ", " + std::to_string(constant_vector()[2]);
        std::string the = "Theta: " + std::to_string(theta.to_double());
        return sin + "\n" + cos + "\n" + t + "\n" + cons + "\n" + the;
    }

    friend std::ostream& operator<<(std::ostream& os, const T_Trajectory& se3) { 
    os << "Sin coefficient" << se3.sin_coefficient().transpose()<<"\n";
    os << "Cosin coefficient" << se3.cos_coefficient().transpose()<<"\n";
    os << "T coefficient" << se3.t_coefficient().transpose()<<"\n";
    os << "Const coefficient" << se3.constant_vector().transpose()<<"\n";

    return os;
  }
};



  }//end namespace CSB
}//end namespace GT

