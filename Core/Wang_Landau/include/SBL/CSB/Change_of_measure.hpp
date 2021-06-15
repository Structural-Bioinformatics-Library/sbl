#ifndef CHANGE_OF_MEASURE_HPP
#define CHANGE_OF_MEASURE_HPP

#include <Eigen/Eigen>
#include <boost/numeric/interval.hpp>

namespace SBL{

namespace GT{

//!
//! \brief change from measure pi to measure mu, see paper
//!

class WL_histo_change_measure
{
public:
  std::pair<Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1>,boost::multiprecision::mpfr_float>
  operator()(const std::vector<boost::multiprecision::mpfr_float>& I_eps,const std::vector<boost::multiprecision::mpfr_float>& theta_pi){

    //create the system matrix to go from blotzman to lebesgue
    Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, Eigen::Dynamic> A(theta_pi.size(),theta_pi.size());
    Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1> b(theta_pi.size());
    for(int i = 0; i < theta_pi.size(); i++){
        for(int j = 0; j < theta_pi.size(); j++){
            if( i == j){
                A(i,j) = (theta_pi[i] / I_eps[j]);
            }
            else{
                A(i,j) = (theta_pi[i] / I_eps[j] + 1./I_eps[i]);
            }
        }
        b(i) = 1./I_eps[i].convert_to<double>();
    }

    auto Ainv = A.inverse();
    boost::multiprecision::mpfr_float cond = A.norm() * (Ainv).norm();

    Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1> theta_mu = A.colPivHouseholderQr().solve(b);

    return {theta_mu,cond};
}

};// class

} // GT
} // SBL
#endif
