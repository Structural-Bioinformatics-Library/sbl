#ifndef FISHERVONMISES_HPP
#define FISHERVONMISES_HPP

#include <boost/random/beta_distribution.hpp>
#include <random>
#include <eigen3/Eigen/Eigen>
#include <cmath>
#include <numeric>

template<class Generator>
double rW(double kappa, int m, Generator& rng){
    int dim = m-1;
    double b = dim / (std::sqrt(4*kappa*kappa + dim*dim) + 2*kappa);
    double x = (1-b) / (1+b);
    double c = kappa*x + dim*std::log(1-x*x);

    boost::random::beta_distribution<> beta(dim/2.,dim/2.);
    std::uniform_real_distribution<double> unif(0,1);
    double w = 0;
    bool done = false;
    while (!done){
        double z = beta(rng);//sc.stats.beta.rvs(dim/2,dim/2);
        w = (1 - (1+b)*z) / (1 - (1-b)*z);
        double u = unif(rng);//sc.stats.uniform.rvs();
        if (kappa*w + dim*std::log(1-x*w) - c >= std::log(u))
            done = true;
    }

    return w;
}


template<class Generator>
Eigen::VectorXd sample_tangent_unit(Eigen::VectorXd& mu, Generator& rng ){
    int dim = mu.size();

    if (dim == 1){
        std::cout << "error, dimension is 1!!! :( :( " << std::endl; //#TODO: handle this case
        //std::cout << eigVal;
    }

    Eigen::VectorXd v_ = Eigen::VectorXd::Zero(dim);
    Eigen::VectorXd e_ = Eigen::VectorXd::Zero(dim);
    int k = 0;
    for (int i = 0; i < dim; i++){
        // e = e_i = (0,...,0,1,0,...,0)
        e_[i] = 1;
        if (i > 0)
            e_[i-1] = 0;
        v_ = mu/mu.norm() - e_;
        if(v_.norm() > 0.5){
            k = i;
            break;
        }
    }
    //print "B"
    Eigen::MatrixXd R = Eigen::MatrixXd::Zero(dim,dim);
    for (int i = 0; i < dim; i++)
        R(i,i) = 1;

    //R = R - 2 / np.dot(v,v) * np.matmul(v,v.transpose())  doesn't work
    for(int i = 0; i < dim; i++){
        for(int j = 0; j < dim; j ++){
            R(i,j) = R(i,j)  - 2 / v_.dot(v_) * v_[i]*v_[j];
        }
    }

    //now generate direction in tangent space:
    Eigen::VectorXd direction_ = Eigen::VectorXd::Zero(dim);
    std::normal_distribution<double> nd{0,1};
    //std::cout << dim;
    for (int i = 0; i < dim; i++){
        //ignoring column k
        if (i != k)
            direction_ = direction_ + nd(rng) * R.col(i);
    }

    Eigen::VectorXd TVec_ = direction_ / direction_.norm();
    return TVec_;
}

template<class Generator>
Eigen::VectorXd rvMF(Eigen::VectorXd& theta,Generator& rng){
    int dim = theta.size();
    double kappa = theta.norm();
    Eigen::VectorXd mu = theta / kappa;

    Eigen::VectorXd result(dim);
    //for (int sample = 0; i < n; i++){
    double w = rW(kappa, dim,rng);
    //v = np.random.randn(dim);
    //v = v / np.linalg.norm(v);

    Eigen::VectorXd v = sample_tangent_unit(mu,rng);
    //result.append(np.sqrt(1-w**2)*v + w*mu);
    result = std::sqrt(1-w*w)*v + w*mu;
    //}
    return result;
}

template<class Generator>
Eigen::VectorXd rvMF(Eigen::VectorXd& mu, double kappa,Generator& rng){
    int dim = mu.size();
    //double kappa = theta.norm();
    //Eigen::VectorXd mu = theta / kappa;

    Eigen::VectorXd result(dim);
    //for (int sample = 0; i < n; i++){
    double w = rW(kappa, dim,rng);
    //v = np.random.randn(dim);
    //v = v / np.linalg.norm(v);

    Eigen::VectorXd v = sample_tangent_unit(mu,rng);
    //result.append(np.sqrt(1-w**2)*v + w*mu);
    result = std::sqrt(1-w*w)*v + w*mu;
    //}
    return result;
}

double proba_fvm(Eigen::VectorXd& mu, double kappa, Eigen::VectorXd& x){
    double p = mu.size();
    //std::cout << std::cyl_bessel_i(p/2.-1.,kappa) << " " << std::cyl_bessel_i(0,kappa) << std::endl;
    double C = std::pow(kappa,p/2. - 1.) / std::pow(2*M_PI,p/2.) / std::cyl_bessel_i(p/2.-1.,kappa);
    //std::cout << "kappa " << kappa << " pdf " << C *  std::exp(kappa * mu.dot(x)) << " C " << C << std::endl;
    return C * std::exp(kappa * mu.dot(x));

}

#endif
