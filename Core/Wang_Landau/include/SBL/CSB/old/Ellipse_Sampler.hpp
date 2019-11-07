#ifndef ELLIPSE_SAMPLER_HPP
#define ELLIPSE_SAMPLER_HPP

#include <algorithm>
#include <iostream>
#include <cmath>
#include <SBL/CSB/Cone_Distribution.hpp>
#include <eigen3/Eigen/Eigen>
#include <SBL/CSB/Fisher-VonMises.hpp>



class Ellipse_Sampler{
public:

    Ellipse_Sampler(){}

    Ellipse_Sampler(std::vector<double> local_min,Eigen::MatrixXd Hess_at_loc_min,std::vector<int> coordinates_to_remove,double energy_at_minimum = 0):
        loc_min(local_min),
        energy_min(energy_at_minimum),
        Hessian(Hess_at_loc_min)
    {
        Hessian = Hessian / 2.;

        dim = local_min.size() - coordinates_to_remove.size();

        //first thing: remove useless coordinates from hessian
        for(int i =0; i < coordinates_to_remove.size();i++){
            removeColumn(Hessian,i);
            removeRow(Hessian,i);
        }

        //then compute eigenvalues/vectors from hessian
        es.compute(Hessian);
        eigenvalues.resize(dim);
        for(int i = 0; i < dim; i++){
            if(es.eigenvalues()[i] < 1)
                eigenvalues[i] = 1;
            else
                eigenvalues[i] = es.eigenvalues()[i];
        }

        std::cout << "The eigenvalues of the Hessian are: " << es.eigenvalues().transpose() << std::endl;

        //compute the coordinates map for coord to remove:
        for(int i =0; i < local_min.size();i++){
            if(std::find(coordinates_to_remove.begin(),coordinates_to_remove.end(),i) == coordinates_to_remove.end())
                coordinates_map.push_back(i);
        }
    }

    Ellipse_Sampler(std::vector<double> local_min,std::vector<double> grad,Eigen::MatrixXd Hess_at_loc_min,std::vector<int> coordinates_to_remove,
                    double energy_at_minimum = 0, double min_eigenvalue = 10):
        loc_min(local_min),
        energy_min(energy_at_minimum),
        Hessian(Hess_at_loc_min)
    {
        Hessian = Hessian / 2.;

        dim = local_min.size() - coordinates_to_remove.size();

        //first thing: remove useless coordinates from hessian
        for(int i =0; i < coordinates_to_remove.size();i++){
            removeColumn(Hessian,i);
            removeRow(Hessian,i);
        }

        //then compute eigenvalues/vectors from hessian
        es.compute(Hessian);
        eigenvalues.resize(dim);
        for(int i = 0; i < dim; i++){
            if(es.eigenvalues()[i] < min_eigenvalue)
                eigenvalues[i] = min_eigenvalue;
            else
                eigenvalues[i] = es.eigenvalues()[i];
        }
        //std::cout << "The eigenvalues of the Hessian are: " << es.eigenvalues().transpose() << std::endl;

        //std::cout << "Test eigvec " << es.eigenvectors().col(0).norm() << std::endl;

        //compute the coordinates map for coord to remove:
        for(int i =0; i < local_min.size();i++){
            if(std::find(coordinates_to_remove.begin(),coordinates_to_remove.end(),i) == coordinates_to_remove.end())
                coordinates_map.push_back(i);
        }

        Eigen::VectorXd grad_(grad.size() - coordinates_to_remove.size());
        for(int i = 0; i < grad_.size(); i++){
            grad_[i] = grad[coordinates_map[i]];
        }

        //E(x) = \sum gi xi + hi xi^2 = \sum hi (xi + gi/hi/2)^2 + ...
        Eigen::VectorXd loc_min_(dim);
        for(int i = 0; i < dim; i++){
            loc_min_[i] = 0;
        }
        for(int i = 0; i < es.eigenvalues().size(); i++){
            double gi = grad_.dot(es.eigenvectors().col(i));
            loc_min_ -= gi/es.eigenvalues()[i]/2. * es.eigenvectors().col(i);
        }

        for(int i = 0; i < dim; i++){
            //std::cout << coordinates_map[i] << " " << loc_min_[i] << std::endl;
            loc_min[coordinates_map[i]] += loc_min_[i];
        }
    }

    void removeRow(Eigen::MatrixXd& matrix, unsigned int rowToRemove)
    {
        unsigned int numRows = matrix.rows()-1;
        unsigned int numCols = matrix.cols();

        if( rowToRemove < numRows )
            matrix.block(rowToRemove,0,numRows-rowToRemove,numCols) = matrix.bottomRows(numRows-rowToRemove);

        matrix.conservativeResize(numRows,numCols);
    }

    void removeColumn(Eigen::MatrixXd& matrix, unsigned int colToRemove)
    {
        unsigned int numRows = matrix.rows();
        unsigned int numCols = matrix.cols()-1;

        if( colToRemove < numCols )
            matrix.block(0,colToRemove,numRows,numCols-colToRemove) = matrix.rightCols(numCols-colToRemove);

        matrix.conservativeResize(numRows,numCols);
    }


    //========================================================================================================================================
    //========================================================================================================================================
    //sampling points in ellipsoid  E(loc_min + h) = h^T Hess h = sum lambda_i h_i^2 = sum k_i^2 < energy_level   with k_i = sqrt(lambda_i) h_i

    template<class Generator>
    void sample_point(std::vector<double>& pt,double energy_level,Generator& rng){
        std::vector<double> h(dim);

        Distribution_Ball_Uniform<std::vector<double>> ball(coordinates_map.size(),std::sqrt(energy_level - energy_min));
        ball(rng,h);
        for(int i = 0; i < dim; i++){
            h[i] /= std::sqrt(eigenvalues[i]);
        }

        Eigen::VectorXd vec(dim);
        for(int i =0; i < dim; i++){
            vec[i] = 0;
        }
        for(int i =0; i < dim; i++){
            vec += h[i] * es.eigenvectors().col(i);
        }

        for(int i = 0; i < pt.size();i++){
            pt[i] = loc_min[i];
        }

        for(int i =0; i < dim; i++){
            pt[coordinates_map[i]] += vec[i];
        }
    }


    //sample a point AT energy level (ie new sampled point energy = energy_level, not <= energy_level)
    template<class Generator>
    void sample_point_in_energy_level(std::vector<double>& pt,double energy_level,Generator& rng){
        std::vector<double> h(dim);

        Distribution_Sphere_Uniform<std::vector<double>> sphere(coordinates_map.size(),std::sqrt(energy_level - energy_min));
        sphere(rng,h);
        for(int i = 0; i < dim; i++){
            h[i] /= std::sqrt(eigenvalues[i]);
        }

        Eigen::VectorXd vec(dim);
        for(int i =0; i < dim; i++){
            vec[i] = 0;
        }
        for(int i =0; i < dim; i++){
            vec += h[i] * es.eigenvectors().col(i);
        }

        for(int i = 0; i < pt.size();i++){
            pt[i] = loc_min[i];
        }

        for(int i =0; i < dim; i++){
            pt[coordinates_map[i]] += vec[i];
        }
    }

    double get_proba_move(const std::vector<double>& initial_pt,const std::vector<double>& new_pt, double energy_level){
        if(is_in_ellipsoid(new_pt,energy_level)){
            return 1./get_vol_ellispoide(energy_level);
        }
        else{
            return 0;
        }
    }


    //TODO: remove allocation
    bool is_in_ellipsoid(const std::vector<double>& pt,double energy_level){

        return get_energy_level(pt) < energy_level;
    }

    double get_vol_ellispoide(double energy_level){
        double V = std::pow(std::sqrt(M_PI * (energy_level-energy_min)),dim) / std::tgamma(dim/2.+1);
        for(int i = 0; i < dim; i++) {
            V /= std::sqrt(eigenvalues[i]);
        }
        return V;
    }

    double get_area_energy_level(double energy_level){
        double A = std::pow(std::sqrt(M_PI),dim) * std::pow(std::sqrt(energy_level-energy_min),dim-1) / std::tgamma(dim/2.+1);
        for(int i = 0; i < dim; i++) {
            A /= std::sqrt(eigenvalues[i]);
        }
        return A;
    }

    double get_energy_level(const std::vector<double>& pt){
        Eigen::VectorXd h(dim);
        for(int i = 0; i < dim; i++){
            h[i] = pt[coordinates_map[i]] - loc_min[coordinates_map[i]];
        }
        double e = energy_min;
        for(int i = 0; i < dim; i++){
            e += std::pow(h.dot(es.eigenvectors().col(i)),2) * eigenvalues[i];
        }

        //double energy_level = h.transpose() * Hessian * h + energy_min;

        return e;
    }

public:
    int dim = -1;
    std::vector<double> loc_min;
    double energy_min;
    Eigen::MatrixXd Hessian;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es;
    std::vector<double> eigenvalues;
    std::vector<int> coordinates_map; //used if we want to skip some coordinates, very usefull for vibational energies where the point 0 do not move
};


//===============================================================================================================================================================
//===============================================================================================================================================================
//===============================================================================================================================================================


double Psi(double x){
    return (1+std::erf(x/std::sqrt(2.)))/2;
}

//truncated norma distribution in [a,\infty]
double proba_truncated_normal(double mean,double sigma,double x,double a){
    double aa = (x - mean)/sigma;
    double psia = Psi((a - mean)/sigma);
    double psib = 1;//Psi((b - mean)/sigma);
    return 1./std::sqrt(2*M_PI) * std::exp(-1./2.*aa*aa) / sigma / (psib - psia);
}

double proba_normal(double mean,double sigma,double x){
    double aa = (x - mean)/sigma;
    return 1./std::sqrt(2*M_PI) * std::exp(-1./2.*aa*aa) / sigma;
}

class Ellipse_Sampler_normal{
public:

    Ellipse_Sampler_normal(){}

    Ellipse_Sampler_normal(std::vector<double> local_min,Eigen::MatrixXd Hess_at_loc_min,std::vector<int> coordinates_to_remove,double energy_at_minimum = 0):
        loc_min(local_min),
        energy_min(energy_at_minimum),
        Hessian(Hess_at_loc_min)
    {
        Hessian = Hessian / 2.;

        dim = local_min.size() - coordinates_to_remove.size();

        //first thing: remove useless coordinates from hessian
        for(int i =0; i < coordinates_to_remove.size();i++){
            removeColumn(Hessian,i);
            removeRow(Hessian,i);
        }

        //then compute eigenvalues/vectors from hessian
        es.compute(Hessian);
        std::cout << "The eigenvalues of the Hessian are: " << es.eigenvalues().transpose() << std::endl;

        //compute the coordinates map for coord to remove:
        for(int i =0; i < local_min.size();i++){
            if(std::find(coordinates_to_remove.begin(),coordinates_to_remove.end(),i) == coordinates_to_remove.end())
                coordinates_map.push_back(i);
        }
    }


    void removeRow(Eigen::MatrixXd& matrix, unsigned int rowToRemove)
    {
        unsigned int numRows = matrix.rows()-1;
        unsigned int numCols = matrix.cols();

        if( rowToRemove < numRows )
            matrix.block(rowToRemove,0,numRows-rowToRemove,numCols) = matrix.bottomRows(numRows-rowToRemove);

        matrix.conservativeResize(numRows,numCols);
    }

    void removeColumn(Eigen::MatrixXd& matrix, unsigned int colToRemove)
    {
        unsigned int numRows = matrix.rows();
        unsigned int numCols = matrix.cols()-1;

        if( colToRemove < numCols )
            matrix.block(0,colToRemove,numRows,numCols-colToRemove) = matrix.rightCols(numCols-colToRemove);

        matrix.conservativeResize(numRows,numCols);
    }


    double get_energy_level(const std::vector<double>& pt){
        Eigen::VectorXd h(dim);
        for(int i = 0; i < dim; i++){
            h[i] = pt[coordinates_map[i]] - loc_min[coordinates_map[i]];
        }
        double energy_level = h.transpose() * Hessian * h + energy_min;

        return energy_level;
    }

    //========================================================================================================================================
    //========================================================================================================================================
    //sampling points in ellipsoid  E(loc_min + h) = h^T Hess h = sum lambda_i h_i^2 = sum k_i^2 < energy_level   with k_i = sqrt(lambda_i) h_i

    template<class Generator>
    void sample_point(std::vector<double>& pt0,std::vector<double>& pt1,double& sigma,Generator& rng){

        //std::cout << sigma << std::endl;
        double energy_level = get_energy_level(pt0);

        double e = energy_level - energy_min;
        std::normal_distribution<double> nd{energy_level,sigma};

        double te = nd(rng);
        while(te < energy_min){
            te = nd(rng);
            //std::cout << te << " ";
        }
        //pt1[0] = te;
        //pt1[1] = 0;
        //return;
        //std::cout << te << std::endl;

        sample_point_in_energy_level(pt1,te,rng);
        //std::cout << std::endl << energy_level << " " << te << " " << get_energy_level(pt1) << std::endl;
    }


    //sample a point AT energy level (ie new sampled point energy = energy_level, not <= energy_level)
    template<class Generator>
    void sample_point_in_energy_level(std::vector<double>& pt,double energy_level,Generator& rng){
        std::vector<double> h(dim);

        Distribution_Sphere_Uniform<std::vector<double>> sphere(coordinates_map.size(),std::sqrt(energy_level - energy_min));
        sphere(rng,h);
        for(int i = 0; i < dim; i++){
            h[i] /= std::sqrt(es.eigenvalues()[i]);
        }

        Eigen::VectorXd vec(dim);
        for(int i =0; i < dim; i++){
            vec[i] = 0;
        }
        for(int i =0; i < dim; i++){
            vec += h[i] * es.eigenvectors().col(i);
        }

        //vec[0] = std::sqrt(energy_level - energy_min);
        //vec[1] = 0;

        for(int i = 0; i < pt.size();i++){
            pt[i] = loc_min[i];
        }

        for(int i =0; i < dim; i++){
            pt[coordinates_map[i]] += vec[i];
        }
    }

    double get_proba_move(const std::vector<double>& initial_pt,const std::vector<double>& new_pt, double sigma){
        double initial_energy = get_energy_level(initial_pt);
        double new_energy = get_energy_level(new_pt);

        double A = get_area_energy_level(new_energy);
        //std::cout << std::abs(initial_energy - new_energy) << "   " << proba_truncated_normal(initial_energy,sigma,new_energy,energy_min) << std::endl;
        return proba_truncated_normal(initial_energy,sigma,new_energy,energy_min) * std::sqrt(new_energy - energy_min) * 2 / A;

    }


    //TODO: remove allocation
    bool is_in_ellipsoid(const std::vector<double>& pt,double energy_level){
        Eigen::VectorXd h(dim);
        for(int i = 0; i < dim; i++){
            h[i] = pt[coordinates_map[i]] - loc_min[coordinates_map[i]];
        }
        double e = h.transpose() * Hessian * h;
        return e < energy_level - energy_min;
    }

    double get_area_energy_level(double energy_level){
        double A = 2*std::pow(std::sqrt(M_PI),dim) * std::pow(energy_level-energy_min,(dim-1.)/2.) / std::tgamma(dim/2.);
        for(int i = 0; i < dim; i++) {
            A /= std::sqrt(es.eigenvalues()[i]);
        }
        return A;
    }


public:
    int dim = -1;
    std::vector<double> loc_min;
    double energy_min;
    Eigen::MatrixXd Hessian;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es;
    std::vector<int> coordinates_map; //used if we want to skip some coordinates, very usefull for vibational energies where the point 0 do not move
};


//===============================================================================================================================================================
//===============================================================================================================================================================
//===============================================================================================================================================================

//shamelessly taken from scipy
template<class Generator>
double vonmises(double mu, double kappa,Generator& rng)
{
    double s;
    double U, V, W, Y, Z;
    double result, mod;
    int neg;

    std::uniform_real_distribution<double> unif(-1.,1.);

    if (kappa < 1e-8){
        return M_PI * (2*unif(rng)-1);
    }
    else{
        /* with double precision rho is zero until 1.4e-8 */
        if (kappa < 1e-5) {
            /*
             * second order taylor expansion around kappa = 0
             * precise until relatively large kappas as second order is 0
             */
            s = (1./kappa + kappa);
        }
        else {
            double r = 1 + std::sqrt(1 + 4*kappa*kappa);
            double rho = (r - std::sqrt(2*r)) / (2*kappa);
            s = (1 + rho*rho)/(2*rho);
        }

        while (1){
            U = unif(rng);
            Z = std::cos(M_PI*U);
            W = (1 + s*Z)/(s + Z);
            Y = kappa * (s - W);
            V = unif(rng);
            if ((Y*(2-Y) - V >= 0) || (std::log(Y/V)+1 - Y >= 0))
            {
                break;
            }
        }

        U = unif(rng);

        result = std::acos(W);
        if (U < 0.5)
        {
            result = -result;
        }
        result += mu;
        neg = (result < 0);
        mod = std::abs(result);
        mod = (std::fmod(mod+M_PI, 2*M_PI)-M_PI);
        if (neg)
        {
            mod *= -1;
        }

        return mod;
    }
}

double vonmises_pdf(double mu, double kappa, double x){
    return std::exp(kappa * std::cos(x - mu)) / (2 * M_PI * std::cyl_bessel_i(0,kappa));
}

//sample in ellipse subspace targetE = ECst + sum eigval[i]/2(x[i] - center[i])^2
//starting point is X0 = 0
template<class Generator>
Eigen::VectorXd sample_internal_ellipse(std::vector<double>& eigVal,Eigen::VectorXd& center,double targetE,double ECst,int tot_dim,double kappa,Generator& rng){

    int dim = eigVal.size();
    //print "dim",dim, eigVal,center,targetE,ECst
    //first find intersection point: targetE = ECst + sum eigval[i]/2(x[i] - center[i])^2  and x = t * center
    //0 = ECst - targetE + sum eigval[i]/2 * (t - 1)^2 * center[i]^2
    //0 = ECst - targetE + (t - 1)^2 * sum eigval[i]/2 * center[i]^2
    //0 = t^2 * sum eigval[i]/2 * center[i]^2 -2t * sum eigval[i]/2 * center[i]^2 + (ECst - targetE + sum eigval[i]/2 * center[i]^2 )
    double a = 0;
    double b = 0;
    double c = ECst - targetE;
    for (int i = 0; i < dim; i++){
        a = a + eigVal[i]/2 * center[i] * center[i];
        b = b - 2 * eigVal[i]/2 * center[i] * center[i];
        c = c + eigVal[i]/2 * center[i] * center[i];
    }
    double delta = b*b - 4*a*c;
    double t = (-b - std::sqrt(delta))/(2*a);

    Eigen::VectorXd X = t * center;
    //std::cout << " proj norm " << X.norm() << " ";
    //return X;
    Eigen::VectorXd p = X - center;

    //now we rescale everything so that it is a circle instead of a ellipsoid
    //NOTE:variable with _ like p_ are in the rescaled space
    Eigen::VectorXd p_ = Eigen::VectorXd::Zero(dim);
    Eigen::VectorXd center_ = Eigen::VectorXd::Zero(dim);
    for (int i = 0; i < dim; i++){
        p_[i] = p[i] * std::sqrt(eigVal[i] / 2);
        center_[i] = center[i] * std::sqrt(eigVal[i] / 2);
    }


    //double kappa = 1./radius;
    Eigen::VectorXd p_renorm = p_/p_.norm();
    Eigen::VectorXd x = p_.norm() * rvMF(p_renorm,kappa,rng);

    for (int i = 0; i < dim; i++){
        x[i] = x[i] / std::sqrt(eigVal[i] / 2);
    }
    x = x + center;
    //std::cout << " x norm " << x.norm() << " " ;
    return x;
}



double get_proba_internal_ellipse(std::vector<double>& eigVal,Eigen::VectorXd& center,double targetE,double ECst,int tot_dim,double kappa,Eigen::VectorXd& pt_){

    int dim = eigVal.size();
    //print "dim",dim, eigVal,center,targetE,ECst
    //first find intersection point: targetE = ECst + sum eigval[i]/2(x[i] - center[i])^2  and x = t * center
    //0 = ECst - targetE + sum eigval[i]/2 * (t - 1)^2 * center[i]^2
    //0 = ECst - targetE + (t - 1)^2 * sum eigval[i]/2 * center[i]^2
    //0 = t^2 * sum eigval[i]/2 * center[i]^2 -2t * sum eigval[i]/2 * center[i]^2 + (ECst - targetE + sum eigval[i]/2 * center[i]^2 )
    double a = 0;
    double b = 0;
    double c = ECst - targetE;
    for (int i = 0; i < dim; i++){
        a = a + eigVal[i]/2 * center[i] * center[i];
        b = b - 2 * eigVal[i]/2 * center[i] * center[i];
        c = c + eigVal[i]/2 * center[i] * center[i];
    }
    double delta = b*b - 4*a*c;
    double t = (-b - std::sqrt(delta))/(2*a);

    Eigen::VectorXd X = t * center;
    //std::cout << " proj norm " << X.norm() << " ";
    Eigen::VectorXd p = X - center;

    //now we rescale everything so that it is a circle instead of a ellipsoid
    //NOTE:variable with _ like p_ are in the rescaled space
    Eigen::VectorXd p_ = Eigen::VectorXd::Zero(dim);
    Eigen::VectorXd center_ = Eigen::VectorXd::Zero(dim);
    for (int i = 0; i < dim; i++){
        p_[i] = p[i] * std::sqrt(eigVal[i] / 2);
        center_[i] = center[i] * std::sqrt(eigVal[i] / 2);
    }


    //double kappa = 1./radius;
    Eigen::VectorXd p_renorm = p_/p_.norm();
    pt_ = pt_ - center;
    for (int i = 0; i < dim; i++){
        pt_[i] = pt_[i] * std::sqrt(eigVal[i] / 2);
    }
    pt_ = pt_/pt_.norm();
    double P_vm = proba_fvm(p_renorm,kappa,pt_);
    double P_sphere = 1/std::pow(p_.norm(),dim-1);
    double P_grad_TargetE = 2 * p_.norm();

    double P_transform = 1;
    for(int i = 0; i < dim; i++){
        P_transform *= std::sqrt(eigVal[i] / 2);
    }

    return P_vm * P_sphere * P_transform * P_grad_TargetE;

}


std::tuple<std::vector<double>,std::vector<Eigen::VectorXd>,std::vector<double>,std::vector<Eigen::VectorXd>> HessDecomp(Eigen::MatrixXd& H,double epsilon = 1000){
    std::vector<double> eigValPos;
    std::vector<double> eigValNeg;
    std::vector<Eigen::VectorXd> eigVecPos;
    std::vector<Eigen::VectorXd> eigVecNeg;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es;
    es.compute(H);
    for(int i =0; i < es.eigenvalues().size(); i++){
        std::cout << es.eigenvalues()[i] << " " ;
        if(es.eigenvalues()[i] > epsilon){
            eigValPos.push_back(es.eigenvalues()[i]);
            eigVecPos.push_back(es.eigenvectors().col(i));
        }
        else{
            eigValNeg.push_back(es.eigenvalues()[i]);
            eigVecNeg.push_back(es.eigenvectors().col(i));
        }
    }
    std::cout << std::endl << std::endl;

    return {eigValPos,eigVecPos,eigValNeg,eigVecNeg};
}


struct HessianDecompositionElement{
    std::vector<double> eigenValues;
    std::vector<Eigen::VectorXd> eigenVectors;
};


std::map<int,HessianDecompositionElement> compute_Hessian_decomposition(Eigen::MatrixXd& H,double range_step = 10000,double epsilon = 100){
    std::map<int,HessianDecompositionElement> decomp;

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es;
    es.compute(H);
    for(int i =0; i < es.eigenvalues().size(); i++){
        //std::cout << es.eigenvalues()[i] << " " ;
        int range = -1;
        if (es.eigenvalues()[i] > epsilon) range = int(std::log(es.eigenvalues()[i])/std::log(range_step));
        //std::cout << range << " ";
        decomp[range].eigenValues.push_back(es.eigenvalues()[i]);
        decomp[range].eigenVectors.push_back(es.eigenvectors().col(i));
    }
    //std::cout << std::endl << std::endl;

    return decomp;
}

template<class Generator>
Eigen::VectorXd samplePoint_local_(Eigen::VectorXd& X0,Eigen::VectorXd& g, HessianDecompositionElement& elem,double e,
                                   double radiusE,double radius,Generator& rng){

    //projecting in the space of positive eigenvalues
    //all variables in projected space are noted _
    Eigen::VectorXd X0_ = Eigen::VectorXd::Zero(elem.eigenValues.size());
    for (int i = 0; i < elem.eigenValues.size();i++)
        X0_[i] = X0.dot(elem.eigenVectors[i]);

    //for now we ignore negative eigenvalues of the hessian and consider them as 0
    Eigen::VectorXd center_ = Eigen::VectorXd::Zero(elem.eigenValues.size());
    for (int i =0; i < elem.eigenVectors.size(); i++)
        center_[i] = - g.dot(elem.eigenVectors[i])/elem.eigenValues[i]; //+ np.dot(X0,eigVecPos[i]);

    double ECst = e;
    for (int i = 0; i < elem.eigenValues.size(); i++)
        ECst = ECst - std::pow(g.dot(elem.eigenVectors[i]),2)/(2 * elem.eigenValues[i]);

    double emin = ECst;

    std::normal_distribution<double> nd{0,radiusE};
    double targetE = e + nd(rng);
    while (targetE < emin)
        targetE = e + nd(rng);

    //std::cout << " TE " << targetE << " ECst " << ECst;

    Eigen::VectorXd h2_ = sample_internal_ellipse(elem.eigenValues,center_,targetE,ECst,X0.size(),radius,rng);
    Eigen::VectorXd h2 = Eigen::VectorXd::Zero(X0.size());
    for (int i = 0; i < elem.eigenValues.size(); i++)
        h2 = h2 + h2_[i] * elem.eigenVectors[i];

    return h2;
}

double get_proba_local_(Eigen::VectorXd& X0,Eigen::VectorXd& pt,Eigen::VectorXd& g,HessianDecompositionElement& elem,double e,double radiusE,double kappa){

    //projecting in the space of positive eigenvalues
    //all variables in projected space are noted _
    /*Eigen::VectorXd X0_ = Eigen::VectorXd::Zero(elem.eigenValues.size());
    for (int i = 0; i < elem.eigenValues.size();i++)
        X0_[i] = X0.dot(elem.eigenVectors[i]);*/

    //for now we ignore negative eigenvalues of the hessian and consider them as 0
    Eigen::VectorXd center_ = Eigen::VectorXd::Zero(elem.eigenValues.size());
    for (int i =0; i < elem.eigenVectors.size(); i++)
        center_[i] = - g.dot(elem.eigenVectors[i])/elem.eigenValues[i]; //+ np.dot(X0,eigVecPos[i]);

    double ECst = e;
    for (int i = 0; i < elem.eigenVectors.size(); i++)
        ECst = ECst - std::pow(g.dot(elem.eigenVectors[i]),2)/(2 * elem.eigenValues[i]);

    Eigen::VectorXd pt_(elem.eigenValues.size());
    for (int i = 0; i < elem.eigenValues.size(); i++)
        pt_[i] = elem.eigenVectors[i].dot(pt - X0);

    double emin = ECst;

    //targetE = ECst + sum eigval[i]/2(x[i] - center[i])^2
    double targetE = ECst;
    for(int i = 0; i < elem.eigenValues.size(); i++)
        targetE += elem.eigenValues[i]/2 * std::pow(pt_[i] - center_[i],2);

    double P_targetE = proba_truncated_normal(e,radiusE,targetE,emin);

    double P2_ = get_proba_internal_ellipse(elem.eigenValues,center_,targetE,ECst,X0.size(),kappa,pt_);

    return P2_ * P_targetE;
}

template<class Generator>
void samplePoint_local(Eigen::VectorXd& X0,Eigen::VectorXd& pt,Eigen::VectorXd& g,Eigen::MatrixXd H,double e,double radiusE,double radius,Generator& rng){

    //auto [eigValPos,eigVecPos,eigValNeg,eigVecNeg] = HessDecomp(H);
    auto decomposition = compute_Hessian_decomposition(H);

    pt = X0;

    std::map<int,double> kappas;
    kappas[0] = 200;
    kappas[1] = 100;
    kappas[2] = 1;
    kappas[3] = 1;
    kappas[4] = 1000;

    for(auto&& elem : decomposition){
        int range = elem.first;
        if(elem.first >= 0){
            //Eigen::VectorXd y = samplePoint_local_(X0,g,elem.second,e,radiusE,kappas[elem.first],rng);
            //std::cout << " range " << range << " norm " << y.norm() << " " << y.norm()/std::sqrt(elem.second.eigenValues.size() )  <<
            //             "   " << elem.second.eigenValues.size() << std::endl;
            /*for (int i = 0; i < elem.second.eigenValues.size();i++){
                std::cout <<  elem.second.eigenValues[i] << " ";
            }
            std::cout << std::endl;*/
            pt += samplePoint_local_(X0,g,elem.second,e,radiusE,kappas[elem.first],rng);
        }
        else{
            double radius_neg = 0.0001;
            std::normal_distribution<double> normal_neg_eigenvalues{0,radius_neg};
            for(int i = 0; i < elem.second.eigenVectors.size(); i++){
                pt += elem.second.eigenVectors[i] * normal_neg_eigenvalues(rng);
                //std::cout << "a " << eigValNeg[i] << " ";
            }
        }
    }

    //projecting in the space of positive eigenvalues
    //all variables in projected space are noted _
    /*Eigen::VectorXd X0_ = Eigen::VectorXd::Zero(eigValPos.size());
    for (int i = 0; i < eigValPos.size();i++)
        X0_[i] = X0.dot(eigVecPos[i]);

    //for now we ignore negative eigenvalues of the hessian and consider them as 0
    Eigen::VectorXd center_ = Eigen::VectorXd::Zero(eigValPos.size());
    for (int i =0; i < eigVecPos.size(); i++)
        center_[i] = - g.dot(eigVecPos[i])/eigValPos[i]; //+ np.dot(X0,eigVecPos[i]);

    double ECst = e;
    for (int i = 0; i < eigValPos.size(); i++)
        ECst = ECst - std::pow(g.dot(eigVecPos[i]),2)/(2 * eigValPos[i]);


    //g_ is the contribution of the gradient for the negative eigevectors
    Eigen::VectorXd gn = Eigen::VectorXd::Zero(X0.size());
    for (int i = 0; i < eigVecNeg.size(); i++)
        gn = gn + g.dot(eigVecNeg[i]) * eigVecNeg[i];


    double normgn = gn.norm();
    Eigen::VectorXd h1 = Eigen::VectorXd::Zero(X0.size());
    /*if (normgn > 0.001){
        //case 1: g_ is non 0
        //first move along g_
        double t = nd(rng)/normgn;
        h1 = t * gn / normgn;

        //energy according to taylor expension:
        double eX1 = e + t * normgn;

        //TODO: move direction orthogonal to g_ whih=ch have 0 curvature

        //OBSOLETE:
        //we must statisfy: targetE - ECst - g_.h >= 0
        //we chose h = t g_ thus  t <= (targetE - ECst)/(g_ . g_)
    }
    else{
        //print "grad norm too small! TODO do smthing" #TODO:do something!
        double XxXxX = 1;
    }*/


    //negative eigenvalues are handled in a very simple way: take a gaussian.
    //TODO: different radius than for other eigenvalues?
   /* double radius_neg = 0.0001;
    std::normal_distribution<double> normal_neg_eigenvalues{0,radius_neg};
    for(int i = 0; i < eigVecNeg.size(); i++){
        h1 += eigVecNeg[i] * normal_neg_eigenvalues(rng);
        //std::cout << "a " << eigValNeg[i] << " ";
    }


    double emin = ECst;

    std::normal_distribution<double> nd{0,radiusE};
    double targetE = e + nd(rng);
    while (targetE < emin)
        targetE = e + nd(rng);

    //std::cout << " TE " << targetE << " ";

    Eigen::VectorXd h2_ = sample_internal_ellipse(eigValPos,center_,targetE,ECst,X0.size(),radius,rng);
    Eigen::VectorXd h2 = Eigen::VectorXd::Zero(X0.size());
    for (int i = 0; i < eigValPos.size(); i++)
        h2 = h2 + h2_[i] * eigVecPos[i];

    pt = X0 + h1 + h2;*/
}

double get_proba_local(Eigen::VectorXd& X0,Eigen::VectorXd& pt,Eigen::VectorXd& g,Eigen::MatrixXd H,double e,double radiusE,double radius){



    auto decomposition = compute_Hessian_decomposition(H);

    std::map<int,double> kappas;
    kappas[0] = 200;
    kappas[1] = 100;
    kappas[2] = 1;
    kappas[3] = 1;
    kappas[4] = 1000;

    double P = 1;

    for(auto&& elem : decomposition){
        int range = elem.first;
        if(elem.first >= 0){
            //Eigen::VectorXd y = samplePoint_local_(X0,g,elem.second,e,radiusE,kappas[elem.first],rng);
            //std::cout << " range " << range << " norm " << y.norm() << " " << y.norm()/std::sqrt(elem.second.eigenValues.size() )  <<
            //             "   " << elem.second.eigenValues.size() << std::endl;
            /*for (int i = 0; i < elem.second.eigenValues.size();i++){
                std::cout <<  elem.second.eigenValues[i] << " ";
            }
            std::cout << std::endl;*/
            //pt += samplePoint_local_(X0,g,elem.second,e,radiusE,kappas[elem.first],rng);
            P = P * get_proba_local_(X0,pt,g,elem.second,e,radiusE,kappas[elem.first]);
            //std::cout << "range " << elem.first << " P " << get_proba_local_(X0,pt,g,elem.second,e,radiusE,kappas[elem.first]) << std::endl;
        }
        else{
            double radius_neg = 0.0001;
            std::normal_distribution<double> normal_neg_eigenvalues{0,radius_neg};
            for(int i = 0; i < elem.second.eigenVectors.size(); i++){
                //pt += elem.second.eigenVectors[i] * normal_neg_eigenvalues(rng);
                double h1 = elem.second.eigenVectors[i].dot(X0 - pt);
                P *= proba_normal(0,radius_neg,h1);
                //std::cout << "a " << eigValNeg[i] << " ";
            }
        }
    }

    return P;

    /*double epsilon = 0.1;

    auto [eigValPos,eigVecPos,eigValNeg,eigVecNeg] = HessDecomp(H);

    //projecting in the space of positive eigenvalues
    //all variables in projected space are noted _
    Eigen::VectorXd X0_ = Eigen::VectorXd::Zero(eigValPos.size());
    for (int i = 0; i < eigValPos.size();i++)
        X0_[i] = X0.dot(eigVecPos[i]);

    //for now we ignore negative eigenvalues of the hessian and consider them as 0
    Eigen::VectorXd center_ = Eigen::VectorXd::Zero(eigValPos.size());
    for (int i =0; i < eigVecPos.size(); i++)
        center_[i] = - g.dot(eigVecPos[i])/eigValPos[i]; //+ np.dot(X0,eigVecPos[i]);

    double ECst = e;
    for (int i = 0; i < eigValPos.size(); i++)
        ECst = ECst - std::pow(g.dot(eigVecPos[i]),2)/(2 * eigValPos[i]);


    //g_ is the contribution of the gradient for the negative eigevectors
    Eigen::VectorXd gn = Eigen::VectorXd::Zero(X0.size());
    for (int i = 0; i < eigVecNeg.size(); i++)
        gn = gn + g.dot(eigVecNeg[i]) * eigVecNeg[i];


    //std::normal_distribution<double> normal_neg_eigenvalues{0,radius};
    double P1 = 1;
    double radius_neg = 0.0001;
    for(int i = 0; i < eigVecNeg.size(); i++){
        double h1 = eigVecNeg[i].dot(X0 - pt);
        P1 *= proba_normal(0,radius_neg,h1);
    }

    Eigen::VectorXd pt_(eigValPos.size());
    for (int i = 0; i < eigValPos.size(); i++)
        pt_[i] = eigVecPos[i].dot(pt - X0);

    double emin = ECst;

    //targetE = ECst + sum eigval[i]/2(x[i] - center[i])^2
    double targetE = ECst;
    for(int i = 0; i < eigValPos.size(); i++)
        targetE += eigValPos[i]/2 * std::pow(pt_[i] - center_[i],2);

    double P_targetE = proba_truncated_normal(e,radiusE,targetE,emin);

    double P2_ = get_proba_internal_ellipse(eigValPos,center_,targetE,ECst,X0.size(),radius,pt_);

    return P2_ * P_targetE * P1;*/
}


class Ellipse_Sampler_Local{
public:

    Ellipse_Sampler_Local(){}

    Ellipse_Sampler_Local(std::vector<double>& x0,Eigen::MatrixXd& Hess,std::vector<double>& grad,double energy,std::vector<int> coordinates_to_remove):
        Hessian(Hess),
        E0(energy)
    {
        //Hessian = Hessian;

        dim = grad.size() - coordinates_to_remove.size();

        //first thing: remove useless coordinates from hessian
        for(int i =0; i < coordinates_to_remove.size();i++){
            removeColumn(Hessian,i);
            removeRow(Hessian,i);
        }

        //compute the coordinates map for coord to remove:
        for(int i =0; i < x0.size();i++){
            if(std::find(coordinates_to_remove.begin(),coordinates_to_remove.end(),i) == coordinates_to_remove.end())
                coordinates_map.push_back(i);
        }

        X0 = Eigen::VectorXd(dim);
        Gradient = Eigen::VectorXd(dim);
        for(int i = 0; i < dim; i++){
            X0[i] = x0[coordinates_map[i]];
            Gradient[i] = grad[coordinates_map[i]];
        }
    }


    void removeRow(Eigen::MatrixXd& matrix, unsigned int rowToRemove)
    {
        unsigned int numRows = matrix.rows()-1;
        unsigned int numCols = matrix.cols();

        if( rowToRemove < numRows )
            matrix.block(rowToRemove,0,numRows-rowToRemove,numCols) = matrix.bottomRows(numRows-rowToRemove);

        matrix.conservativeResize(numRows,numCols);
    }

    void removeColumn(Eigen::MatrixXd& matrix, unsigned int colToRemove)
    {
        unsigned int numRows = matrix.rows();
        unsigned int numCols = matrix.cols()-1;

        if( colToRemove < numCols )
            matrix.block(0,colToRemove,numRows,numCols-colToRemove) = matrix.rightCols(numCols-colToRemove);

        matrix.conservativeResize(numRows,numCols);
    }


    //========================================================================================================================================
    //========================================================================================================================================
    //sampling points in ellipsoid  E(loc_min + h) = h^T Hess h = sum lambda_i h_i^2 = sum k_i^2 < energy_level   with k_i = sqrt(lambda_i) h_i

    template<class Generator>
    void sample_point(std::vector<double>& pt1, double sigma,double sigmaE,Generator& rng){
        Eigen::VectorXd pt(dim);
        samplePoint_local(X0,pt,Gradient,Hessian,E0,sigmaE,sigma,rng);

        for(int i =0; i < dim; i++){
            pt1[coordinates_map[i]] = pt[i];
        }
    }

    double get_proba_move(std::vector<double>& pt1, double sigma, double sigmaE){

        Eigen::VectorXd X1(dim);
        for(int i = 0; i < dim; i++){
            X1[i] = pt1[coordinates_map[i]];
        }

        return get_proba_local(X0,X1,Gradient,Hessian,E0,sigmaE,sigma);
        //samplePoint_local(X0,pt,Gradient,Hessian,E0,sigmaE,sigma,rng);

    }

private:
    int dim;
    Eigen::VectorXd X0;
    double E0;
    Eigen::MatrixXd Hessian;
    Eigen::VectorXd Gradient;
    std::vector<int> coordinates_map;



};




#endif
