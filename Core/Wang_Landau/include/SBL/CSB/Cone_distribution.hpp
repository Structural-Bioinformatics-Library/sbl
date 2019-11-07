#ifndef CONE_DISTRIBUTION_HPP
#define CONE_DISTRIBUTION_HPP

#include <functional>
#include <random>

//remove?
#include <iostream>


class Distribution_From_CDF_Inverse {
public:

    Distribution_From_CDF_Inverse() = default;

    Distribution_From_CDF_Inverse(std::function<double(double)> CDF_Inv):
        pCDF_inv(CDF_Inv)
    {}


    template<class Generator>
    double operator()(Generator& rng) {

        std::uniform_real_distribution<double> uni(0, 1);
        return pCDF_inv(uni(rng));
    }

private:
    std::function<double(double)> pCDF_inv;
};


template<class Initial_Distribution>
class Distribution_Rejection {
public:

    Distribution_Rejection() = default;

    Distribution_Rejection(Initial_Distribution initial_generator_, std::function<double(double)> initial_density_, std::function<double(double)> target_density_):
        initial_generator(initial_generator_),
        initial_density(initial_density_),
        target_density(target_density_)
    {}

    template<class Generator>
    double operator()(Generator& rng) {

        double x = initial_generator(rng);

        bool sample_accepted = false;
        std::uniform_real_distribution<double> uni(0, 1);

        while (!sample_accepted) {

            double acceptance_ratio = target_density(x) / initial_density(x);
            if (uni(rng) < acceptance_ratio)
                sample_accepted = true;
            else
                x = initial_generator(rng);
        }

        return x;
    }

private:
    Initial_Distribution initial_generator;
    std::function<double(double)> initial_density;

    std::function<double(double)> target_density;
};


template<class Initial_Distribution>
class Distribution_Composition{
public:

    Distribution_Composition() = default;

    Distribution_Composition(Initial_Distribution dist,std::function<double(double)> fun):
        initial_dist(dist),
        composition(fun)
    {
    }

    template<class Generator>
    double operator() (Generator& gen){
        return composition(initial_dist(gen));
    }

private:
    Initial_Distribution initial_dist;
    std::function<double(double)> composition;
};


double get_sphere_area(double radius,int dim){
    return std::pow(std::sqrt(M_PI) * radius,dim) / std::tgamma((double)dim/2. + 1 );
}

double get_ball_volume(double radius,int dim){
    return std::pow(std::sqrt(M_PI)*radius,dim) / std::tgamma((double)dim/2. + 1 );
}

template<class Vector>
class Distribution_Sphere_Uniform{
public:

    Distribution_Sphere_Uniform(unsigned int dim_, double radius_ = 1) :
        dim(dim_),
        radius(radius_) {}

    template<class Generator>
    void operator()(Generator& rng, Vector& vec) {

        std::normal_distribution<double> normal_dist(0,1);

        double norm = 0;
        for (int i = 0; i < dim; i++) {
            vec[i] = normal_dist(rng);
            norm += vec[i] * vec[i];
        }
        norm = std::sqrt(norm);

        for (int i = 0; i < dim; i++) {
            vec[i] = radius * vec[i]  / norm;
        }
    }

private:
    unsigned int dim;
    double radius;

};

template<class Vector>
class Distribution_Ball_Uniform{
public:

    Distribution_Ball_Uniform(unsigned int dim_, double radius_ = 1) :
        dim(dim_),
        radius(radius_) {}

    template<class Generator>
    void operator()(Generator& rng, Vector& vec) {

        std::normal_distribution<double> normal_dist(0,1);

        double norm = 0;
        for (int i = 0; i < dim; i++) {
            vec[i] = normal_dist(rng);
            norm += vec[i] * vec[i];
        }
        norm = std::sqrt(norm);

        std::uniform_real_distribution<double> unif_01(0, 1);
        double r = radius * std::pow(unif_01(rng), 1./(double)dim);

        for (int i = 0; i < dim; i++) {
            vec[i] = vec[i] * r / norm;
        }
    }

private:
    unsigned int dim;
    double radius;

};

template<class Vector>
class Cone_Distribution {
public:

    Cone_Distribution() = default;

    //note: there is no check for the angle to be smaller than pi/2 here. If you use it with greater than pi/2 angles, expect weird things to happen.
    Cone_Distribution(double angle_,unsigned int dim_):
        dim(dim_),
        angle(angle_)
    {


        compute_cone_proportion(10000000);

        //first define a few constants
        double L = cos(angle);

        //std::cout << "initializing cone. Angle = " << angle << "  L = " << L << std::endl;

        double tan_angle = tan(angle);

        double M = 1./cos(angle_);

        double power = ((double)dim - 1.)/2.;

        double C_ =// std::pow(tan_angle,dim-1) * std::pow(L,dim) / (double)dim
                + M * 2 * ( std::pow(1-L*L,power+1)/(power+1) - std::pow(1-L*L,power+2)/(power+2)  ) ;
        C_ = 1./C_;

        double V1 = std::pow(tan_angle,dim-1) * std::pow(L,dim) / (double)dim *C_;

        //================================================================================
        //define binomial law which choose if we sample in the cone or in the spherical cap
        binomial_V1 = std::bernoulli_distribution(V_cone/(V_cone + V_cap));


        //================================================================================
        //defnie distribution in the cone
        std::function<double(double)> inv_CDF_cone = [L,dim = this->dim](double x){
            return L * std::pow(x,1./(double)dim);
        };

        cone_distribution = Distribution_From_CDF_Inverse(inv_CDF_cone);


        //=================================================================================
        //define distribution for the cap
        //first define auxiliary distribution
        std::function<double(double)> inv_CDF_aux = [L,dim = this->dim](double x){
            return (1 - L*L) * std::pow(x,2./((double)dim+1.));
        };

        Distribution_From_CDF_Inverse aux_dist(inv_CDF_aux);

        //then compose it with a function to get desired starting distribution
        std::function<double(double)> aux_composition = [](double x){
            return sqrt(1-x);
        };

        starting_cap_distribution = Distribution_Composition<Distribution_From_CDF_Inverse>(aux_dist,aux_composition);

        //the previous variable has the following density
        std::function<double(double)> starting_cap_density = [L,dim = this->dim](double x){
            if(x > L && x < 1){
                //double A = 2*dim*x*std::pow(1-x*x,((double)dim - 1)/2.);
                //double B = std::pow(1 - L*L,((double)dim + 1)/2.);
                //return A/B;
                return x*std::pow(1-x*x,((double)dim - 1)/2.)/L;
            }
            else
                return 0.;
        };

        //finally define the target distribution in the cap
        std::function<double(double)> cap_density = [L,tan_angle,dim = this->dim](double x){
            if(x < L)
                return 0.;
            else{
                return std::pow(sqrt(1-x*x),dim-1);
            }
        };

        cap_distribution = Distribution_Rejection<Distribution_Composition<Distribution_From_CDF_Inverse>>(starting_cap_distribution,starting_cap_density,cap_density);

    }

    template<class Generator>
    void operator()(Generator& rng, Vector& vec) {

        //first generate distance to origine and radius
        std::pair<double,double> res = generate_lr(rng);
        double l = res.first;   //for clarity
        double r = res.second;

        Distribution_Ball_Uniform<Vector> ball_gen(dim-1,r);

        ball_gen(rng,vec);
        vec[dim-1] = l;

        //rescaling to 1
        double norm = 0;
        for(int i = 0; i < dim; i++){
            norm += vec[i]*vec[i];
        }
        norm = sqrt(norm);
        //std::cout << "norm connne " << norm << std::endl;
        for(int i = 0; i < dim; i++){
            vec[i] = vec[i]/norm;
        }

        /*double dot = 0;
        for(int i =0; i < dim -1;i++){
            dot += vec[i]*vec[i];
        }
        dot = sqrt(dot);*/
    }

    template<class Generator>
    void operator()(Generator& rng, Vector& vec, Vector& direction) {
        (*this)(rng,vec);
        transform_point(direction,vec);
    }

    void transform_point(Vector& direction,Vector& x){

        /*Eigen::VectorXd e2(dim);
        for(int i = 0; i < dim - 1; i++){
            e2[i] = direction[i];
        }
        e2[dim-1] = 0;*/
        //std::cout << " " << x[0] <<  " " << x[1] << std::endl;

        double norm_direction = 0;
        for(int i =0; i < dim; i++){
            norm_direction+= direction[i]*direction[i];
        }
        norm_direction = sqrt(norm_direction);

        double u1 = x[dim-1];
        double theta = acos(direction[dim-1]/norm_direction);
        //std::cout << "theta " << theta << std::endl;
        double eps2Norm = 0;
        for(int i = 0; i < dim-1; i++){
            eps2Norm += direction[i]*direction[i]/norm_direction/norm_direction;
        }
        eps2Norm = sqrt(eps2Norm);
        //std::cout << "eps norm " << eps2Norm << std::endl;

        double u2 = 0;
        for(int i = 0; i < dim-1; i++){
            u2 += x[i]*direction[i]/eps2Norm/norm_direction;
        }

        //std::cout << "u1 u2 " << u1 << " " << u2 << " " << u1*u1+u2*u2 << std::endl;
        //Vector v;
        //v[dim-1] = 0;
        if(dim > 2){
            for(int i = 0; i < dim-1; i++){
                x[i] = x[i] - u2*direction[i]/eps2Norm/norm_direction;
            }
            x[dim-1] = 0;
        }
        else{
            for(int i = 0; i < dim; i++){
                x[i] = 0;
            }
        }

        double dot = 0;
        for(int i = 0 ; i < dim;i++){
            x[i] += u1 * direction[i]/norm_direction;
            if(i == dim-1){
                x[i] +=  u2 * cos(theta + M_PI/2.);
                dot += direction[i]/norm_direction * cos(theta + M_PI/2.);
            }
            else{
                x[i] += u2 * sin(theta + M_PI/2.) * direction[i]/norm_direction / eps2Norm;
                dot += direction[i]/norm_direction *  sin(theta + M_PI/2.) * direction[i]/norm_direction / eps2Norm;
                //std::cout << "control " << direction[i] / eps2Norm << std::endl;
            }
        }



        /*double norm = 0;
        for(int i = 0; i < dim; i++){
            norm += x[i]*x[i];
        }
        std::cout << "transformed norm " << norm << std::endl;*/
        //std::cout << "dt " << dot << std::endl;
        //std::cout << " " << x[0] <<  " " << x[1] << " " << x[0]*x[0]+x[1]*x[1] <<std::endl;
        ///std::cout << "newangle" << acos(x[1]) - M_PI/4. << std::endl;
    }


    //return the area of the cone divided by the surface of unit sphere
    double get_cone_proportion()const {
        return cone_proportion;
    }

    double get_angle()const {
        return angle;
    }

private:

    template<class Generator>
    std::pair<double,double> generate_lr(Generator& gen){
        if(binomial_V1(gen)){
            //sampling in the cone
            double l = cone_distribution(gen);
            return {l,l * tan(angle)};
        }
        else{
            //sampling in the cap
            double l = cap_distribution(gen);
            return {l,sqrt(1-l*l)};
        }
    }

    void compute_cone_proportion(const unsigned int& iterations = 1000000){

        double C = 1./sqrt(M_PI)*std::tgamma(dim/2.+1.)/std::tgamma((dim-1.)/2.+1.);

        double L = cos(angle);
        //std::cout << " L " << L << " " << angle << std::endl;

        V_cone = std::pow(L,dim)/dim*std::pow(tan(angle),dim-1);


        V_cap = +0.00000;

        double h = (1-L)/(double)iterations;
        //std::cout << " H " << h << " first val " << std::pow(1-L*L,(dim-1.)/2.) <<std::endl;

        for(int i = 0; i < iterations; i++){
            double x = L +i*h;
            V_cap += h*std::pow(1-x*x,(dim-1.)/2.);
            //std::cout << V_cap << " " << x << " " << std::pow(1-x*x,(dim-1.)/2.) <<  "       ";
        }

        //std::cout << V_cap << " " << V_cone << " " << C <<  " " << std::tgamma(dim/2.+1.)/std::tgamma((dim-1.)/2.+1.) <<std::endl;

        cone_proportion = C*(V_cap + V_cone);
    }


    unsigned int dim;
    double angle;

    double cone_proportion;

    double V_cone = 0;
    double V_cap = 0;

    Distribution_Rejection<Distribution_Composition<Distribution_From_CDF_Inverse>> cap_distribution;
    Distribution_Composition<Distribution_From_CDF_Inverse> starting_cap_distribution;

    Distribution_From_CDF_Inverse cone_distribution;

    std::bernoulli_distribution binomial_V1;

};

#endif
