#ifndef CONVEX_ALGOS_H
#define CONVEX_ALGOS_H

#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>

//#include "WL.hpp"
//#include "Spin_systems.hpp"

//#include "NDexample.hpp"
//#include "Darting_example.hpp"
//#include "WL_ref.h"


#include <SBL/CSB/Adaptative_Move_Set.hpp>
#include <SBL/CSB/surface_move_set.hpp>

#include "2Dexample.h"

//#include "WL_density_of_states_updater.hpp"

#include <SBL/CSB/WL_v2.hpp>
#include <SBL/CSB/WL_XML_Serializer.hpp>

//#include "BLN69_example.hpp"

#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/numeric/interval.hpp>

#include <omp.h>


#include <iostream>
#include <fstream>

#include "convex_wl.h"

constexpr double pi() { return std::atan(1)*4; }


double dot(const std::vector<double>& a,const std::vector<double>& b){
    double d = 0;
    for(int i = 0; i < a.size(); i++){
        d += a[i]*b[i];
    }
    return d;
}

template<class Convex>
class Hit_And_Run{

public:
    Hit_And_Run(int dimension):dim(dimension),direction(dimension),rng(std::random_device{}()){}

    void step(Convex& cv, std::vector<double>& pt){
        std::normal_distribution<> gaussian(0,1);

        double norm = 0;
        for(int i = 0; i < direction.size();i++){
            direction[i] = gaussian(rng);
            norm += direction[i]*direction[i];
        }

        norm = sqrt(norm);

        for(int i = 0; i < direction.size();i++){
            direction[i] = direction[i]/norm;
        }

        std::pair<double,double> interval = cv.get_intersection(pt,direction,false);

        std::uniform_real_distribution<double> t_choice(interval.first,interval.second);
        double t = t_choice(rng);

        for(int i = 0; i < dim; i++){
            pt[i] = pt[i] + t * direction[i];
        }

    }

    int dim = 0;
    std::vector<double> direction;
    std::mt19937 rng;

};


template<class Convex>
double find_max_ball(Convex& cv, double proportion){
    int num_steps = 100000;
    std::vector<double> radius_vec(num_steps);

    std::vector<double> pt(cv.get_dimension());
    for(int i = 0; i < pt.size(); i++)
        pt[i] = 0;

    Hit_And_Run<Convex> RW(cv.get_dimension());
    RW.step(cv,pt);

    for(int i = 0; i < num_steps; i++){
        double r = std::sqrt(dot(pt,pt));
        radius_vec[i] = r;
        RW.step(cv,pt);
    }

    std::sort(radius_vec.begin(),radius_vec.end());

    //double proportion = 0.9;
    double index_d = proportion * num_steps;
    int index = index_d;

    double max_radius = radius_vec[index];
    std::cout << "max radius: " << max_radius << std::endl;

    return max_radius;
}

template<class Convex>
std::vector<double> get_spheres(Convex& cv){

    std::vector<double> spheres;

    double rmin = cv.get_min_radius();
    double rmax = cv.get_rmax_sampling();

    //rmin * alpha^k = rmax,  alpha < 2,  k an integer
    //k * log(alpha) = log(rmax/rmin)
    //alpha = exp(log(rmax/rmin) / k)

    double increment = std::pow(2,1./sqrt(cv.get_dimension()));
    std::cout << "increment " << increment << std::endl;
    //char a;
    //std::cin >> a;
    double rnew = rmin;
    int k = -1;
    std::cout << "rmin " << rmin << std::endl;
    while(rnew < rmax){
        //spheres.push_back(rnew);
        std::cout << rnew << " ";
        rnew *= increment;
        k++;
    }
    std::cout << "k: " << k << std::endl;
    increment = std::exp(std::log(rmax/rmin)/(double)k);
    std::cout << "new increment : " << increment << std::endl;

    rnew = rmin;
    for(int i = 0; i <= k; i++){
        spheres.push_back(rnew);
        std::cout << rnew << " ";
        rnew *= increment;
    }

    std::cout << "rmax " << cv.get_rmax_sampling();

    //this is for rounding issues, can happen in high dim!
    cv.set_rmax_sampling(spheres[k]);
    //std::cin >> a;
    return spheres;
}


//=====================================================================================================================================================
//=====================================================================================================================================================
//=====================================================================================================================================================
//=====================================================================================================================================================


template <class Physical_Conformation>
class Convex_Sphere_Move_Set{
public:


    struct Move_params{

        double radius;

        bool use_cone;
        Cone_Distribution<double*> cone_distribution;

        std::pair<double,double> current_bin;
        double current_bin_density;

        bool up;
        std::pair<double,double> bin_up;
        double up_bin_density;
        Cone_Distribution<double*> cone_distribution_up;

        bool down;
        std::pair<double,double> bin_down;
        double down_bin_density;
        Cone_Distribution<double*> cone_distribution_down;

        //==============================================================================
        //this is for stats
        //if no sucess -> hessian approximation wrong -> bin too large
        bool sucess;

        bool interval_up;
        bool interval_down;

        bool try_up;
        bool sucess_up;
        bool try_same;
        bool sucess_same;
        bool try_down;
        bool sucess_down;

        int num_interval;

        double cone_down_metropolis = 0;
        bool cone_down = false;
    };

    class Conformation : public Physical_Conformation{
    public:
        Move_params current_move_params; //required
        Move_params parent_move_params; //required
        double metropolis_correction;
    };


public:

    Convex_Sphere_Move_Set() = default;

    Convex_Sphere_Move_Set(Conformation* conf_):
        rng(std::random_device{}()),
        internal_conf(conf_)
    {}

    void set_dimension(unsigned int dim){
        dimension = dim;
        //internal_pos.resize(dim);
        //direction.resize(dim);
    }

    unsigned int get_dimension(){
        return dimension;
    }


    void compute_metropolis_correction(Conformation* const startingConf, Conformation* const newConformation){
        newConformation->metropolis_correction = 1;//proba_return / proba_last_move;
    }

    void generate_conformation(Conformation* const startingConf, Conformation* const newConformation){

        //double radius = startingConf->current_bin_size * 2;
        double radius = 1;

        Distribution_Ball_Uniform<std::vector<double> > ball_dist(dimension,radius);

        ball_dist(rng,newConformation->get_data());

        for(int i = 0; i < dimension; i++){
            newConformation->get_data()[i] += startingConf->get_data()[i];
        }
        newConformation->compute_energy();
    }


    double get_proba_cone(){
        return 0;
    }

    double proba_last_move = 0;
    double dist_last_move = 0;

    double proba_sphere = 0.2;
    double proba_cone = 1 - proba_sphere;

    bool used_cone = false;//internal state for stats

    double proba_exploration = 0.1;


    Conformation* internal_conf;
    std::vector<double> internal_pos;

    std::vector<double> direction;

    bool adaptative = false;

private:
    unsigned int dimension = 0;
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

};



template <class Convex>
class Convex_Physical_System_Ball{
public:

    class Physical_Conformation{

    private:
        std::vector<double> data;

    public:
        double energy;
        double rmin = -1;
        double rmax = -1;
        double current_bin_size;

    public:
        double get_energy() const {return energy;}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}


        void compute_energy(){

            double ratio = 2;

            //(r2/r1)^dim = 2

            double r = 0;
            for(int i =0 ; i < data.size();i++){
                r += data[i]*data[i];
            }
            r = sqrt(r);

            if(r < rmin){
                energy = 0;
                current_bin_size = rmin;
                return;
            }

            /*if(r > rmax){
                energy = -1;//not supposed to happen!
                std::cout << "BUG energy";
                return;
            }*/

            //double h = (rmax-rmin)/num_balls;
            /*for(int i = 0; i < num_balls; i++){
                if(r > rmin + h*i && r < rmin + h*(i+1)){
                    energy = i+1;
                    return;
                }
            }*/

            double rold = rmin;
            double increment = std::pow(2,1./data.size());
            //double increment = 1;
            double rnew = rmin * increment;

            double eps = 0.0001;
            int i = 1;
            while(true){
                if(r > rold && r < rnew){
                    energy = i;
                    current_bin_size = rnew - rold;
                    return;
                }
                i++;
                rold = rnew;
                rnew *= increment;
            }
        }

        //int num_balls = 30;
    };

    typedef Convex_Sphere_Move_Set<Physical_Conformation> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        Convex convex;
        unsigned int dimension;
        double radius; //used for exploration maybe? TODO check this!
        double proba_exploration = 0.1;
        double proba_cone = 0.1;
        bool adaptative = false;
    };

public:

    Convex_Physical_System_Ball() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Convex_Physical_System_Ball(Initial_Parameters parameters):
        move_set(&move_set_internal_conf),dimension(parameters.dimension)
    {
        move_set.set_dimension(parameters.dimension);
        //move_set.set_proba_exploration(parameters.proba_exploration);
        //move_set.set_adaptativity(parameters.adaptative);
        //move_set.set_proba_cone(parameters.proba_cone);
        //get_starting_sample(&move_set_internal_conf);
    }

    bool check_boundary_condition_fast(const Conformation* const pt){
        return convex.is_inside(pt->get_data());
    }

    //!
    //! \brief check_boundary_condition_slow we do nothing more than with fast as the boundary condition is trivial here
    //! \param pt
    //! \return
    //!
    bool check_boundary_condition_slow(const Conformation* const pt){
        return true;
    }

    void get_starting_sample(Conformation* conf){
        conf->get_data().resize(dimension,0);
        conf->rmin = convex.get_min_radius();
        conf->rmax = convex.get_max_radius();
    }

    Move_Set& get_move_set(){
        return move_set;
    }

    //used to restore intrnal states of move sets to get thparameters.radiuse same sequence of points generated
    void set_move_set(const Move_Set& move_set_){
        move_set = move_set_;
    }

    int get_dimension(){
        return dimension;
    }

public:
    Conformation move_set_internal_conf;

    Move_Set move_set;
    Convex convex;

    int dimension;
};




//===========================================================================================================================================================
//===========================================================================================================================================================
//===========================================================================================================================================================
//===========================================================================================================================================================
//===========================================================================================================================================================
//===========================================================================================================================================================


std::tuple<bool,double,double> intersection_sphere_line(std::vector<double> const& origin,std::vector<double> const& direction,double radius){
    // ||pt + t*dir||^2 = radius^2
    // t^2||dir||^2 + 2*t*<pt,dir> - radius^2 + ||pt||^2 =0
    // <pt,pt> + t^2*<dir,dir> + 2*t*<pt,dir> - radius^2 = 0

    double normpt = dot(origin,origin);
    double normdir = 1;
    double dotprod = dot(direction,origin);

    double a = 1;normdir;
    double b = 2*dotprod;
    double c = normpt - radius*radius;
    double delta = b*b - 4*a*c;

    if(delta > 0){
        double t1 = (-b - std::sqrt(delta))/(2.*a);
        double t2 = (-b + std::sqrt(delta))/(2.*a);

        return {true,t1,t2};
    }
    else{
        return {false,0,0};
    }

}

template <class Physical_Conformation,class Convex>
class Convex_Hit_And_Run_Move_Set{
public:


    struct Move_params{

        double radius;

        bool use_cone;
        Cone_Distribution<double*> cone_distribution;

        std::pair<double,double> current_bin;
        double current_bin_density;

        bool up;
        std::pair<double,double> bin_up;
        double up_bin_density;
        Cone_Distribution<double*> cone_distribution_up;

        bool down;
        std::pair<double,double> bin_down;
        double down_bin_density;
        Cone_Distribution<double*> cone_distribution_down;

        //std::vector<bool> bins_use_cone;
        //std::vector<Cone_Distribution<double*>> bins_cones; //we need the cone of every bin for this implementation

        //==============================================================================
        //this is for stats
        //if no sucess -> hessian approximation wrong -> bin too large
        bool sucess;

        bool interval_up;
        bool interval_down;

        bool try_up;
        bool sucess_up;
        bool try_same;
        bool sucess_same;
        bool try_down;
        bool sucess_down;

        int num_interval;

        double cone_down_metropolis = 0;
        bool cone_down = false;


        /*struct Trial_Data{
            double energy;
            double metropolis_correction;
            double angle_with_direction;
            int bin_index;
            bool accepted;
        };*/

        std::vector<std::tuple<double,double,double,int,bool>> trials;
    };

    class Conformation : public Physical_Conformation{
    public:
        Move_params current_move_params; //required
        Move_params parent_move_params; //required
        double metropolis_correction;
    };


public:

    Convex_Hit_And_Run_Move_Set() = default;

    Convex_Hit_And_Run_Move_Set(Conformation* conf_,std::vector<double> spheres_radius,Convex cv):
        rng(std::random_device{}()),
        internal_conf(conf_),
        spheres(spheres_radius),
        convex(cv)
    {
    }

    void set_dimension(unsigned int dim){
        dimension = dim;
        //internal_pos.resize(dim);
        direction.resize(dim);
        Distribution_Sphere_Uniform<std::vector<double> > sphere_dist(dimension,1);
        sphere_dist(rng,direction);
    }

    unsigned int get_dimension(){
        return dimension;
    }


    //TODO:edge case with only one value?
    std::tuple<bool,double,double> get_intersection_sphere(Conformation* const startingConf,double radius){
        // ||pt + t*dir||^2 = radius^2
        // t^2||dir||^2 + 2*t*<pt,dir> - radius^2 + ||pt||^2 =0
        // <pt,pt> + t^2*<dir,dir> + 2*t*<pt,dir> - radius^2 = 0

        /*double normpt = dot(startingConf->get_data(),startingConf->get_data());
        double normdir = 1;
        double dotprod = dot(direction,startingConf->get_data());

        double a = 1;normdir;
        double b = 2*dotprod;
        double c = normpt - radius*radius;
        double delta = b*b - 4*a*c;

        if(delta > 0){
            double t1 = (-b - std::sqrt(delta))/(2.*a);
            double t2 = (-b + std::sqrt(delta))/(2.*a);

            return {true,t1,t2};
        }
        else{
            return {false,0,0};
        }*/

        return intersection_sphere_line(startingConf->get_data(),direction,radius);

    }

    void generate_direction_sphere(){

        //TODO:use sphere distribution from Cone_Stribution.hpp
        std::normal_distribution<> gaussian(0,1);

        double norm = 0;
        for(int i = 0; i < direction.size();i++){
            direction[i] = gaussian(rng);
            norm += direction[i]*direction[i];
        }

        norm = sqrt(norm);

        for(int i = 0; i < direction.size();i++){
            direction[i] = direction[i]/norm;
        }

    }

    void generate_direction_cone(Cone_Distribution<double*>& cone,Conformation* const conf){
        double* direction_ = (double*)direction.data();
        double* pt = (double*)conf->get_data().data();

        //this generate in the half cone, so with proba one half take -direction
        cone(rng,direction_,pt);
        std::bernoulli_distribution bernoulli(0.5);
        if(bernoulli(rng)){
            for(int i = 0; i < direction.size();i++){
                direction[i] = -direction[i];
            }
        }
    }

    void generate_direction(Conformation* const conf){
        bool use_cone = conf->current_move_params.use_cone;
        used_cone = false;
        if(use_cone){
            std::discrete_distribution<> d({proba_cone,proba_sphere});
            int sphere = d(rng);
            if(sphere){
                generate_direction_sphere();
            }
            else{
                generate_direction_cone(conf->current_move_params.cone_distribution,conf);
            }
        }
        else{
            generate_direction_sphere();
        }
    }

    double get_angle_with_direction(const std::vector<double>& vec){
        double dot_vec_direction = 0;
        double vec_norm = 0;
        for(int i = 0; i < direction.size();i++){
            dot_vec_direction += direction[i] * vec[i];
            vec_norm += vec[i]*vec[i];
        }
        vec_norm = sqrt(vec_norm);
        double angle = std::acos(dot_vec_direction/vec_norm);
        return angle;
    }

    bool is_direction_in_cone(double& cone_angle,double& angle){
        if(angle < cone_angle || angle > M_PI - cone_angle){
            return true;
        }
        else{
            return false;
        }
    }

    bool is_direction_in_cone(const std::vector<double>& cone_dir,double cone_angle){
        double angle = get_angle_with_direction(cone_dir);
        return is_direction_in_cone(cone_angle,angle);
    }


    double get_proba_of_direction(bool use_cone,bool is_in_cone,double cone_proportion){
        if(use_cone){
            //bool is_in_cone = is_direction_in_cone(conf->get_data(),conf->current_move_params.cone_distribution.get_angle());
            double cone_ratio = 2*cone_proportion;
            double proba = is_in_cone*proba_cone/cone_ratio;
            return 2*(is_in_cone*proba_cone/cone_ratio + proba_sphere);
        }
        else{
            return 2; //return 2 because dir or -dir gives the same results
        }
    }

    //this is not renormalized by the area of the sphere
    double get_proba_of_direction(Conformation* const conf){
        bool is_in_cone = false;
        if(conf->current_move_params.use_cone)
            is_in_cone = is_direction_in_cone(conf->get_data(),conf->current_move_params.cone_distribution.get_angle());
        return get_proba_of_direction(conf->current_move_params.use_cone,is_in_cone,conf->current_move_params.cone_distribution.get_cone_proportion());
    }


    std::vector<double> generate_intervals(Conformation* const conf){
        std::pair<double,double> tcv = convex.get_intersection(conf->get_data(),direction);

        double len = std::abs(tcv.first - tcv.second);

        std::vector<double> intervals;
        intervals.push_back(tcv.first);
        intervals.push_back(tcv.second);

        int current_sphere = conf->get_energy() + 0.5; //0.5 is for rounding down
        interval_down_exists = false;
        interval_up_exists = false;

        for(int i = 0; i < spheres.size(); i++){
            std::tuple<bool,double,double> t = get_intersection_sphere(conf,spheres[i]);
            if(std::get<0>(t)){

                if(std::get<1>(t) > tcv.first && std::get<1>(t) < tcv.second){
                    intervals.push_back(std::get<1>(t));
                    if(i < current_sphere) interval_down_exists = true;
                    if(i > current_sphere) interval_up_exists = true;
                }
                if(std::get<2>(t) > tcv.first && std::get<2>(t) < tcv.second){
                    intervals.push_back(std::get<2>(t));
                    if(i < current_sphere) interval_down_exists = true;
                    if(i > current_sphere) interval_up_exists = true;
                }
            }
        }
        std::sort(intervals.begin(),intervals.end());

        std::vector<double> debug = intervals;
        for(int i = 0; i < debug.size();i++){
            debug[i] -= intervals[0];
        }
        return intervals;
    }


    void compute_metropolis_correction(Conformation* const startingConf, Conformation* const newConformation){
        newConformation->metropolis_correction = metropolis_correction * get_proba_of_direction(newConformation);//proba_return / proba_last_move;
    }


    void compute_additional_metropolis_correction(Conformation* const conf, std::tuple<double,double,double,int,bool>& trial,
                                                    bool use_cone, double cone_angle, double cone_proportion){
        double angle = std::get<2>(trial);
        double correction = std::get<1>(trial);
        bool is_in_cone = is_direction_in_cone(cone_angle,angle);
        correction = correction * get_proba_of_direction(use_cone,is_in_cone,cone_proportion);
        std::get<1>(trial) = correction;
    }


    void generate_additional_trials(Conformation* const startingConf, Conformation* const newConformation,std::vector<double>& intervals){

        std::uniform_int_distribution<int> interval_choice(0,intervals.size()-2);
        for(int i =0; i < spheres.size(); i++){

            int interval_index = interval_choice(rng);
            std::pair<double,double> interval = {intervals[interval_index],intervals[interval_index+1]};

            std::uniform_real_distribution<double> t_choice(interval.first,interval.second);
            double t = t_choice(rng);

            for(int i = 0; i < dimension; i++){
                internal_conf->get_data()[i] = startingConf->get_data()[i] + t * direction[i];
            }
            internal_conf->compute_energy();
            double energy = internal_conf->get_energy();

            double proba_last_move_additional = 1. / std::abs(interval.second - interval.first);
            double proba_return_additional = 0;

            for(int i = 0; i < intervals.size() - 1; i++){
                if(intervals[i] < 0 && intervals[i+1] > 0){
                    proba_return_additional = 1. / std::abs(intervals[i+1] - intervals[i]);
                }
            }
            double metropolis_correction_additional =  proba_return_additional / (proba_last_move_additional * get_proba_of_direction(startingConf));
            double angle = get_angle_with_direction(internal_conf->get_data());
            newConformation->current_move_params.trials[i] = {energy,metropolis_correction_additional,angle,-1,false};

        }
    }

    void generate_conformation(Conformation* const startingConf, Conformation* const newConformation){

        //double radius = startingConf->current_bin_size * 2;
        //double radius = 1;

        //Distribution_Sphere_Uniform<std::vector<double> > sphere_dist(dimension,1);

        //sphere_dist(rng,direction);

        generate_direction(startingConf);

        std::vector<double> intervals = generate_intervals(startingConf);
        std::uniform_int_distribution<int> interval_choice(0,intervals.size()-2);
        int interval_index = interval_choice(rng);
        std::pair<double,double> interval = {intervals[interval_index],intervals[interval_index+1]};

        std::uniform_real_distribution<double> t_choice(interval.first,interval.second);
        double t = t_choice(rng);

        for(int i = 0; i < dimension; i++){
            newConformation->get_data()[i] = startingConf->get_data()[i] + t * direction[i];
        }
        newConformation->compute_energy();

        proba_last_move = 1. / std::abs(interval.second - interval.first);
        double proba_return = 0;

        for(int i = 0; i < intervals.size() - 1; i++){
            if(intervals[i] < 0 && intervals[i+1] > 0){
                proba_return = 1. / std::abs(intervals[i+1] - intervals[i]);
            }
        }
        metropolis_correction =  proba_return / (proba_last_move * get_proba_of_direction(startingConf));
        newConformation->current_move_params.interval_down = interval_down_exists;
        newConformation->current_move_params.interval_up = interval_up_exists;

        generate_additional_trials(startingConf,newConformation,intervals);
    }



    double get_proba_cone(){
        return proba_cone;
    }

    void set_proba_cone(double proba){
        proba_cone = proba;
        proba_sphere = 1 - proba;
    }

    double proba_last_move = 0;
    double dist_last_move = 0;
    double metropolis_correction = 0;

    double proba_sphere = 0.5;
    double proba_cone = 1 - proba_sphere;

    bool used_cone = false;//internal state for stats

    double proba_exploration = 0.1;


    bool interval_up_exists = false;
    bool interval_down_exists = false;

    std::vector<double> spheres;
    Convex convex;

    Conformation* internal_conf;
    std::vector<double> internal_pos;

    std::vector<double> direction;

    bool adaptative = false;

private:
    unsigned int dimension = 0;
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

};


//===========================================================================================================================================================
//===========================================================================================================================================================

template <class Convex>
class Convex_Physical_System_HAR{
public:

    class Physical_Conformation{

    private:
        std::vector<double> data;

    public:
        double energy;
        double rmin = -1;
        double rmax = -1;
        double current_bin_size;
        std::vector<double> spheres;

    public:
        double get_energy() const {return energy;}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}


        void compute_energy(){

            double ratio = 2;

            //(r2/r1)^dim = 2

            double r = 0;
            for(int i =0 ; i < data.size();i++){
                r += data[i]*data[i];
            }
            r = sqrt(r);

            energy = 0;
            for(int i = 0; i < spheres.size(); i++){
                //std::cout << spheres[i] << " ";
                if(r < spheres[i]) {energy = i;return;}
            }
            std::cout << "BUG " << r;
            energy = -1;
        }


        //int num_balls = 30;
    };

    typedef Convex_Hit_And_Run_Move_Set<Physical_Conformation,Convex> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        Convex convex;
        unsigned int dimension;
        double radius; //used for exploration maybe? TODO check this!
        double proba_exploration = 0.1;
        double proba_cone = 0.1;
        bool adaptative = false;
    };

public:

    Convex_Physical_System_HAR() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Convex_Physical_System_HAR(Initial_Parameters parameters):
        spheres(get_spheres(parameters.convex)),
        move_set(&move_set_internal_conf,spheres,parameters.convex),
        dimension(parameters.dimension),convex(parameters.convex)
    {
        move_set.set_dimension(parameters.dimension);
        //move_set.set_proba_exploration(parameters.proba_exploration);
        //move_set.set_adaptativity(parameters.adaptative);
        move_set.set_proba_cone(parameters.proba_cone);
        get_starting_sample(&move_set_internal_conf);
    }

    bool check_boundary_condition_fast(const Conformation* const pt){
        return true; //we assume everything works well here...
        //return convex.is_inside(pt->get_data());
    }

    //!
    //! \brief check_boundary_condition_slow we do nothing more than with fast as the boundary condition is trivial here
    //! \param pt
    //! \return
    //!
    bool check_boundary_condition_slow(const Conformation* const pt){
        return true;
    }

    void get_starting_sample(Conformation* conf){
        conf->get_data().resize(dimension,0);
        conf->rmin = convex.get_min_radius();
        conf->rmax = convex.get_max_radius();
        conf->spheres = spheres;
        conf->current_move_params.trials.resize(spheres.size());
    }

    Move_Set& get_move_set(){
        return move_set;
    }

    //used to restore intrnal states of move sets to get thparameters.radiuse same sequence of points generated
    void set_move_set(const Move_Set& move_set_){
        move_set = move_set_;
    }

    int get_dimension(){
        return dimension;
    }

public:
    std::vector<double> spheres;
    Conformation move_set_internal_conf;

    Move_Set move_set;
    Convex convex;

    int dimension;
};



//========================================================================================================================================
//========================================================================================================================================
//========================================================================================================================================
//========================================================================================================================================
//========================================================================================================================================



double compute_volume(auto& snap, double min_radius,int dim){

    double min_sphere_vol = std::pow(pi(),dim/2.) / std::tgamma(dim/2.+1.) * std::pow(min_radius,dim);
    std::cout << "min sphere :" << min_sphere_vol << " " << min_radius << std::endl;

    boost::multiprecision::mpfr_float max = 0;
    std::vector<boost::multiprecision::mpfr_float> log_theta(snap.ds_snapshot.bin_properties.size());
    for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
        log_theta[i] = boost::multiprecision::mpfr_float(snap.ds_snapshot.bin_properties[i].density);
    }

    //rescaling so that we don't get infinity
    for (int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
        if(max < log_theta[i]) max = log_theta[i];
    }

    boost::multiprecision::mpfr_float tot = 0;
    for (int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
        tot = tot + boost::multiprecision::exp(log_theta[i] - max);
    }

    std::vector<boost::multiprecision::mpfr_float> estimated(log_theta.size());
    boost::multiprecision::mpfr_float error = 0;
    for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
        estimated[i] = boost::multiprecision::exp(log_theta[i] - max) / tot;
        std::cout << estimated[i] << " ";
    }

    //rescaling * estimated[0] = min_sphere_vol
    auto rescaling = min_sphere_vol / estimated[0];
    double vol = 0;
    for(int i = 0; i < estimated.size(); i++){
        vol += estimated[i].convert_to<double>() * rescaling.convert_to<double>();
    }
    return vol;
}

#endif // CONVEX_ALGOS_H
