#ifndef HESSIAN_MOVE_SET_HPP
#define HESSIAN_MOVE_SET_HPP

#include <algorithm>

#include <SBL/CSB/Cone_Distribution.hpp>
#include <eigen3/Eigen/Eigen>
#include <SBL/CSB/Ellipse_Sampler.hpp>




//Physical conformation needs a function get_grad, compute_energy and get_energy and a member data
//TODO: get_hess?
template <class Physical_Conformation>
class Hessian_Move_Set2{
public:

    typedef typename Physical_Conformation::Data_Type Data_Type;
    typedef typename Physical_Conformation::Float_Type Float_Type;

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

    Hessian_Move_Set2() = default;

    Hessian_Move_Set2(Conformation* conf_,Eigen::MatrixXd Hessian,std::vector<double> local_minimum,double local_minimum_energy,std::vector<int> coordinates_to_remove):
        rng(std::random_device{}()),
        internal_conf(conf_)
    {
        coord_to_remove = coordinates_to_remove;
        ellipse = Ellipse_Sampler_normal(local_minimum,Hessian,coord_to_remove,local_minimum_energy);
    }

    void set_dimension(unsigned int dim){
        dimension = dim;
        internal_pos.resize(dim);
        direction.resize(dim);
    }

    unsigned int get_dimension(){
        return dimension;
    }

    std::pair<double,double> get_Taylor(const Conformation* const startingConf){

        double derivative = 0;

        //very small step to estimate hessian matrix
        double epsilon = 0.00000001;
        for (int i = 0; i < dimension; i++){
            internal_conf->get_data()[i] = startingConf->get_data()[i] + epsilon * direction[i];
            derivative += startingConf->get_grad()[i] * direction[i];
        }

        //std::array<double,2> newGrad = fun.get_grad(internal_pos);
        internal_conf->compute_energy();
        double derivative2 = 0;
        for (int i = 0; i < dimension; i++){
            derivative2 += internal_conf->get_grad()[i] * direction[i];
        }

        double hessianFactor = (derivative2 - derivative) / epsilon;
        return {derivative,hessianFactor};
    }


    std::tuple<double,double,bool> getIntersection(double e0,double d1,double d2,double e){
        //e(h) = e(x_0 + h*direction) = e_0 + d1*h + d2/2*h^2 + O(h^2)
        //e(h) = e
        //d2/2*h^2 + d1*h + e_0 - e = 0

        //special case for linear functions. TODO: change this to epsilon??
        if(d2 == 0){
            double h1 = (e - e0)/d1;
            return {h1,h1,true};
        }

        double delta = d1*d1 - 2 * d2 * (e0 - e);
        if(delta > 0){
            double h1 = (-d1 - sqrt(delta)) / (d2);
            double h2 = (-d1 + sqrt(delta)) / (d2);

            if(std::abs(h1) < std::abs(h2))
                return {h1,h2,true};
            else
                return {h2,h1,true};
        }
        else{
            //no solution!
            return {0,0,false};
        }

    }

    void generate_direction_sphere(){

        //TODO:use sphere distribution from Cone_Stribution.hpp
        std::normal_distribution<> gaussian(0,1);

        double norm = 0;
        for(int i = 0; i < direction.size();i++){
            if(std::find(coord_to_remove.begin(),coord_to_remove.end(),i) == coord_to_remove.end()){
                direction[i] = gaussian(rng);
                norm += direction[i]*direction[i];
            }
            else{
                direction[i] = 0;
            }
        }

        norm = sqrt(norm);

        for(int i = 0; i < direction.size();i++){
            direction[i] = direction[i]/norm;
        }

    }

    void generate_direction_cone(Cone_Distribution<double*>& cone,double* grad){

        //double* grad_ = (double*)grad;
        double* direction_ = (double*)direction.data();

        //debug!
        /* bool accept = false;
        while(!accept){
            generate_direction_sphere();

            double dot_cone_direction = 0;
            double cone_dir_norm = 0;
            double dir_norm = 0;
            for(int i = 0; i < direction.size();i++){
                dot_cone_direction += direction[i] * grad[i];
                cone_dir_norm += grad[i]*grad[i];
                dir_norm += direction[i] * direction[i];
            }
            cone_dir_norm = sqrt(cone_dir_norm);
            double angle = std::acos(dot_cone_direction/cone_dir_norm);

            if(angle < cone.get_angle() || angle > M_PI - cone.get_angle())
                accept = true;
        }*/

        //this generate in the half cone, so with proba one half take -direction
        cone(rng,direction_,grad);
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
                generate_direction_cone(conf->current_move_params.cone_distribution,conf->get_grad_as_C_array());
                //generate_direction_sphere();
                /*used_cone = true;
                double dot = 0;
                double norm = 0;
                for(int i = 0 ; i < dimension; i++){
                    norm += conf->data[i]*conf->data[i];
                    dot += conf->data[i] * direction[i];
                }
                norm = sqrt(norm);
                dot = dot / norm;
                double a = 0;*/
                //std::cout << "dot " << dot/norm << std::endl;
            }
        }
        else{
            generate_direction_sphere();
        }
    }

    std::pair<int,std::array<double,4>> get_interval(double d1,double d2,double e0,std::pair<double,double> bin){

        std::tuple<double,double,bool> Ia;
        std::tuple<double,double,bool> Ib;

        Ia = getIntersection(e0,d1,d2,bin.first);
        Ib = getIntersection(e0,d1,d2,bin.second);

        std::array<double,4> res;
        int intervalNumber = 0;

        if(std::get<2>(Ia) && std::get<2>(Ib)){
            double a1 = std::get<0>(Ia);
            double a2 = std::get<1>(Ia);
            double b1 = std::get<0>(Ib);
            double b2 = std::get<1>(Ib);

            std::array<std::pair<double,bool>,4> pts;
            pts[0] = {a1,true};
            pts[1] = {a2,true};
            pts[2] = {b1,false};
            pts[3] = {b2,false};
            [](std::pair<double,bool> a, std::pair<double,bool> b) {return a.first < b.first;};
            struct {
                bool operator()(std::pair<double,bool>a,std::pair<double,bool>b )const{return a.first<b.first;}
            } customLess;
            std::sort(pts.begin(),pts.end(),customLess);

            for(int i = 0 ; i < 3; i++){
                if(pts[i].second != pts[i+1].second){
                    res[2*intervalNumber] = pts[i].first;
                    res[2*intervalNumber+1] = pts[i+1].first;
                    intervalNumber++;
                }
            }

        }
        else{
            if(std::get<2>(Ia)){
                intervalNumber = 1;
                res[0] = std::get<0>(Ia);
                res[1] = std::get<1>(Ia);
            }
            else{
                intervalNumber = 1;
                res[0] = std::get<0>(Ib);
                res[1] = std::get<1>(Ib);
            }
        }

        if(res[0] > res[1]){
            double c = res[0];
            res[0] = res[1];
            res[1] = c;
        }
        if(res[2] > res[3]){
            double c = res[2];
            res[2] = res[3];
            res[3] = c;
        }

        double epsilon = 0.0001;//TODO remove?
        if(intervalNumber == 2){
            if(std::abs(res[2] - res[1]) < epsilon){
                intervalNumber = 1;
                res[1] = res[3];
            }
            if(std::abs(res[0] - res[3]) < epsilon){
                intervalNumber = 1;
                res[0] = res[2];
            }
        }

        return {intervalNumber,res};
    }

    bool are_intervals_adjacents(const std::pair<double,double>& i1,const std::pair<double,double>& i2){
        double epsilon = 0.0000001; // TODO remove this
        double a = std::abs(i1.first - i2.second);
        double b = std::abs(i1.second - i2.first);
        if(std::abs(i1.first - i2.second) < epsilon || std::abs(i1.second - i2.first) < epsilon)
            return true;
        else
            return false;
    }

    std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> generate_distribution(const Conformation* const startingConf){
        std::pair<double,double> taylor = get_Taylor(startingConf);
        double d1 = taylor.first;
        double d2 = taylor.second;
        double e0 = startingConf->get_energy();

        //DEBUG
        double dot = 0;
        double norm = 0;
        for(int i = 0 ; i < dimension; i++){
            norm += startingConf->get_data()[i]*startingConf->get_data()[i];
            dot += startingConf->get_data()[i] * direction[i];
        }
        norm = sqrt(norm);
        dot = dot / norm;
        //END DEBUG

        std::array<std::tuple<double,double,bool>,3> Ia;
        std::array<std::tuple<double,double,bool>,3> Ib;

        int bin_number = 1;


        //this can probably be optimized with an array instead...
        std::vector<double> intervals;
        std::vector<double> weight;
        bool interval_up = false;
        bool interval_up_exists = false;
        bool interval_down = false;
        bool interval_down_exists = false;

        double length_same = 0;
        double weight_same = 0;
        double weight_down = 0;
        double weight_up = 0;

        auto res_current_ = get_interval(d1,d2,e0,startingConf->current_move_params.current_bin);
        std::pair<double,double> res_current;
        if(res_current_.first > 0){
            if(res_current_.second[0] * res_current_.second[1] < 0){
                res_current.first = res_current_.second[0];
                res_current.second = res_current_.second[1];
            }
            else{
                res_current.first = res_current_.second[2];
                res_current.second = res_current_.second[3];
            }
        }

        if(res_current_.first){
            intervals.push_back(res_current.first);
            intervals.push_back((res_current.second + res_current.first) / 2.);
            intervals.push_back((res_current.second + res_current.first) / 2.);
            intervals.push_back(res_current.second);
            //weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));
            //weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));
            if(!adaptative){
                weight.push_back(1./3.);
                weight.push_back(1./3.);
            }
            else{
                weight.push_back(0.5);
                weight.push_back(0.5);
            }
            length_same = std::abs(res_current.first - res_current.second) /2;
        }
        else{
            std::cout << "No solution for interval - It is either a bug in WL or your gradient / energy is wrong.  [" <<
                         startingConf->current_move_params.current_bin.first << "," << startingConf->current_move_params.current_bin.second << "]  " <<
                         d1 << " " << d2 << " " << e0 << std::endl;
        }


        if(startingConf->current_move_params.down){

            auto res_down_ = get_interval(d1,d2,e0,startingConf->current_move_params.bin_down);
            if(res_down_.first > 0){

                for(int i = 0; i < res_down_.first; i++){

                    std::pair<double,double> res_down = {res_down_.second[2*i],res_down_.second[2*i+1]};

                    if(are_intervals_adjacents(res_current,res_down)){
                        interval_down_exists = true;

                        //if( (res_down.first < intervals[1] && intervals[0] * intervals[1] < 0) || (res_down.first > intervals[1] && intervals[2] * intervals[3] < 0)){
                            interval_down = true;
                            if(res_down.first < intervals[1]){
                                intervals.push_back((res_down.second + res_down.first) / 2.);
                                intervals.push_back(res_down.second);
                            }
                            else{
                                intervals.push_back(res_down.first);
                                intervals.push_back((res_down.second + res_down.first) / 2.);
                            }

                            if(!adaptative){
                                weight.push_back(1./3);
                            }
                            else{

                                double length_down = std::abs(res_down.first - res_down.second)/2.;

                                if(length_down < 0.0000000001 || length_down > 0.1){
                                    std::cout << "length down " << length_down << " ";
                                }

                                double weight_down_ = startingConf->current_move_params.current_bin_density;// startingConf->current_move_params.cone_distribution_down.get_cone_proportion();
                                double weight_same_ = startingConf->current_move_params.down_bin_density;
                                double tot = weight_down_*length_down + weight_same_*length_same;
                                //std::cout << "tot down " << tot << " " << weight_down_ << " "  << weight_same_;
                                if(std::isnan(tot) || std::isnan(weight_down_) || std::isnan(weight_same_) || tot == 0 || std::isnan(weight_down)){
                                    std::cout << " NAN down" << tot << " " << weight_down_ << " " << weight_same_ << std::endl;
                                }
                                weight_down = 0.5*length_down * weight_down_ / tot;
                                weight.push_back(weight_down);
                                if(res_down.first < intervals[1]){
                                    weight[0] =  0.5*length_same * weight_same_ / tot;
                                    weight[1] =  0.5;
                                }
                                else{
                                    weight[1] = 0.5*length_same * weight_same_ / tot;
                                    weight[0] = 0.5;
                                }
                                //std::cout << weight_down << std::endl ;
                                weight_same = 0.5 * weight_same_ / tot;

                            }
                       // }
                    }
                }
            }
        }


        if(startingConf->current_move_params.up){

            auto res_up_ = get_interval(d1,d2,e0,startingConf->current_move_params.bin_up);
            if(res_up_.first > 0){

                for(int i = 0; i < res_up_.first; i++){

                    std::pair<double,double> res_up = {res_up_.second[2*i],res_up_.second[2*i+1]};
                    double a = res_up_.second[2*i];
                    double b = res_up_.second[2*i+1];
                    if(are_intervals_adjacents(res_current,res_up)){

                        interval_up_exists = true;

                        //if( (res_up.first < intervals[1] && intervals[0] * intervals[1] < 0) || (res_up.first > intervals[1] && intervals[2] * intervals[3] < 0)){
                            interval_up = true;
                            //intervals.push_back(res_up.second.first);
                            //intervals.push_back(res_up.second.second);
                            if(res_up.first < intervals[1]){
                                intervals.push_back((res_up.second + res_up.first) / 2.);
                                intervals.push_back(res_up.second);
                            }
                            else{
                                intervals.push_back(res_up.first);
                                intervals.push_back((res_up.second + res_up.first) / 2.);
                            }

                            if(!adaptative){
                                weight.push_back(1./3);
                            }
                            else{

                                double length_up = std::abs(res_up.first - res_up.second)/2.;
                                //double weight_up_ = startingConf->current_move_params.up_bin_density;
                                //double weight_same_ = startingConf->current_move_params.current_bin_density;
                                double weight_up_ = startingConf->current_move_params.current_bin_density;// startingConf->current_move_params.cone_distribution_up.get_cone_proportion();
                                double weight_same_ = startingConf->current_move_params.up_bin_density;
                                double tot = weight_up_*length_up + weight_same_*length_same;
                                //std::cout << "tot up " << tot << " " << weight_up_ << " "  << weight_same_;
                                weight_up = 0.5*length_up* weight_up_ / tot;
                                if(std::isnan(tot) || std::isnan(weight_up_) || std::isnan(weight_same_) || tot == 0 || std::isnan(weight_up)){
                                    std::cout << " NAN up" << tot << " " << weight_up_ << " " << weight_same_ << std::endl;
                                }
                                weight.push_back(weight_up);
                                if(res_up.first < intervals[1]){
                                    weight[0] =  0.5*length_same *  weight_same_ / tot;
                                    weight[1] =  0.5;
                                }
                                else{
                                    weight[1] = 0.5*length_same * weight_same_ / tot;
                                    weight[0] = 0.5;
                                }
                                //std::cout << weight_up << std::endl ;
                                weight_same = 0.5 * weight_same_ / tot;

                            }
                        //}
                    }
                }
            }
        }



        //TODO: remove when not in debug
        for(int i = 0; i < weight.size();i++){
            if(std::isnan(weight[i])){
                std::cout << "NAN" << i << std::endl;
                std::cout << weight_down << " " << weight_same << " " <<weight_up << std::endl;
            }
        }
        return {intervals,weight,interval_down,interval_up,interval_down_exists,interval_up_exists};
    }

    bool is_direction_in_cone(const Data_Type& cone_dir,double cone_angle){
        double dot_cone_direction = 0;
        double cone_dir_norm = 0;
        for(int i = 0; i < direction.size();i++){
            dot_cone_direction += direction[i] * cone_dir[i];
            cone_dir_norm += cone_dir[i]*cone_dir[i];
        }
        cone_dir_norm = sqrt(cone_dir_norm);
        double angle = std::acos(dot_cone_direction/cone_dir_norm);
        if(angle < cone_angle || angle > M_PI - cone_angle){
            return true;
        }
        else{
            return false;
        }
    }

    //this is not renormalized by the area of the sphere
    double get_proba_of_direction(Conformation* const conf){
        double V_sphere = 2*std::pow(M_PI,(dimension-coord_to_remove.size())/2.) / std::tgamma((dimension-coord_to_remove.size())/2.);
        //std::cout << V_sphere << std::endl;
        if(conf->current_move_params.use_cone){

            //std::cout << "shouldn4t be using cone!!!!!!! bug will ensure" << std::endl;
            bool is_in_cone = is_direction_in_cone(conf->get_grad(),conf->current_move_params.cone_distribution.get_angle());
            double cone_ratio = 2*conf->current_move_params.cone_distribution.get_cone_proportion();
            double proba = is_in_cone*proba_cone/cone_ratio;
            return (is_in_cone*proba_cone/cone_ratio + proba_sphere) / V_sphere;
        }
        else{
            return 1./V_sphere;
            //return 2; //return 2 because dir or -dir gives the same results
        }
    }

    //TODO renomralize interval weights
    double proba_from_intervals(std::vector<double> intervals, std::vector<double> weights, double dist){

        //double gauss_sd = startingConf->current_move_params.radius;
        //double prob_gauss = exp(-dist*dist/2/gauss_sd/gauss_sd)/gauss_sd/sqrt(2*M_PI);

        int num_intervals = intervals.size()/2;
        double prob_interval = 0;
        double prob_tot = 0;

        for(int i = 0; i < num_intervals;i++){
            if(dist > intervals[2*i] && dist < intervals[2*i+1])
                prob_interval = weights[i]/std::abs(intervals[2*i+1]-intervals[2*i]);//1./num_intervals / (intervals[2*i+1]-intervals[2*i]);
            prob_tot += weights[i];//* std::abs(intervals[2*i+1]-intervals[2*i]);
        }


        return prob_interval / prob_tot;
        //double prob_final =  get_proba_of_direction(conf)*prob_interval + proba_exploration * prob_gauss;
        //return prob_final;
    }

    double get_proba_move_ellipse(Conformation* const startingConf, Conformation* const newConformation){
        double min_e = startingConf->current_move_params.current_bin.first;
        double max_e = startingConf->current_move_params.current_bin.second;
        if(startingConf->current_move_params.down)
            min_e = startingConf->current_move_params.bin_down.first;
        if(startingConf->current_move_params.up)
            max_e = startingConf->current_move_params.bin_up.second;

        double sigma = max_e - min_e;
        return ellipse.get_proba_move(startingConf->get_data(),newConformation->get_data(),sigma);
    }

    double probability_of_move(double distance, std::vector<double> intervals , std::vector<double> weights,
                               Conformation* const startingConformation, Conformation* const finalConformation){

        double gauss_sd = startingConformation->current_move_params.radius;
        double prob_gauss = exp(-distance*distance/2/gauss_sd/gauss_sd)/gauss_sd/sqrt(2*M_PI);
        //double prob_gauss = exp(-distance*distance/2/std::pow(gauss_sd,2*(dimension-6)))/std::pow(gauss_sd,dimension-6)/std::pow((2*M_PI),dimension/2.);

        double proba = 2*get_proba_of_direction(startingConformation) * ( proba_intervals * proba_from_intervals(intervals,weights,distance)
                       + proba_exploration * prob_gauss ) / std::pow(std::abs(distance),dimension-coord_to_remove.size()-1)
                       + proba_ellipse * get_proba_move_ellipse(startingConformation,finalConformation);
        /*double proba =  proba_exploration * prob_gauss * get_proba_of_direction(startingConformation) / std::pow(distance,dimension-6-1)
                       + proba_ellipse * get_proba_move_ellipse(startingConformation,finalConformation);*/
        return proba;
    }

    void compute_metropolis_correction(Conformation* const startingConformation, Conformation* const finalConformation){

        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> new_distrib_params = generate_distribution(finalConformation);
        //std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> old_distrib_params = generate_distribution(startingConf);//TODO remove,


        double proba_return = probability_of_move(-dist_last_move,std::get<0>(new_distrib_params),std::get<1>(new_distrib_params),finalConformation,startingConformation);
        finalConformation->metropolis_correction = proba_return / proba_last_move;
        //std::cout << finalConformation->metropolis_correction <<
        //          " " << get_proba_move_ellipse(finalConformation,startingConformation)/get_proba_move_ellipse(startingConformation,finalConformation) << std::endl;
        //std::cout << proba_last_move << " " << get_proba_move_ellipse(startingConformation,finalConformation)
         //         << "    " << proba_return << " " << get_proba_move_ellipse(finalConformation,startingConformation) << std::endl;
    }

    void sample_point_in_ellipse(Conformation* const startingConf, Conformation* const newConformation){
        double min_e = startingConf->current_move_params.current_bin.first;
        double max_e = startingConf->current_move_params.current_bin.second;
        if(startingConf->current_move_params.down)
            min_e = startingConf->current_move_params.bin_down.first;
        if(startingConf->current_move_params.up)
            max_e = startingConf->current_move_params.bin_up.second;
        /*std::array<int,3> choice_vec = {0,1,0};
        double tot_bins = 1;
        if(startingConf->current_move_params.down){
            choice_vec[0] = 1;
            tot_bins++;
        }
        if(startingConf->current_move_params.up){
            choice_vec[2] = 1;
            tot_bins++;
        }

        std::discrete_distribution<int> distribution{choice_vec.begin(),choice_vec.end()};
        int choice = distribution(rng);
        double energy_level = 0;
        if(choice == 0) energy_level = startingConf->current_move_params.bin_down.second;
        if(choice == 1) energy_level = startingConf->current_move_params.current_bin.second;
        if(choice == 2) energy_level = startingConf->current_move_params.bin_up.second;*/

        double sigma = max_e - min_e;
        ellipse.sample_point(startingConf->get_data(),newConformation->get_data(),sigma,rng);
        newConformation->compute_energy();
        /*if(newConformation->get_energy() > energy_level)
            std::cout << newConformation->get_energy() << " " << energy_level << " " << newConformation->get_energy() - energy_level << std::endl;*/
    }

    void generate_conformation(Conformation* const startingConformation, Conformation* const newConformation){


        /*if(!ellipse.is_in_ellipsoid(startingConformation->get_data(),startingConformation->current_move_params.current_bin.second)){
            std::cout << "A";
        }*/

        std::discrete_distribution<int> move_choice_dist {proba_exploration,proba_intervals,proba_ellipse};
        int move_choice = move_choice_dist(rng);
        //bool use_gauss = false;

        generate_direction(startingConformation);

        double dist = 0;

        //then generate the distance
        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params = generate_distribution(startingConformation);
        bool interval_down = std::get<2>(distrib_params);
        bool interval_up = std::get<3>(distrib_params);
        bool interval_down_exists = std::get<4>(distrib_params);
        bool interval_up_exists = std::get<5>(distrib_params);

        //std::bernoulli_distribution bernoulli(proba_exploration);

        //bool use_exploration = bernoulli(rng);

        if(move_choice == 0){
            //std::cout << "BUG0   " << proba_exploration <<  std::endl;
            double gauss_sd = startingConformation->current_move_params.radius;
            std::normal_distribution<> gaussian(0,gauss_sd);
            dist = gaussian(rng);
            //use_gauss = true;
            for (int i = 0; i < dimension; i++){
                newConformation->get_data()[i] = startingConformation->get_data()[i] + dist * direction[i];
            }
        }
        if(move_choice == 1){

            //this is dumb, optimize this some day
            std::vector<double> dist_intervals;
            std::vector<double> weight;
            dist_intervals.push_back(std::get<0>(distrib_params)[0]);
            dist_intervals.push_back(std::get<0>(distrib_params)[1]);
            dist_intervals.push_back(std::get<0>(distrib_params)[3]);
            weight.push_back(std::get<1>(distrib_params)[0]);
            weight.push_back(std::get<1>(distrib_params)[1]);
            for(int i = 2; i < std::get<1>(distrib_params).size();i++){
                if(std::get<0>(distrib_params)[2*i] < dist_intervals[0]){
                    dist_intervals.insert(dist_intervals.begin(),std::get<0>(distrib_params)[2*i]);
                    weight.insert(weight.begin(),std::get<1>(distrib_params)[i]);
                }
                else{
                    dist_intervals.push_back(std::get<0>(distrib_params)[2*i+1]);
                    weight.push_back(std::get<1>(distrib_params)[i]);
                }
            }

            std::piecewise_constant_distribution<double> prob_distrib(dist_intervals.begin(),dist_intervals.end(),weight.begin());
            dist = prob_distrib(rng);

            for (int i = 0; i < dimension; i++){
                newConformation->get_data()[i] = startingConformation->get_data()[i] + dist * direction[i];
            }

        }
        if(move_choice == 2){
            sample_point_in_ellipse(startingConformation,newConformation);
            dist = 0;
            for(int i = 0; i < startingConformation->get_data().size(); i++){
                direction[i] = newConformation->get_data()[i] - startingConformation->get_data()[i];
                dist += direction[i] * direction[i];
            }
            dist = std::sqrt(dist);
            for(int i = 0; i < startingConformation->get_data().size(); i++){
                direction[i] = direction[i] / dist;
            }
        }


        //last step is to compute the probability of the dist we just computed for metropolis-hasting correction
        proba_last_move = probability_of_move(dist,std::get<0>(distrib_params),std::get<1>(distrib_params),startingConformation,newConformation);
        dist_last_move = dist;

        //compute new comfomation position and gradient
        /*for (int i = 0; i < dimension; i++){
            newConformation->get_data()[i] = startingConformation->get_data()[i] + dist * direction[i];
        }*/

        newConformation->compute_energy();
        //std::cout << newConformation->get_energy();

        bool is_cone = is_direction_in_cone(startingConformation->get_grad(),startingConformation->current_move_params.cone_distribution.get_angle());

        //==================================================================================================================
        //this is for stats for adaptivity
        //sucess? check if point is in on of the bins

        newConformation->current_move_params.interval_down = interval_down_exists;
        newConformation->current_move_params.interval_up = interval_up_exists;

        //newConformation->current_move_params.cone_down = false;
        if(move_choice == 1 && used_cone){
            std::vector<double> intervals = std::get<0>(distrib_params);
            //we are using the cone, study the metropolis correction
            if(dist > intervals[2] && dist < intervals[3]){
                newConformation->current_move_params.cone_down = true;
                newConformation->current_move_params.cone_down_metropolis = newConformation->metropolis_correction;
            }
        }

        std::vector<double> intervals = std::get<0>(distrib_params);
        if(move_choice == 0){
            newConformation->current_move_params.sucess = true;
            newConformation->current_move_params.try_same = false;
            newConformation->current_move_params.try_up = false;
            newConformation->current_move_params.try_down = false;
        }
        if(move_choice == 1){
            newConformation->current_move_params.sucess = false;
            double e = newConformation->get_energy();
            if(e > startingConformation->current_move_params.bin_down.first && e < startingConformation->current_move_params.bin_down.second && startingConformation->current_move_params.down)
                newConformation->current_move_params.sucess = true;
            if(e > startingConformation->current_move_params.bin_up.first && e < startingConformation->current_move_params.bin_up.second && startingConformation->current_move_params.up)
                newConformation->current_move_params.sucess = true;
            if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second)
                newConformation->current_move_params.sucess = true;

            newConformation->current_move_params.sucess_same = false;
            newConformation->current_move_params.try_same = false;

            newConformation->current_move_params.sucess_up = false;
            newConformation->current_move_params.try_up = false;

            newConformation->current_move_params.sucess_down = false;
            newConformation->current_move_params.try_down = false;

            if(interval_down && interval_up){

                if(dist > intervals[0] && dist < intervals[3]){
                    newConformation->current_move_params.try_same = true;
                    if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_down = true;
                    if(e > startingConformation->current_move_params.bin_down.first && e < startingConformation->current_move_params.bin_down.second){
                        newConformation->current_move_params.sucess_down = true;
                    }
                    /*else{
                        std::cout << "bug1";
                        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params2 = generate_distribution(startingConf);
                    }*/
                }

                if(dist > intervals[6] && dist < intervals[7]){
                    newConformation->current_move_params.try_up = true;
                    if(e > startingConformation->current_move_params.bin_up.first && e < startingConformation->current_move_params.bin_up.second){
                        newConformation->current_move_params.sucess_up = true;
                    }
                }
            }

            if(interval_down && (!interval_up)){
                if(dist > intervals[0] && dist < intervals[3]){
                    newConformation->current_move_params.try_same = true;
                    if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_down = true;
                    if(e > startingConformation->current_move_params.bin_down.first && e < startingConformation->current_move_params.bin_down.second){
                        newConformation->current_move_params.sucess_down = true;
                    }
                    /*else{
                        std::cout << "bug2";
                        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params2 = generate_distribution(startingConf);
                    }*/
                }
            }

            if((!interval_down) && interval_up){
                if(dist > intervals[0] && dist < intervals[3]){
                    newConformation->current_move_params.try_same = true;
                    if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_up = true;
                    if(e > startingConformation->current_move_params.bin_up.first && e < startingConformation->current_move_params.bin_up.second){
                        newConformation->current_move_params.sucess_up = true;
                    }
                }
            }

            if((!interval_down) && (!interval_up)){
                newConformation->current_move_params.try_same = true;
                if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second){
                    newConformation->current_move_params.sucess_same = true;
                }
            }

        }
        newConformation->current_move_params.num_interval = intervals.size()/2;
    }

    void set_proba_exploration(double proba){
        proba_exploration = proba;
    }

    void set_adaptativity(bool adapt){
        adaptative = adapt;
    }

    void set_proba_cone(double prob_cone){
        proba_cone = prob_cone;
        proba_sphere = 1 - proba_cone;
    }

    double get_proba_cone(){
        return proba_cone;
    }

    double proba_last_move = 0;
    double dist_last_move = 0;

    double proba_sphere = 0.8;
    double proba_cone = 0.2;

    bool used_cone = false;//internal state for stats

    double proba_exploration = 0.1;
    double proba_ellipse = 0.5;
    double proba_intervals = 0.4;


    Conformation* internal_conf;
    std::vector<Float_Type> internal_pos;

    std::vector<Float_Type> direction;

    bool adaptative = false;

private:
    std::vector<int> coord_to_remove;
    Ellipse_Sampler_normal ellipse;
    unsigned int dimension = 0;
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

};


















//Physical conformation needs a function get_grad, compute_energy and get_energy and a member data
//TODO: get_hess?
template <class Physical_Conformation>
class Hessian_Move_Set{
public:

    typedef typename Physical_Conformation::Data_Type Data_Type;
    typedef typename Physical_Conformation::Float_Type Float_Type;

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

    Hessian_Move_Set() = default;

    Hessian_Move_Set(Conformation* conf_,Eigen::MatrixXd Hessian,std::vector<double> local_minimum,double local_minimum_energy,std::vector<int> coordinates_to_remove):
        rng(std::random_device{}()),
        internal_conf(conf_)
    {
        coord_to_remove = coordinates_to_remove;
        ellipse = Ellipse_Sampler(local_minimum,Hessian,coord_to_remove,local_minimum_energy);
    }

    void set_dimension(unsigned int dim){
        dimension = dim;
        internal_pos.resize(dim);
        direction.resize(dim);
    }

    unsigned int get_dimension(){
        return dimension;
    }

    std::pair<double,double> get_Taylor(const Conformation* const startingConf){

        double derivative = 0;

        //very small step to estimate hessian matrix
        double epsilon = 0.00000001;
        for (int i = 0; i < dimension; i++){
            internal_conf->get_data()[i] = startingConf->get_data()[i] + epsilon * direction[i];
            derivative += startingConf->get_grad()[i] * direction[i];
        }

        //std::array<double,2> newGrad = fun.get_grad(internal_pos);
        internal_conf->compute_energy();
        double derivative2 = 0;
        for (int i = 0; i < dimension; i++){
            derivative2 += internal_conf->get_grad()[i] * direction[i];
        }

        double hessianFactor = (derivative2 - derivative) / epsilon;
        return {derivative,hessianFactor};
    }


    std::tuple<double,double,bool> getIntersection(double e0,double d1,double d2,double e){
        //e(h) = e(x_0 + h*direction) = e_0 + d1*h + d2/2*h^2 + O(h^2)
        //e(h) = e
        //d2/2*h^2 + d1*h + e_0 - e = 0

        //special case for linear functions. TODO: change this to epsilon??
        if(d2 == 0){
            double h1 = (e - e0)/d1;
            return {h1,h1,true};
        }

        double delta = d1*d1 - 2 * d2 * (e0 - e);
        if(delta > 0){
            double h1 = (-d1 - sqrt(delta)) / (d2);
            double h2 = (-d1 + sqrt(delta)) / (d2);

            if(std::abs(h1) < std::abs(h2))
                return {h1,h2,true};
            else
                return {h2,h1,true};
        }
        else{
            //no solution!
            return {0,0,false};
        }

    }

    void generate_direction_sphere(){

        //TODO:use sphere distribution from Cone_Stribution.hpp
        std::normal_distribution<> gaussian(0,1);

        double norm = 0;
        for(int i = 0; i < direction.size();i++){
            if(std::find(coord_to_remove.begin(),coord_to_remove.end(),i) == coord_to_remove.end()){
                direction[i] = gaussian(rng);
                norm += direction[i]*direction[i];
            }
            else{
                direction[i] = 0;
            }
        }

        norm = sqrt(norm);

        for(int i = 0; i < direction.size();i++){
            direction[i] = direction[i]/norm;
        }

    }

    void generate_direction_cone(Cone_Distribution<double*>& cone,double* grad){

        //double* grad_ = (double*)grad;
        double* direction_ = (double*)direction.data();

        //debug!
        /* bool accept = false;
        while(!accept){
            generate_direction_sphere();

            double dot_cone_direction = 0;
            double cone_dir_norm = 0;
            double dir_norm = 0;
            for(int i = 0; i < direction.size();i++){
                dot_cone_direction += direction[i] * grad[i];
                cone_dir_norm += grad[i]*grad[i];
                dir_norm += direction[i] * direction[i];
            }
            cone_dir_norm = sqrt(cone_dir_norm);
            double angle = std::acos(dot_cone_direction/cone_dir_norm);

            if(angle < cone.get_angle() || angle > M_PI - cone.get_angle())
                accept = true;
        }*/

        //this generate in the half cone, so with proba one half take -direction
        cone(rng,direction_,grad);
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
                generate_direction_cone(conf->current_move_params.cone_distribution,conf->get_grad_as_C_array());
                //generate_direction_sphere();
                /*used_cone = true;
                double dot = 0;
                double norm = 0;
                for(int i = 0 ; i < dimension; i++){
                    norm += conf->data[i]*conf->data[i];
                    dot += conf->data[i] * direction[i];
                }
                norm = sqrt(norm);
                dot = dot / norm;
                double a = 0;*/
                //std::cout << "dot " << dot/norm << std::endl;
            }
        }
        else{
            generate_direction_sphere();
        }
    }

    std::pair<int,std::array<double,4>> get_interval(double d1,double d2,double e0,std::pair<double,double> bin){

        std::tuple<double,double,bool> Ia;
        std::tuple<double,double,bool> Ib;

        Ia = getIntersection(e0,d1,d2,bin.first);
        Ib = getIntersection(e0,d1,d2,bin.second);

        std::array<double,4> res;
        int intervalNumber = 0;

        if(std::get<2>(Ia) && std::get<2>(Ib)){
            double a1 = std::get<0>(Ia);
            double a2 = std::get<1>(Ia);
            double b1 = std::get<0>(Ib);
            double b2 = std::get<1>(Ib);

            std::array<std::pair<double,bool>,4> pts;
            pts[0] = {a1,true};
            pts[1] = {a2,true};
            pts[2] = {b1,false};
            pts[3] = {b2,false};
            [](std::pair<double,bool> a, std::pair<double,bool> b) {return a.first < b.first;};
            struct {
                bool operator()(std::pair<double,bool>a,std::pair<double,bool>b )const{return a.first<b.first;}
            } customLess;
            std::sort(pts.begin(),pts.end(),customLess);

            for(int i = 0 ; i < 3; i++){
                if(pts[i].second != pts[i+1].second){
                    res[2*intervalNumber] = pts[i].first;
                    res[2*intervalNumber+1] = pts[i+1].first;
                    intervalNumber++;
                }
            }

        }
        else{
            if(std::get<2>(Ia)){
                intervalNumber = 1;
                res[0] = std::get<0>(Ia);
                res[1] = std::get<1>(Ia);
            }
            else{
                intervalNumber = 1;
                res[0] = std::get<0>(Ib);
                res[1] = std::get<1>(Ib);
            }
        }

        if(res[0] > res[1]){
            double c = res[0];
            res[0] = res[1];
            res[1] = c;
        }
        if(res[2] > res[3]){
            double c = res[2];
            res[2] = res[3];
            res[3] = c;
        }

        double epsilon = 0.0001;//TODO remove?
        if(intervalNumber == 2){
            if(std::abs(res[2] - res[1]) < epsilon){
                intervalNumber = 1;
                res[1] = res[3];
            }
            if(std::abs(res[0] - res[3]) < epsilon){
                intervalNumber = 1;
                res[0] = res[2];
            }
        }

        return {intervalNumber,res};
    }

    bool are_intervals_adjacents(const std::pair<double,double>& i1,const std::pair<double,double>& i2){
        double epsilon = 0.0000001; // TODO remove this
        double a = std::abs(i1.first - i2.second);
        double b = std::abs(i1.second - i2.first);
        if(std::abs(i1.first - i2.second) < epsilon || std::abs(i1.second - i2.first) < epsilon)
            return true;
        else
            return false;
    }

    std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> generate_distribution(const Conformation* const startingConf){
        std::pair<double,double> taylor = get_Taylor(startingConf);
        double d1 = taylor.first;
        double d2 = taylor.second;
        double e0 = startingConf->get_energy();

        //DEBUG
        double dot = 0;
        double norm = 0;
        for(int i = 0 ; i < dimension; i++){
            norm += startingConf->get_data()[i]*startingConf->get_data()[i];
            dot += startingConf->get_data()[i] * direction[i];
        }
        norm = sqrt(norm);
        dot = dot / norm;
        //END DEBUG

        std::array<std::tuple<double,double,bool>,3> Ia;
        std::array<std::tuple<double,double,bool>,3> Ib;

        int bin_number = 1;


        //this can probably be optimized with an array instead...
        std::vector<double> intervals;
        std::vector<double> weight;
        bool interval_up = false;
        bool interval_up_exists = false;
        bool interval_down = false;
        bool interval_down_exists = false;

        double length_same = 0;
        double weight_same = 0;
        double weight_down = 0;
        double weight_up = 0;

        auto res_current_ = get_interval(d1,d2,e0,startingConf->current_move_params.current_bin);
        std::pair<double,double> res_current;
        if(res_current_.first > 0){
            if(res_current_.second[0] * res_current_.second[1] < 0){
                res_current.first = res_current_.second[0];
                res_current.second = res_current_.second[1];
            }
            else{
                res_current.first = res_current_.second[2];
                res_current.second = res_current_.second[3];
            }
        }

        if(res_current_.first){
            intervals.push_back(res_current.first);
            intervals.push_back((res_current.second + res_current.first) / 2.);
            intervals.push_back((res_current.second + res_current.first) / 2.);
            intervals.push_back(res_current.second);
            //weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));
            //weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));
            if(!adaptative){
                weight.push_back(1./3.);
                weight.push_back(1./3.);
            }
            else{
                weight.push_back(0.5);
                weight.push_back(0.5);
            }
            length_same = std::abs(res_current.first - res_current.second) /2;
        }
        else{
            std::cout << "No solution for interval - It is either a bug in WL or your gradient / energy is wrong.  [" <<
                         startingConf->current_move_params.current_bin.first << "," << startingConf->current_move_params.current_bin.second << "]  " <<
                         d1 << " " << d2 << " " << e0 << std::endl;
        }


        if(startingConf->current_move_params.down){

            auto res_down_ = get_interval(d1,d2,e0,startingConf->current_move_params.bin_down);
            if(res_down_.first > 0){

                for(int i = 0; i < res_down_.first; i++){

                    std::pair<double,double> res_down = {res_down_.second[2*i],res_down_.second[2*i+1]};

                    if(are_intervals_adjacents(res_current,res_down)){
                        interval_down_exists = true;

                        //if( (res_down.first < intervals[1] && intervals[0] * intervals[1] < 0) || (res_down.first > intervals[1] && intervals[2] * intervals[3] < 0)){
                            interval_down = true;
                            if(res_down.first < intervals[1]){
                                intervals.push_back((res_down.second + res_down.first) / 2.);
                                intervals.push_back(res_down.second);
                            }
                            else{
                                intervals.push_back(res_down.first);
                                intervals.push_back((res_down.second + res_down.first) / 2.);
                            }

                            if(!adaptative){
                                weight.push_back(1./3);
                            }
                            else{

                                double length_down = std::abs(res_down.first - res_down.second)/2.;

                                if(length_down < 0.0000000001 || length_down > 0.1){
                                    std::cout << "length down " << length_down << " ";
                                }

                                double weight_down_ = startingConf->current_move_params.current_bin_density;// startingConf->current_move_params.cone_distribution_down.get_cone_proportion();
                                double weight_same_ = startingConf->current_move_params.down_bin_density;
                                double tot = weight_down_*length_down + weight_same_*length_same;
                                //std::cout << "tot down " << tot << " " << weight_down_ << " "  << weight_same_;
                                if(std::isnan(tot) || std::isnan(weight_down_) || std::isnan(weight_same_) || tot == 0 || std::isnan(weight_down)){
                                    std::cout << " NAN down" << tot << " " << weight_down_ << " " << weight_same_ << std::endl;
                                }
                                weight_down = 0.5*length_down * weight_down_ / tot;
                                weight.push_back(weight_down);
                                if(res_down.first < intervals[1]){
                                    weight[0] =  0.5*length_same * weight_same_ / tot;
                                    weight[1] =  0.5;
                                }
                                else{
                                    weight[1] = 0.5*length_same * weight_same_ / tot;
                                    weight[0] = 0.5;
                                }
                                //std::cout << weight_down << std::endl ;
                                weight_same = 0.5 * weight_same_ / tot;

                            }
                       // }
                    }
                }
            }
        }


        if(startingConf->current_move_params.up){

            auto res_up_ = get_interval(d1,d2,e0,startingConf->current_move_params.bin_up);
            if(res_up_.first > 0){

                for(int i = 0; i < res_up_.first; i++){

                    std::pair<double,double> res_up = {res_up_.second[2*i],res_up_.second[2*i+1]};
                    double a = res_up_.second[2*i];
                    double b = res_up_.second[2*i+1];
                    if(are_intervals_adjacents(res_current,res_up)){

                        interval_up_exists = true;

                        //if( (res_up.first < intervals[1] && intervals[0] * intervals[1] < 0) || (res_up.first > intervals[1] && intervals[2] * intervals[3] < 0)){
                            interval_up = true;
                            //intervals.push_back(res_up.second.first);
                            //intervals.push_back(res_up.second.second);
                            if(res_up.first < intervals[1]){
                                intervals.push_back((res_up.second + res_up.first) / 2.);
                                intervals.push_back(res_up.second);
                            }
                            else{
                                intervals.push_back(res_up.first);
                                intervals.push_back((res_up.second + res_up.first) / 2.);
                            }

                            if(!adaptative){
                                weight.push_back(1./3);
                            }
                            else{

                                double length_up = std::abs(res_up.first - res_up.second)/2.;
                                //double weight_up_ = startingConf->current_move_params.up_bin_density;
                                //double weight_same_ = startingConf->current_move_params.current_bin_density;
                                double weight_up_ = startingConf->current_move_params.current_bin_density;// startingConf->current_move_params.cone_distribution_up.get_cone_proportion();
                                double weight_same_ = startingConf->current_move_params.up_bin_density;
                                double tot = weight_up_*length_up + weight_same_*length_same;
                                //std::cout << "tot up " << tot << " " << weight_up_ << " "  << weight_same_;
                                weight_up = 0.5*length_up* weight_up_ / tot;
                                if(std::isnan(tot) || std::isnan(weight_up_) || std::isnan(weight_same_) || tot == 0 || std::isnan(weight_up)){
                                    std::cout << " NAN up" << tot << " " << weight_up_ << " " << weight_same_ << std::endl;
                                }
                                weight.push_back(weight_up);
                                if(res_up.first < intervals[1]){
                                    weight[0] =  0.5*length_same *  weight_same_ / tot;
                                    weight[1] =  0.5;
                                }
                                else{
                                    weight[1] = 0.5*length_same * weight_same_ / tot;
                                    weight[0] = 0.5;
                                }
                                //std::cout << weight_up << std::endl ;
                                weight_same = 0.5 * weight_same_ / tot;

                            }
                        //}
                    }
                }
            }
        }



        //TODO: remove when not in debug
        for(int i = 0; i < weight.size();i++){
            if(std::isnan(weight[i])){
                std::cout << "NAN" << i << std::endl;
                std::cout << weight_down << " " << weight_same << " " <<weight_up << std::endl;
            }
        }
        return {intervals,weight,interval_down,interval_up,interval_down_exists,interval_up_exists};
    }

    bool is_direction_in_cone(const Data_Type& cone_dir,double cone_angle){
        double dot_cone_direction = 0;
        double cone_dir_norm = 0;
        for(int i = 0; i < direction.size();i++){
            dot_cone_direction += direction[i] * cone_dir[i];
            cone_dir_norm += cone_dir[i]*cone_dir[i];
        }
        cone_dir_norm = sqrt(cone_dir_norm);
        double angle = std::acos(dot_cone_direction/cone_dir_norm);
        if(angle < cone_angle || angle > M_PI - cone_angle){
            return true;
        }
        else{
            return false;
        }
    }

    //this is not renormalized by the area of the sphere
    double get_proba_of_direction(Conformation* const conf){
        double V_sphere = 2*std::pow(M_PI,(dimension-coord_to_remove.size())/2.) / std::tgamma((dimension-coord_to_remove.size())/2.);
        //std::cout << V_sphere << std::endl;
        if(conf->current_move_params.use_cone){

            //std::cout << "shouldn4t be using cone!!!!!!! bug will ensure" << std::endl;
            bool is_in_cone = is_direction_in_cone(conf->get_grad(),conf->current_move_params.cone_distribution.get_angle());
            double cone_ratio = 2*conf->current_move_params.cone_distribution.get_cone_proportion();
            double proba = is_in_cone*proba_cone/cone_ratio;
            return (is_in_cone*proba_cone/cone_ratio + proba_sphere) / V_sphere;
        }
        else{
            return 1./V_sphere;
            //return 2; //return 2 because dir or -dir gives the same results
        }
    }

    //TODO renomralize interval weights
    double proba_from_intervals(std::vector<double> intervals, std::vector<double> weights, double dist){

        //double gauss_sd = startingConf->current_move_params.radius;
        //double prob_gauss = exp(-dist*dist/2/gauss_sd/gauss_sd)/gauss_sd/sqrt(2*M_PI);

        int num_intervals = intervals.size()/2;
        double prob_interval = 0;
        double prob_tot = 0;

        for(int i = 0; i < num_intervals;i++){
            if(dist > intervals[2*i] && dist < intervals[2*i+1])
                prob_interval = weights[i]/std::abs(intervals[2*i+1]-intervals[2*i]);//1./num_intervals / (intervals[2*i+1]-intervals[2*i]);
            prob_tot += weights[i];//* std::abs(intervals[2*i+1]-intervals[2*i]);
        }


        return prob_interval / prob_tot;
        //double prob_final =  get_proba_of_direction(conf)*prob_interval + proba_exploration * prob_gauss;
        //return prob_final;
    }

    double get_proba_move_ellipse(Conformation* const startingConf, Conformation* const newConformation){

        double tot_bins = 1;
        if(startingConf->current_move_params.down){
            tot_bins++;
        }
        if(startingConf->current_move_params.up){
            tot_bins++;
        }

        double proba_move = 0;
        if(startingConf->current_move_params.down && ellipse.is_in_ellipsoid(newConformation->get_data(),startingConf->current_move_params.bin_down.second)){
            proba_move += 1./ellipse.get_vol_ellispoide(startingConf->current_move_params.bin_down.second)/tot_bins;
        }
        if(ellipse.is_in_ellipsoid(newConformation->get_data(),startingConf->current_move_params.current_bin.second)){
            proba_move += 1./ellipse.get_vol_ellispoide(startingConf->current_move_params.current_bin.second)/tot_bins;
        }
        if(startingConf->current_move_params.up && ellipse.is_in_ellipsoid(newConformation->get_data(),startingConf->current_move_params.bin_up.second)){
            proba_move += 1./ellipse.get_vol_ellispoide(startingConf->current_move_params.bin_up.second)/tot_bins;
        }
        return proba_move;
    }

    double probability_of_move(double distance, std::vector<double> intervals , std::vector<double> weights,
                               Conformation* const startingConformation, Conformation* const finalConformation){

        double gauss_sd = startingConformation->current_move_params.radius;
        double prob_gauss = exp(-distance*distance/2/gauss_sd/gauss_sd)/gauss_sd/sqrt(2*M_PI);
        //double prob_gauss = exp(-distance*distance/2/std::pow(gauss_sd,2*(dimension-6)))/std::pow(gauss_sd,dimension-6)/std::pow((2*M_PI),dimension/2.);

        double proba = 2*get_proba_of_direction(startingConformation) * ( proba_intervals * proba_from_intervals(intervals,weights,distance)
                       + proba_exploration * prob_gauss ) / std::pow(std::abs(distance),dimension-coord_to_remove.size()-1)
                       + proba_ellipse * get_proba_move_ellipse(startingConformation,finalConformation);
        /*double proba =  proba_exploration * prob_gauss * get_proba_of_direction(startingConformation) / std::pow(distance,dimension-6-1)
                       + proba_ellipse * get_proba_move_ellipse(startingConformation,finalConformation);*/
        return proba;
    }

    void compute_metropolis_correction(Conformation* const startingConformation, Conformation* const finalConformation){

        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> new_distrib_params = generate_distribution(finalConformation);
        //std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> old_distrib_params = generate_distribution(startingConf);//TODO remove,


        double proba_return = probability_of_move(-dist_last_move,std::get<0>(new_distrib_params),std::get<1>(new_distrib_params),finalConformation,startingConformation);
        finalConformation->metropolis_correction = proba_return / proba_last_move;
        //std::cout << finalConformation->metropolis_correction <<
        //          " " << get_proba_move_ellipse(finalConformation,startingConformation)/get_proba_move_ellipse(startingConformation,finalConformation) << std::endl;
        //std::cout << proba_last_move << " " << get_proba_move_ellipse(startingConformation,finalConformation)
         //         << "    " << proba_return << " " << get_proba_move_ellipse(finalConformation,startingConformation) << std::endl;
    }

    void sample_point_in_ellipse(Conformation* const startingConf, Conformation* const newConformation){
        std::array<int,3> choice_vec = {0,1,0};
        double tot_bins = 1;
        if(startingConf->current_move_params.down){
            choice_vec[0] = 1;
            tot_bins++;
        }
        if(startingConf->current_move_params.up){
            choice_vec[2] = 1;
            tot_bins++;
        }

        std::discrete_distribution<int> distribution{choice_vec.begin(),choice_vec.end()};
        int choice = distribution(rng);
        double energy_level = 0;
        if(choice == 0) energy_level = startingConf->current_move_params.bin_down.second;
        if(choice == 1) energy_level = startingConf->current_move_params.current_bin.second;
        if(choice == 2) energy_level = startingConf->current_move_params.bin_up.second;

        ellipse.sample_point(newConformation->get_data(),energy_level,rng);
        newConformation->compute_energy();
        if(newConformation->get_energy() > energy_level)
            std::cout << newConformation->get_energy() << " " << energy_level << " " << newConformation->get_energy() - energy_level << std::endl;
    }

    void generate_conformation(Conformation* const startingConformation, Conformation* const newConformation){


        if(!ellipse.is_in_ellipsoid(startingConformation->get_data(),startingConformation->current_move_params.current_bin.second)){
            std::cout << "A";
        }

        std::discrete_distribution<int> move_choice_dist {proba_exploration,proba_intervals,proba_ellipse};
        int move_choice = move_choice_dist(rng);
        //bool use_gauss = false;

        generate_direction(startingConformation);

        double dist = 0;

        //then generate the distance
        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params = generate_distribution(startingConformation);
        bool interval_down = std::get<2>(distrib_params);
        bool interval_up = std::get<3>(distrib_params);
        bool interval_down_exists = std::get<4>(distrib_params);
        bool interval_up_exists = std::get<5>(distrib_params);

        //std::bernoulli_distribution bernoulli(proba_exploration);

        //bool use_exploration = bernoulli(rng);

        if(move_choice == 0){
            //std::cout << "BUG0   " << proba_exploration <<  std::endl;
            double gauss_sd = startingConformation->current_move_params.radius;
            std::normal_distribution<> gaussian(0,gauss_sd);
            dist = gaussian(rng);
            //use_gauss = true;
            for (int i = 0; i < dimension; i++){
                newConformation->get_data()[i] = startingConformation->get_data()[i] + dist * direction[i];
            }
        }
        if(move_choice == 1){

            //this is dumb, optimize this some day
            std::vector<double> dist_intervals;
            std::vector<double> weight;
            dist_intervals.push_back(std::get<0>(distrib_params)[0]);
            dist_intervals.push_back(std::get<0>(distrib_params)[1]);
            dist_intervals.push_back(std::get<0>(distrib_params)[3]);
            weight.push_back(std::get<1>(distrib_params)[0]);
            weight.push_back(std::get<1>(distrib_params)[1]);
            for(int i = 2; i < std::get<1>(distrib_params).size();i++){
                if(std::get<0>(distrib_params)[2*i] < dist_intervals[0]){
                    dist_intervals.insert(dist_intervals.begin(),std::get<0>(distrib_params)[2*i]);
                    weight.insert(weight.begin(),std::get<1>(distrib_params)[i]);
                }
                else{
                    dist_intervals.push_back(std::get<0>(distrib_params)[2*i+1]);
                    weight.push_back(std::get<1>(distrib_params)[i]);
                }
            }

            std::piecewise_constant_distribution<double> prob_distrib(dist_intervals.begin(),dist_intervals.end(),weight.begin());
            dist = prob_distrib(rng);

            for (int i = 0; i < dimension; i++){
                newConformation->get_data()[i] = startingConformation->get_data()[i] + dist * direction[i];
            }

        }
        if(move_choice == 2){
            sample_point_in_ellipse(startingConformation,newConformation);
            dist = 0;
            for(int i = 0; i < startingConformation->get_data().size(); i++){
                direction[i] = newConformation->get_data()[i] - startingConformation->get_data()[i];
                dist += direction[i] * direction[i];
            }
            dist = std::sqrt(dist);
            for(int i = 0; i < startingConformation->get_data().size(); i++){
                direction[i] = direction[i] / dist;
            }
        }


        //last step is to compute the probability of the dist we just computed for metropolis-hasting correction
        proba_last_move = probability_of_move(dist,std::get<0>(distrib_params),std::get<1>(distrib_params),startingConformation,newConformation);
        dist_last_move = dist;

        //compute new comfomation position and gradient
        /*for (int i = 0; i < dimension; i++){
            newConformation->get_data()[i] = startingConformation->get_data()[i] + dist * direction[i];
        }*/

        newConformation->compute_energy();

        bool is_cone = is_direction_in_cone(startingConformation->get_grad(),startingConformation->current_move_params.cone_distribution.get_angle());

        //==================================================================================================================
        //this is for stats for adaptivity
        //sucess? check if point is in on of the bins

        newConformation->current_move_params.interval_down = interval_down_exists;
        newConformation->current_move_params.interval_up = interval_up_exists;

        //newConformation->current_move_params.cone_down = false;
        if(move_choice == 1 && used_cone){
            std::vector<double> intervals = std::get<0>(distrib_params);
            //we are using the cone, study the metropolis correction
            if(dist > intervals[2] && dist < intervals[3]){
                newConformation->current_move_params.cone_down = true;
                newConformation->current_move_params.cone_down_metropolis = newConformation->metropolis_correction;
            }
        }

        std::vector<double> intervals = std::get<0>(distrib_params);
        if(move_choice == 0){
            newConformation->current_move_params.sucess = true;
            newConformation->current_move_params.try_same = false;
            newConformation->current_move_params.try_up = false;
            newConformation->current_move_params.try_down = false;
        }
        if(move_choice == 1){
            newConformation->current_move_params.sucess = false;
            double e = newConformation->get_energy();
            if(e > startingConformation->current_move_params.bin_down.first && e < startingConformation->current_move_params.bin_down.second && startingConformation->current_move_params.down)
                newConformation->current_move_params.sucess = true;
            if(e > startingConformation->current_move_params.bin_up.first && e < startingConformation->current_move_params.bin_up.second && startingConformation->current_move_params.up)
                newConformation->current_move_params.sucess = true;
            if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second)
                newConformation->current_move_params.sucess = true;

            newConformation->current_move_params.sucess_same = false;
            newConformation->current_move_params.try_same = false;

            newConformation->current_move_params.sucess_up = false;
            newConformation->current_move_params.try_up = false;

            newConformation->current_move_params.sucess_down = false;
            newConformation->current_move_params.try_down = false;

            if(interval_down && interval_up){

                if(dist > intervals[0] && dist < intervals[3]){
                    newConformation->current_move_params.try_same = true;
                    if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_down = true;
                    if(e > startingConformation->current_move_params.bin_down.first && e < startingConformation->current_move_params.bin_down.second){
                        newConformation->current_move_params.sucess_down = true;
                    }
                    /*else{
                        std::cout << "bug1";
                        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params2 = generate_distribution(startingConf);
                    }*/
                }

                if(dist > intervals[6] && dist < intervals[7]){
                    newConformation->current_move_params.try_up = true;
                    if(e > startingConformation->current_move_params.bin_up.first && e < startingConformation->current_move_params.bin_up.second){
                        newConformation->current_move_params.sucess_up = true;
                    }
                }
            }

            if(interval_down && (!interval_up)){
                if(dist > intervals[0] && dist < intervals[3]){
                    newConformation->current_move_params.try_same = true;
                    if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_down = true;
                    if(e > startingConformation->current_move_params.bin_down.first && e < startingConformation->current_move_params.bin_down.second){
                        newConformation->current_move_params.sucess_down = true;
                    }
                    /*else{
                        std::cout << "bug2";
                        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params2 = generate_distribution(startingConf);
                    }*/
                }
            }

            if((!interval_down) && interval_up){
                if(dist > intervals[0] && dist < intervals[3]){
                    newConformation->current_move_params.try_same = true;
                    if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_up = true;
                    if(e > startingConformation->current_move_params.bin_up.first && e < startingConformation->current_move_params.bin_up.second){
                        newConformation->current_move_params.sucess_up = true;
                    }
                }
            }

            if((!interval_down) && (!interval_up)){
                newConformation->current_move_params.try_same = true;
                if(e > startingConformation->current_move_params.current_bin.first && e < startingConformation->current_move_params.current_bin.second){
                    newConformation->current_move_params.sucess_same = true;
                }
            }

        }
        newConformation->current_move_params.num_interval = intervals.size()/2;
    }

    void set_proba_exploration(double proba){
        proba_exploration = proba;
    }

    void set_adaptativity(bool adapt){
        adaptative = adapt;
    }

    void set_proba_cone(double prob_cone){
        proba_cone = prob_cone;
        proba_sphere = 1 - proba_cone;
    }

    double get_proba_cone(){
        return proba_cone;
    }

    double proba_last_move = 0;
    double dist_last_move = 0;

    double proba_sphere = 0.8;
    double proba_cone = 0.2;

    bool used_cone = false;//internal state for stats

    double proba_exploration = 0;
    double proba_ellipse = 1;
    double proba_intervals = 0;


    Conformation* internal_conf;
    std::vector<Float_Type> internal_pos;

    std::vector<Float_Type> direction;

    bool adaptative = false;

private:
    std::vector<int> coord_to_remove;
    Ellipse_Sampler ellipse;
    unsigned int dimension = 0;
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

};


template<class Energy_Calculator>
class Hessian_Physical_System{
public:

    class Physical_Conformation{
    public:
        typedef std::vector<double> Data_Type;
        typedef double Float_Type;

    private:
        std::vector<double> data;
        std::vector<double> grad;

    public:
        double energy;

    public:
        double get_energy() const {return energy;}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}

        std::vector<double>& get_grad(){return grad;}
        const std::vector<double>& get_grad()const {return grad;}

        double* get_grad_as_C_array(){return grad.data();}

        void compute_energy(){
            Energy_Calculator::compute_energy(data,grad,energy);
        }
    };

    typedef Hessian_Move_Set2<Physical_Conformation> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        unsigned int dimension;
        double radius; //used for exploration maybe? TODO check this!
        double proba_exploration = 0.1;
        double proba_cone = 0.1;
        bool adaptative = false;

        Eigen::MatrixXd Hessian;
        std::vector<double> local_minimum;
        double local_minimum_energy;
        std::vector<int> coord_to_remove;
    };

public:

    Hessian_Physical_System() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Hessian_Physical_System(Initial_Parameters parameters):
        move_set(&move_set_internal_conf,parameters.Hessian,parameters.local_minimum,parameters.local_minimum_energy,parameters.coord_to_remove)
    {
        move_set.set_dimension(parameters.dimension);
        //move_set.set_proba_exploration(parameters.proba_exploration);
        //move_set.set_adaptativity(parameters.adaptative);
        //move_set.set_proba_cone(parameters.proba_cone);
        //get_starting_sample(&move_set_internal_conf);
    }

    virtual bool check_boundary_condition_fast(const Conformation* const pt) = 0;

    //!
    //! \brief check_boundary_condition_slow we do nothing more than with fast as the boundary condition is trivial here
    //! \param pt
    //! \return
    //!
    virtual bool check_boundary_condition_slow(const Conformation* const pt) = 0;

    virtual void get_starting_sample(Conformation* conf) = 0;

    Move_Set& get_move_set(){
        return move_set;
    }

    //used to restore intrnal states of move sets to get thparameters.radiuse same sequence of points generated
    void set_move_set(const Move_Set& move_set_){
        move_set = move_set_;
    }

public:
    Conformation move_set_internal_conf;

    Move_Set move_set;

};






#endif
