#ifndef ADAPTATIVE_MOVE_SET_HPP
#define ADAPTATIVE_MOVE_SET_HPP

#include <algorithm>

#include <SBL/CSB/Cone_Distribution.hpp>


//Physical conformation needs a function get_grad, compute_energy and get_energy and a member data
//TODO: get_hess?
template <class Physical_Conformation>
class Adaptative_Move_Set{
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

    Adaptative_Move_Set() = default;

    Adaptative_Move_Set(Conformation* conf_):
        rng(std::random_device{}()),
        internal_conf(conf_)
    {}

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
            direction[i] = gaussian(rng);
            norm += direction[i]*direction[i];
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

    /*std::pair<bool,std::pair<double,double> > get_interval(double d1,double d2,double e0,std::pair<double,double> bin){

        std::tuple<double,double,bool> Ia;
        std::tuple<double,double,bool> Ib;

        Ia = getIntersection(e0,d1,d2,bin.first);
        Ib = getIntersection(e0,d1,d2,bin.second);

        int bin_number = 1;

        //this can probably be optimized with an array instead...
        bool solution = false;
        std::pair<double,double> interval;


        if(std::get<2>(Ia) && std::get<2>(Ib) ){
            double a = std::get<0>(Ia);
            double b = std::get<0>(Ib);

            //TODO chqnge this? Ignore too small intervals to remove clamped values
            if(std::abs(b-a) > 0.000000000001){
                solution = true;
                if(a < b){
                    interval.first = a;
                    interval.second = b;
                }
                else{
                    interval.second = a;
                    interval.first = b;
                }
            }
        }
        else{
            if(std::get<2>(Ia)){
                double a = std::get<0>(Ia);
                double b = std::get<1>(Ia);
                //TODO chqnge this? Ignore too small intervals to remove clamped values
                if(std::abs(b-a) > 0.000000000001){
                    solution = true;
                    if(a < b){
                        interval.first = a;
                        interval.second = b;
                    }
                    else{
                        interval.second = a;
                        interval.first = b;
                    }
                }
            }
            if(std::get<2>(Ib)){
                double a = std::get<0>(Ib);
                double b = std::get<1>(Ib);
                //TODO chqnge this? Ignore too small intervals to remove clamped values
                if(std::abs(b-a) > 0.000000000001){
                    solution = true;
                    if(a < b){
                        interval.first = a;
                        interval.second = b;
                    }
                    else{
                        interval.second = a;
                        interval.first = b;
                    }
                }
            }
        }

        return {solution,interval};
    }*/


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
        if(conf->current_move_params.use_cone){

            bool is_in_cone = is_direction_in_cone(conf->get_grad(),conf->current_move_params.cone_distribution.get_angle());
            double cone_ratio = 2*conf->current_move_params.cone_distribution.get_cone_proportion();
            double proba = is_in_cone*proba_cone/cone_ratio;
            return 2*(is_in_cone*proba_cone/cone_ratio + proba_sphere);
        }
        else{
            return 2; //return 2 because dir or -dir gives the same results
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

    double probability_of_move(double distance, std::vector<double> intervals , std::vector<double> weights, Conformation* const conf){

        //double proba_exploration = 0.1; // what is the probability of exploring the state space using the gaussian?
        double gauss_sd = conf->current_move_params.radius;
        double prob_gauss = exp(-distance*distance/2/gauss_sd/gauss_sd)/gauss_sd/sqrt(2*M_PI);

        //std::cout << gauss_sd << " " << prob_gauss << " " << get_proba_of_direction(conf) << " " << proba_from_intervals(intervals,distance) << std::endl;
        double proba_dir = get_proba_of_direction(conf);
        double proba = get_proba_of_direction(conf) * ( (1 - proba_exploration) * proba_from_intervals(intervals,weights,distance) + proba_exploration * prob_gauss );
        /*if(proba < 0.001){
            probability_of_move(distance,intervals,weights,conf);
        }*/
        return proba;//get_proba_of_direction(conf) * ( (1 - proba_exploration) * proba_from_intervals(intervals,weights,distance) + proba_exploration * prob_gauss );
        //return proba_from_intervals(intervals,weights,distance);
        /*if(conf->current_move_params.use_cone){

            bool is_in_cone = is_direction_in_cone(conf->gradVec,conf->current_move_params.cone_distribution.get_angle());
            double gauss_sd = conf->current_move_params.radius;
            double cone_ratio = conf->current_move_params.cone_distribution.get_cone_proportion();
            double proba_exploration = 0.1; // what is the probability of exploring the state space using the gaussian?
            double proba_sphere = 0.3;
            double proba_cone = 0.6;

            return proba_internal_(intervals,distance,is_in_cone,gauss_sd,proba_exploration,proba_sphere,proba_cone,cone_ratio);
        }
        else{

            double gauss_sd = conf->current_move_params.radius;
            double proba_exploration = 0.1; // what is the probability of exploring the state space using the gaussian?
            double proba_sphere = 0.9;

            return proba_internal_without_cone(intervals,distance,gauss_sd,proba_exploration,proba_sphere);
        }*/
    }

    /*double proba_internal(const Conformation* const conformation,double dist,double gauss_sd,double proba_exploration){

        //compute distriubution
        std::piecewise_constant_distribution<double> prob_distrib = generate_distribution(conformation);

        return proba_internal(prob_distrib,dist,gauss_sd,proba_exploration);

    }*/

    void compute_metropolis_correction(Conformation* const startingConf, Conformation* const newConformation){

        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> new_distrib_params = generate_distribution(newConformation);
        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> old_distrib_params = generate_distribution(startingConf);//TODO remove,

        //std::cout << "dist " << dist_last_move<<std::endl;
        /*for(int i = 0; i < new_distrib_params.first.size()/2;i++){
            //std::cout << new_distrib_params.first[2*i + 1] - new_distrib_params.first[2*i] << " ";
            std::cout << "[" << new_distrib_params.first[2*i] << "," <<new_distrib_params.first[2*i+1] <<"] ";
        }
        std::cout << std::endl;
        for(int i = 0; i < new_distrib_params.first.size()/2;i++){
            std::cout << new_distrib_params.first[2*i + 1] - new_distrib_params.first[2*i] << " ";
        }
        std::cout << std::endl;
        for(int i = 0; i < old_distrib_params.first.size()/2;i++){
            std::cout << "[" << old_distrib_params.first[2*i] << "," << old_distrib_params.first[2*i+1] <<"] ";
        }
        std::cout << std::endl;
        for(int i = 0; i < new_distrib_params.first.size()/2;i++){
            std::cout << old_distrib_params.first[2*i + 1] - old_distrib_params.first[2*i] << " ";

        std::cout << std::endl;*/

        double proba_return = probability_of_move(-dist_last_move,std::get<0>(new_distrib_params),std::get<1>(new_distrib_params),newConformation);
        /*if( std::abs(startingConf->current_move_params.current_bin_density/newConformation->current_move_params.current_bin_density - 1)> 0.01)
            std::cout << "metropolis " << proba_return / proba_last_move << " ratio "
                      << startingConf->current_move_params.current_bin_density/newConformation->current_move_params.current_bin_density
                      << " tot " << startingConf->current_move_params.current_bin_density/newConformation->current_move_params.current_bin_density * proba_return / proba_last_move
                      << std::endl <<std::endl;*/
        double tot = startingConf->current_move_params.current_bin_density/newConformation->current_move_params.current_bin_density * proba_return / proba_last_move;
        if(tot  < 0.9){// && startingConf->current_move_params.current_bin.first < 0.01){
            /*std::cout << " tot " << tot << " last move " << proba_last_move << " return " << proba_return << std::endl;
            for(int i = 0; i < new_distrib_params.first.size()/2;i++){
                //std::cout << new_distrib_params.first[2*i + 1] - new_distrib_params.first[2*i] << " ";
                std::cout << "[" << new_distrib_params.first[2*i] << "," <<new_distrib_params.first[2*i+1] <<"] ";
            }
            std::cout << std::endl;
            for(int i = 0; i < new_distrib_params.first.size()/2;i++){
                std::cout << new_distrib_params.first[2*i + 1] - new_distrib_params.first[2*i] << " ";
            }
            std::cout << std::endl;
            for(int i = 0; i < old_distrib_params.first.size()/2;i++){
                std::cout << "[" << old_distrib_params.first[2*i] << "," << old_distrib_params.first[2*i+1] <<"] ";
            }
            std::cout << std::endl;
            for(int i = 0; i < old_distrib_params.first.size()/2;i++){
                std::cout << old_distrib_params.first[2*i + 1] - old_distrib_params.first[2*i] << " ";
            }
            std::cout << std::endl;
            std::pair<std::vector<double>,std::vector<double>> new_distrib_params_ = generate_distribution(newConformation);
            std::pair<std::vector<double>,std::vector<double>> old_distrib_params_ = generate_distribution(startingConf);//TODO remove,
            double proba_return_ = probability_of_move(-dist_last_move,new_distrib_params.first,new_distrib_params.second,newConformation);
            double proba_go_ = probability_of_move(dist_last_move,old_distrib_params.first,old_distrib_params.second,startingConf);
            double a = 0;*/
            //compute_metropolis_correction(startingConf,newConformation);
            double a = 0;
        }

        if(startingConf->current_move_params.current_bin != newConformation->current_move_params.current_bin){
            /*std::cout << startingConf->current_move_params.current_bin.first << " " << newConformation->current_move_params.current_bin.first <<
                         " tot " << tot << std::endl;*/
            double a = 0;
        }
        newConformation->metropolis_correction = proba_return / proba_last_move;
    }

    void generate_conformation(Conformation* const startingConf, Conformation* const newConformation){

        bool use_gauss = false;
        /*double proba_exploration = 0.1; // what is the probability of exploring the state space using the gaussian?

        double proba_sphere = 0;
        double proba_cone = 0;
        bool use_cone = startingConf->current_move_params.use_cone;

        if(use_cone){
            proba_cone = 0.6; //TODO change this?
            proba_sphere = 0.3;
        }
        else{
            proba_cone = 0;
            proba_sphere = 0.9;
            generate_direction_sphere();
        }*/

        generate_direction(startingConf);

        double dist = 0;

        //std::discrete_distribution<> d({proba_exploration,proba_cone,proba_sphere});
        //int direction_methode = d(rng);

        //first generate direction
        /*if(direction_methode == 0){
            generate_direction_sphere();
            use_gauss = true;
        }
        if(direction_methode == 1){
            generate_direction_cone(startingConf->current_move_params.cone_distribution,startingConf->gradVec);
        }
        if(direction_methode == 2){
            generate_direction_sphere();
        }*/

        //then generate the distance
        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params = generate_distribution(startingConf);
        bool interval_down = std::get<2>(distrib_params);
        bool interval_up = std::get<3>(distrib_params);
        bool interval_down_exists = std::get<4>(distrib_params);
        bool interval_up_exists = std::get<5>(distrib_params);

        std::bernoulli_distribution bernoulli(proba_exploration);

        bool use_exploration = bernoulli(rng);

        if(use_exploration){
            //std::cout << "use exploration" << std::endl;
            double gauss_sd = startingConf->current_move_params.radius;
            //std::cout << "radius " << gauss_sd << std::endl;
            std::normal_distribution<> gaussian(0,gauss_sd);
            dist = gaussian(rng);
            //std::cout << dist << std::endl;
            use_gauss = true;
        }
        else{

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

            /*for(auto w : weight){
                if(w < 0.29){
                    std::cout << "bug: weight is too small " << w << std::endl;
                }
            }
            if(weight.size() < 3){
                std::cout << "w3";
            }*/

            std::piecewise_constant_distribution<double> prob_distrib(dist_intervals.begin(),dist_intervals.end(),weight.begin());
            dist = prob_distrib(rng);

        }

        //ecjking error
        /*if(std::isnan(dist)){
            std::cout << "use gauss " << use_gauss << " " ;
            std::cout << "dist is big! " << dist << " num intervals " << distrib_params.first.size()/2 << std::endl;
            for(auto a : distrib_params.first){
                std::cout << a << " ";
            }
            std::cout << std::endl;

            std::vector<double> dist_intervals;
            std::vector<double> weight;
            dist_intervals.push_back(distrib_params.first[0]);
            dist_intervals.push_back(distrib_params.first[1]);
            dist_intervals.push_back(distrib_params.first[3]);
            weight.push_back(distrib_params.second[0]);
            weight.push_back(distrib_params.second[1]);
            for(int i = 2; i < distrib_params.second.size();i++){
                if(distrib_params.first[2*i] < dist_intervals[0]){
                    dist_intervals.insert(dist_intervals.begin(),distrib_params.first[2*i]);
                    weight.insert(weight.begin(),distrib_params.second[i]);
                }
                else{
                    dist_intervals.push_back(distrib_params.first[2*i+1]);
                    weight.push_back(distrib_params.second[i]);
                }
            }

            std::piecewise_constant_distribution<double> prob_distrib(dist_intervals.begin(),dist_intervals.end(),weight.begin());

            std::vector<double> inte = prob_distrib.intervals();
            std::vector<double> w = prob_distrib.densities();
            for(auto a : inte){
                std::cout << a << " ";
            }
            std::cout << std::endl;
            for(auto a : w){
                std::cout << a << " ";
            }
            std::cout << std::endl;
            for(auto a : weight){
                std::cout << a << " ";
            }
            std::cout << std::endl;
        }*/

        //last step is to compute the probability of the dist we just computed for metropolis-hasting correction
        proba_last_move = probability_of_move(dist,std::get<0>(distrib_params),std::get<1>(distrib_params),startingConf);
        dist_last_move = dist;

        //compute new comfomation position and gradient
        for (int i = 0; i < dimension; i++){
            newConformation->get_data()[i] = startingConf->get_data()[i] + dist * direction[i];
        }
        newConformation->compute_energy();

        bool is_cone = is_direction_in_cone(startingConf->get_grad(),startingConf->current_move_params.cone_distribution.get_angle());

        //final step: compute metropolis correction
        //std::pair<std::vector<double>,std::vector<double>> new_distrib_params = generate_distribution(newConformation);
        //newConformation->metropolis_correction = probability_of_move(-dist,new_distrib_params.first,newConformation) / proba_last_move;
        //std::cout << probability_of_move(-dist,new_distrib_params.first,newConformation) << " " << proba << std::endl;

        //==================================================================================================================
        //this is for stats for adaptivity
        //sucess? check if point is in on of the bins

        newConformation->current_move_params.interval_down = interval_down_exists;
        newConformation->current_move_params.interval_up = interval_up_exists;

        //newConformation->current_move_params.cone_down = false;
        if(!use_exploration && used_cone){
            std::vector<double> intervals = std::get<0>(distrib_params);
            //we are using the cone, study the metropolis correction
            if(dist > intervals[2] && dist < intervals[3]){
                newConformation->current_move_params.cone_down = true;
                newConformation->current_move_params.cone_down_metropolis = newConformation->metropolis_correction;
            }
        }

        std::vector<double> intervals = std::get<0>(distrib_params);
        if(use_gauss){
            newConformation->current_move_params.sucess = true;
            newConformation->current_move_params.try_same = false;
            newConformation->current_move_params.try_up = false;
            newConformation->current_move_params.try_down = false;
        }
        else{
            newConformation->current_move_params.sucess = false;
            double e = newConformation->get_energy();
            if(e > startingConf->current_move_params.bin_down.first && e < startingConf->current_move_params.bin_down.second && startingConf->current_move_params.down)
                newConformation->current_move_params.sucess = true;
            if(e > startingConf->current_move_params.bin_up.first && e < startingConf->current_move_params.bin_up.second && startingConf->current_move_params.up)
                newConformation->current_move_params.sucess = true;
            if(e > startingConf->current_move_params.current_bin.first && e < startingConf->current_move_params.current_bin.second)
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
                    if(e > startingConf->current_move_params.current_bin.first && e < startingConf->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_down = true;
                    if(e > startingConf->current_move_params.bin_down.first && e < startingConf->current_move_params.bin_down.second){
                        newConformation->current_move_params.sucess_down = true;
                    }
                    /*else{
                        std::cout << "bug1";
                        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params2 = generate_distribution(startingConf);
                    }*/
                }

                if(dist > intervals[6] && dist < intervals[7]){
                    newConformation->current_move_params.try_up = true;
                    if(e > startingConf->current_move_params.bin_up.first && e < startingConf->current_move_params.bin_up.second){
                        newConformation->current_move_params.sucess_up = true;
                    }
                }
            }

            if(interval_down && (!interval_up)){
                if(dist > intervals[0] && dist < intervals[3]){
                    newConformation->current_move_params.try_same = true;
                    if(e > startingConf->current_move_params.current_bin.first && e < startingConf->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_down = true;
                    if(e > startingConf->current_move_params.bin_down.first && e < startingConf->current_move_params.bin_down.second){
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
                    if(e > startingConf->current_move_params.current_bin.first && e < startingConf->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_up = true;
                    if(e > startingConf->current_move_params.bin_up.first && e < startingConf->current_move_params.bin_up.second){
                        newConformation->current_move_params.sucess_up = true;
                    }
                }
            }

            if((!interval_down) && (!interval_up)){
                newConformation->current_move_params.try_same = true;
                if(e > startingConf->current_move_params.current_bin.first && e < startingConf->current_move_params.current_bin.second){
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

    double proba_sphere = 0.2;
    double proba_cone = 1 - proba_sphere;

    bool used_cone = false;//internal state for stats

    double proba_exploration = 0.1;


    Conformation* internal_conf;
    std::vector<Float_Type> internal_pos;

    std::vector<Float_Type> direction;

    bool adaptative = false;

private:
    unsigned int dimension = 0;
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

};


template<class Energy_Calculator>
class Default_Physical_System{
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

    typedef Adaptative_Move_Set<Physical_Conformation> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        unsigned int dimension;
        double radius; //used for exploration maybe? TODO check this!
        double proba_exploration = 0.1;
        double proba_cone = 0.1;
        bool adaptative = false;
    };

public:

    Default_Physical_System() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Default_Physical_System(Initial_Parameters parameters):
        move_set(&move_set_internal_conf)
    {
        move_set.set_dimension(parameters.dimension);
        move_set.set_proba_exploration(parameters.proba_exploration);
        move_set.set_adaptativity(parameters.adaptative);
        move_set.set_proba_cone(parameters.proba_cone);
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
