#ifndef NO_OVERSTEP
#define NO_OVERSTEP

#include <vector>

/* Usefull functions for the no overstep strategy
 * this can be seen as a 1D move set
 * but we don't bother with the full move set interface here
 * as we will never use this directly as a move set.
*/
template<class FloatType,class Conformation>
class No_Overstep{
public:

    using Float_Type = FloatType;

    No_Overstep() = default;

    No_Overstep(int dim,auto* physical_system):dimension(dim){
        internal_pos.resize(dim);
        internal_direction.resize(dim);
        internal_conf = new Conformation();
        physical_system->get_starting_sample(internal_conf);
    }

    template<class Move_Params,class Move_Stats,class PhysicalSystem,class RNG>
    std::pair<double,Move_Stats> generate_conformation(Conformation* const startingConf,Conformation* const newConformation,
                                                       std::vector<Float_Type>& direction,Move_Params& move_params,
                                                       PhysicalSystem* physical_system,
                                                       RNG& rng){

        double dist = 0;
        std::pair<double,double> startTaylor = get_Taylor(startingConf,physical_system,direction);
        //then generate the distance
        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params = generate_distribution(startingConf,move_params,startTaylor);
        bool interval_down = std::get<2>(distrib_params);
        bool interval_up = std::get<3>(distrib_params);
        bool interval_down_exists = std::get<4>(distrib_params);
        bool interval_up_exists = std::get<5>(distrib_params);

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

        //compute new comfomation position and gradient
        for (int i = 0; i < dimension; i++){
            newConformation->get_data()[i] = startingConf->get_data()[i] + dist * direction[i];
        }
        physical_system->compute_energy(newConformation);

        //last step is to compute the probability of the dist we just computed for metropolis-hasting correction
        double proba_last_move = proba_from_intervals(std::get<0>(distrib_params),std::get<1>(distrib_params),dist);

        //Stats
        Move_Stats move_stats;
        move_stats.move_set_used = true; //TODO:move this

        move_stats.interval_down = interval_down_exists;
        move_stats.interval_up = interval_up_exists;

        //TODO: move this to cone strategy
        /*if(!use_exploration && used_cone){
            std::vector<double> intervals = std::get<0>(distrib_params);
            //we are using the cone, study the metropolis correction
            if(dist > intervals[2] && dist < intervals[3]){
                move_stats.cone_down = true;
                //move_stats.cone_down_metropolis = newConformation->metropolis_correction;
            }
        }*/

        std::vector<double> intervals = std::get<0>(distrib_params);
        move_stats.sucess = false;
        double e = newConformation->get_energy();
        if(e > move_params.bin_down.first && e < move_params.bin_down.second && move_params.down)
            move_stats.sucess = true;
        if(e > move_params.bin_up.first && e < move_params.bin_up.second && move_params.up)
            move_stats.sucess = true;
        if(e > move_params.current_bin.first && e < move_params.current_bin.second)
            move_stats.sucess = true;

        move_stats.sucess_same = false;
        move_stats.try_same = false;

        move_stats.sucess_up = false;
        move_stats.try_up = false;

        move_stats.sucess_down = false;
        move_stats.try_down = false;

        if(interval_down && interval_up){

            if(dist > intervals[0] && dist < intervals[3]){
                move_stats.try_same = true;
                if(e > move_params.current_bin.first && e < move_params.current_bin.second){
                    move_stats.sucess_same = true;
                }
            }
            if(dist > intervals[4] && dist < intervals[5]){
                move_stats.try_down = true;
                if(e > move_params.bin_down.first && e < move_params.bin_down.second){
                    move_stats.sucess_down = true;
                }
            }

            if(dist > intervals[6] && dist < intervals[7]){
                move_stats.try_up = true;
                if(e > move_params.bin_up.first && e < move_params.bin_up.second){
                    move_stats.sucess_up = true;
                }
            }
        }

        if(interval_down && (!interval_up)){
            if(dist > intervals[0] && dist < intervals[3]){
                move_stats.try_same = true;
                if(e > move_params.current_bin.first && e < move_params.current_bin.second){
                    move_stats.sucess_same = true;
                }
            }
            if(dist > intervals[4] && dist < intervals[5]){
                move_stats.try_down = true;
                if(e > move_params.bin_down.first && e < move_params.bin_down.second){
                    move_stats.sucess_down = true;
                }
            }
        }

        if((!interval_down) && interval_up){
            if(dist > intervals[0] && dist < intervals[3]){
                move_stats.try_same = true;
                if(e > move_params.current_bin.first && e < move_params.current_bin.second){
                    move_stats.sucess_same = true;
                }
            }
            if(dist > intervals[4] && dist < intervals[5]){
                move_stats.try_up = true;
                if(e > move_params.bin_up.first && e < move_params.bin_up.second){
                    move_stats.sucess_up = true;
                }
            }
        }

        if((!interval_down) && (!interval_up)){
            move_stats.try_same = true;
            if(e > move_params.current_bin.first && e < move_params.current_bin.second){
                move_stats.sucess_same = true;
            }
        }

        move_stats.num_interval = intervals.size()/2;

        return {proba_last_move,move_stats};
    }

    template<class Move_Params>
    double get_move_probability(Conformation* const start, Conformation* const end,Move_Params params,auto* physical_system){
        double dist_move = 0;
        for(int i = 0; i < start->get_data().size(); i++){
            internal_direction[i] = end->get_data()[i] - start->get_data()[i];
            dist_move += (start->get_data()[i] - end->get_data()[i])*(start->get_data()[i] - end->get_data()[i]);
        }
        dist_move = std::sqrt(dist_move);
        for(int i = 0; i < start->get_data().size(); i++){
            internal_direction[i] = internal_direction[i] / dist_move;
        }

        std::pair<double,double> taylorStart = get_Taylor(start,physical_system,internal_direction);
        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> start_distrib_params = generate_distribution(start,params,taylorStart);
        double proba = proba_from_intervals(std::get<0>(start_distrib_params),std::get<1>(start_distrib_params),dist_move);

        return proba;
    }


private:

    std::pair<double,double> get_Taylor(const Conformation* const startingConf, auto* physical_system,std::vector<Float_Type>& direction){

        double derivative = 0;

        //very small step to estimate hessian matrix
        double epsilon = 0.00000001;
        for (int i = 0; i < dimension; i++){
            internal_conf->get_data()[i] = startingConf->get_data()[i] + epsilon * direction[i];
            derivative += startingConf->get_grad()[i] * direction[i];
        }

        physical_system->compute_energy(internal_conf);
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

    /*
     * Here we assume that the move param contains a current_bin, bin_up, and bin_down field
     */
    template<class Move_Params>
    std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> generate_distribution(const Conformation* const startingConf,
                                                                                                  Move_Params& move_params, std::pair<double,double> taylor){
        //std::pair<double,double> taylor = get_Taylor(startingConf,physical_system);
        double d1 = taylor.first;
        double d2 = taylor.second;
        double e0 = startingConf->get_energy();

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

        auto res_current_ = get_interval(d1,d2,e0,move_params.current_bin);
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
                         move_params.current_bin.first << "," << move_params.current_bin.second << "]  " <<
                         d1 << " " << d2 << " " << e0 << std::endl;
        }


        if(move_params.down){

            auto res_down_ = get_interval(d1,d2,e0,move_params.bin_down);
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

                            double weight_down_ = move_params.current_bin_density;// move_params.cone_distribution_down.get_cone_proportion();
                            double weight_same_ = move_params.down_bin_density;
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


        if(move_params.up){

            auto res_up_ = get_interval(d1,d2,e0,move_params.bin_up);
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
                            //double weight_up_ = move_params.up_bin_density;
                            //double weight_same_ = move_params.current_bin_density;
                            double weight_up_ = move_params.current_bin_density;// move_params.cone_distribution_up.get_cone_proportion();
                            double weight_same_ = move_params.up_bin_density;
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


    double proba_from_intervals(std::vector<double> intervals, std::vector<double> weights, double dist){

        int num_intervals = intervals.size()/2;
        double prob_interval = 0;
        double prob_tot = 0;

        for(int i = 0; i < num_intervals;i++){
            if(dist > intervals[2*i] && dist < intervals[2*i+1])
                prob_interval = weights[i]/std::abs(intervals[2*i+1]-intervals[2*i]);//1./num_intervals / (intervals[2*i+1]-intervals[2*i]);
            prob_tot += weights[i];//* std::abs(intervals[2*i+1]-intervals[2*i]);
        }


        return prob_interval / prob_tot;
    }


    int dimension;
    bool adaptative = false;
    std::vector<Float_Type> internal_pos;
    std::vector<Float_Type> internal_direction;
    Conformation* internal_conf;

};


#endif
