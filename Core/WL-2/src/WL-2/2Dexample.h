#ifndef _2DEXAMPLE_H_
#define _2DEXAMPLE_H_

#include <memory>

#include <SBL/CSB/Cone_Distribution.hpp>

template <class Physical_Conformation>
class Move_Set_Vector2{
public:

    struct Move_params{

        //Move_params():radius(default_radius){}

        //Move_params(double radius_):radius(radius_){}

        double radius;

        //static double default_radius;
    };

    class Conformation : public Physical_Conformation{
    public:
        Move_params current_move_params; //required
        Move_params parent_move_params; //required
        double dist_to_parent;
    };

public:

    Move_Set_Vector2()://double radius):
        rng(std::random_device{}())
    {
        //Move_params::default_radius = radius;
    }

    void generate_conformation(const Conformation* const startingConf, Conformation* const newConformation){

        std::normal_distribution<> gaussian(0,startingConf->current_move_params.radius);

        double a = gaussian(rng);
        double b = gaussian(rng);
        //std::cerr<< a << " " << b << std::endl;

        newConformation->data[0] = startingConf->data[0] + a;
        newConformation->data[1] = startingConf->data[1] + b;
        /*if (newConformation->data[0] > 1) newConformation->data[0] -= 1;
        if (newConformation->data[0] < 0) newConformation->data[0] += 1;
        if (newConformation->data[1] > 1) newConformation->data[1] -= 1;
        if (newConformation->data[1] < 0) newConformation->data[1] += 1;*/

        newConformation->compute_energy();
    }

    double get_metropolis_correction(const Conformation* const a,const Conformation* const b){
        double dist2 = std::pow(a->data[0] - b->data[0],2) + std::pow(a->data[1] - b->data[1],2);
        double ra2 = std::pow(a->current_move_params.radius,2);
        double rb2 = std::pow(b->current_move_params.radius,2);
        //double correction = b->current_move_params.radius / a->current_move_params.radius * exp(-0.5 * dist2 * (1./ra2-1./rb2));
        double correction = rb2 / ra2 * exp(-0.5 * dist2 * (1./ra2-1./rb2));
        return 1/correction;
    }

private:
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)
};

//template<class T>
//double Move_Set_Vector2<T>::Move_params::default_radius = 1;


template <class energy_function>
class Physical_System_2D{
public:

    class Physical_Conformation{
    public:

        void compute_energy(){
            energy_function fun;
            energy = fun.get_value(data);
            grad = fun.get_grad(data);
        }

        double get_grad(){
            return grad;
        }

        double get_energy(){
            return energy;
        }

    public:
        std::array < double, 2 > data;
        double energy;
        std::array<double,2> grad;
    };

    typedef Move_Set_Vector2<Physical_Conformation> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        double radius;
    };

private:
    Move_Set move_set;

public:

    Physical_System_2D(Initial_Parameters parameters):
        move_set()
    {
    }

    bool check_boundary_condition_fast(const Conformation* const pt){
        return pt->data[0] > 0 && pt->data[0] < 1 &&pt->data[1] > 0 && pt->data[1] < 1;
        return true;
    }

    //!
    //! \brief check_boundary_condition_slow we do nothing more than with fast as the boundary condition is trivial here
    //! \param pt
    //! \return
    //!
    bool check_boundary_condition_slow(const Conformation* const pt){
        return true;
        bool a = pt->data[0] > 0 && pt->data[0] < 1 &&pt->data[1] > 0 && pt->data[1] < 1;
        return pt->data[0] > 0 && pt->data[0] < 1 &&pt->data[1] > 0 && pt->data[1] < 1;
    }

    void get_starting_sample(Conformation* conf){
        conf->data[0] = 0.5;
        conf->data[1] = 0.5;
        conf->compute_energy();
    }

    /*void get_constrained_conformation(const Conformation* const startingConf, Conformation* const newConformation){
        move_set.generate_conformation(startingConf,newConformation);

        //TODO:debug rollback
        while(!check_boundary_condition(newConformation)){
            move_set.generate_conformation(startingConf,newConformation);
        }
    }*/

    Move_Set& get_move_set(){
        return move_set;
    }

    //used to restore intrnal states of move sets to get thparameters.radiuse same sequence of points generated
    void set_move_set(const Move_Set& move_set_){
        move_set = move_set_;
    }
};


class example_energy{
public:

    //first: value, second: grad
    std::pair<double,double> get_value(std::array < double, 2 > pt){

        double slope = 10000000;
        //return cos(5 * pt[0]) * sin(7 * pt[1]);
        if (pt[0] < 0.3){
            return {pt[0],1};
        }
        else{
            if (pt[0] < 0.3 + 1./slope){
                //std::cout << 0.3 + (pt[0] - 0.3) * 10;
                return {0.3 + (pt[0] - 0.3) * slope,slope};
            }
            else{
                return {1.3 + (pt[0] - 0.3 - 1./slope),1};
            }
        }

    }

};


class example_energy_2{
public:
    double get_value(std::array < double, 2 > pt){
        return 2*std::pow(pt[0] - 0.5,2) + 5*std::pow(pt[1] - 0.25,2);
    }

    std::array<double,2> get_grad(std::array<double,2> pt){
        std::array<double,2> grad;
        grad[0] = 2*2*(pt[0] - 0.5);
        grad[1] = 2*5*(pt[1] - 0.25);
        return grad;
    }
};


template <class Physical_Conformation,class energy_function>
class Move_Set_Hess{
public:

    struct Move_params{
        //Move_params():radius(default_radius){std::cout << radius;}

        //Move_params(double radius_):radius(radius_){std::cout << radius;}

        //static double default_radius;

        double radius;

        std::pair<double,double> current_bin;

        bool up;
        std::pair<double,double> bin_up;

        bool down;
        std::pair<double,double> bin_down;

        //if no sucess -> hessian approximation wrong -> bin too large
        bool sucess;

        bool try_up;
        bool sucess_up;
        bool try_same;
        bool sucess_same;
        bool try_down;
        bool sucess_down;

        int num_interval;
    };

    class Conformation : public Physical_Conformation{
    public:
        Move_params current_move_params; //required
        Move_params parent_move_params; //required
        double metropolis_correction;
    };

public:

    Move_Set_Hess():
        rng(std::random_device{}())
    {
    }

    std::pair<double,double> get_Taylor(const Conformation* const startingConf){

        double derivative = 0;
        energy_function fun;

        //very small step to estimate hessian matrix
        double epsilon = 0.0000000001;
        for (int i = 0; i < startingConf->data.size(); i++){
            internal_pos[i] = startingConf->data[i] + epsilon * direction[i];
            derivative += startingConf->grad[i] * direction[i];
        }

        std::array<double,2> newGrad = fun.get_grad(internal_pos);
        double derivative2 = 0;
        for (int i = 0; i < startingConf->data.size(); i++){
            derivative2 += newGrad[i] * direction[i];
        }

        double hessianFactor = (derivative2 - derivative) / epsilon;
        return {derivative,hessianFactor};
    }


    std::tuple<double,double,bool> getIntersection(double e0,double d1,double d2,double e){//std::pair<double> current_bin,std::pair<double> bin_up,std::pair<double> bin_down){

        //e(h) = e(x_0 + h*direction) = e_0 + d1*h + d2/2*h^2 + O(h^2)
        //e(h) = e
        //d2*h^2 + d1*h + e_0 - e = 0

        double delta = d1*d1 - 2 * d2 * (e0 - e);
        //std::cout << "delta " << delta << " e0 - e " << e0 - e << " " << d1/(e0 - e);
        if(delta > 0){
            double h1 = (-d1 - sqrt(delta)) / (d2);
            double h2 = (-d1 + sqrt(delta)) / (d2);
            //std::cout << "h " << h1 << " " << h2 << std::endl;
            double res = 0;
            if(abs(h1) < abs(h2))
                return {h1,h2,true};
            else
                return {h2,h1,true};
        }
        else{
            //no solution!
            return {0,0,false};
        }

    }

    std::tuple<double,double,bool> clamp_value(std::tuple<double,double,bool> val){
        return val;
    }

    std::piecewise_constant_distribution<double> generate_distribution(const Conformation* const startingConf){
        std::pair<double,double> taylor = get_Taylor(startingConf);
        double d1 = taylor.first;
        double d2 = taylor.second;
        double e0 = startingConf->get_energy();

        //std::cout << "tqylor + enery" << d1 << " " << d2 <<  " e " << e0 << std::endl;

        std::array<std::tuple<double,double,bool>,3> Ia;
        std::array<std::tuple<double,double,bool>,3> Ib;

        int bin_number = 1;

        //std::cout << "[" << startingConf->current_move_params.current_bin.first << "," << startingConf->current_move_params.current_bin.second << "]";
        Ia[0] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.current_bin.first));
        Ib[0] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.current_bin.second));

        if(startingConf->current_move_params.up){
            //std::cout << "[" << startingConf->current_move_params.bin_up.first << "," << startingConf->current_move_params.bin_up.second << "]";
            Ia[bin_number] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.bin_up.first));
            Ib[bin_number] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.bin_up.second));
            bin_number += 1;
            //std::cout << "up";
        }

        if(startingConf->current_move_params.down){
            //std::cout << "[" << startingConf->current_move_params.bin_down.first << "," << startingConf->current_move_params.bin_down.second << "]";
            Ia[bin_number] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.bin_down.first));
            Ib[bin_number] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.bin_down.second));
            bin_number+=1;
            //std::cout << "down";
        }


        //this can probably be optimized with an array instead...
        std::vector<double> intervals;
        std::vector<double> weight;

        for(int i = 0; i < bin_number; i++){
            if(std::get<2>(Ia[i]) && std::get<2>(Ib[i]) ){
                double a = std::get<0>(Ia[i]);
                double b = std::get<0>(Ib[i]);

                //std::cout << "A";
                //TODO chqnge this? Ignore too small intervals to remove clamped values
                if(std::abs(b-a) > 0.000000000001){
                    if(a < b){
                        intervals.push_back(a);
                        intervals.push_back(b);
                    }
                    else{
                        intervals.push_back(b);
                        intervals.push_back(a);
                    }
                }
            }
            else{
                if(std::get<2>(Ia[i])){
                    double a = std::get<0>(Ia[i]);
                    double b = std::get<1>(Ia[i]);
                    //TODO chqnge this? Ignore too small intervals to remove clamped values
                    if(std::abs(b-a) > 0.000000000001){
                        if(a < b){
                            intervals.push_back(a);
                            intervals.push_back(b);
                        }
                        else{
                            intervals.push_back(b);
                            intervals.push_back(a);
                        }
                    }
                }
                if(std::get<2>(Ib[i])){
                    double a = std::get<0>(Ib[i]);
                    double b = std::get<1>(Ib[i]);
                    //TODO chqnge this? Ignore too small intervals to remove clamped values
                    if(std::abs(b-a) > 0.000000000001){
                        if(a < b){
                            intervals.push_back(a);
                            intervals.push_back(b);
                        }
                        else{
                            intervals.push_back(b);
                            intervals.push_back(a);
                        }
                    }
                }

            }
        }

        for(int i = 0; i < intervals.size()/2;i++){
            weight.push_back(1);
            //std::cout << "[" << intervals[2*i] << " " << intervals[2*i+1] << "] ";
        }
        //std::cout << std::endl;

        std::piecewise_constant_distribution<double> distrib(intervals.begin(),intervals.end(),weight.begin());


        if(bin_number == 3 && intervals.size() < 6){
            double aaaaa = 2+2;
            Ia[0] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.current_bin.first));
            Ib[0] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.current_bin.second));


            //std::cout << "[" << startingConf->current_move_params.bin_up.first << "," << startingConf->current_move_params.bin_up.second << "]";
            Ia[bin_number] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.bin_up.first));
            Ib[bin_number] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.bin_up.second));

            //std::cout << "up";

            //std::cout << "[" << startingConf->current_move_params.bin_down.first << "," << startingConf->current_move_params.bin_down.second << "]";
            Ia[bin_number] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.bin_down.first));
            Ib[bin_number] = clamp_value(getIntersection(e0,d1,d2,startingConf->current_move_params.bin_down.second));
            //std::cout << "down";

        }
        /*for(int i = 0; i < intervals.size()/2;i++){
            //weight.push_back(1);
            std::cout << "[" << distrib.intervals()[2*i] << " " << distrib.intervals()[2*i+1] << "] ";
        }
        std::cout << std::endl << std::endl;*/

        return distrib;

    }

    std::pair<bool,std::pair<double,double> > get_interval(double d1,double d2,double e0,std::pair<double,double> bin){

        //std::cout << "tqylor + enery" << d1 << " " << d2 <<  " e " << e0 << std::endl;

        std::tuple<double,double,bool> Ia;
        std::tuple<double,double,bool> Ib;

        int bin_number = 1;

        //std::cout << "[" << startingConf->current_move_params.current_bin.first << "," << startingConf->current_move_params.current_bin.second << "]";
        Ia = clamp_value(getIntersection(e0,d1,d2,bin.first));
        Ib = clamp_value(getIntersection(e0,d1,d2,bin.second));



        //this can probably be optimized with an array instead...
        bool solution = false;
        std::pair<double,double> interval;


        if(std::get<2>(Ia) && std::get<2>(Ib) ){
            double a = std::get<0>(Ia);
            double b = std::get<0>(Ib);

            //std::cout << "A";
            //TODO chqnge this? Ignore too small intervals to remove clamped values
            if(std::abs(b-a) > 0.000000000001){
                solution = true;
                if(a < b){
                    interval.first = a;
                    interval.second = b;
                }
                else{
                    interval.second = b;
                    interval.first = a;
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
                        interval.second = b;
                        interval.first = a;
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
                        interval.second = b;
                        interval.first = a;
                    }
                }
            }
        }

        if(solution){
            std::cout << "[" << interval.first<<","<<interval.second<<"]"<<std::endl;
        }
        else{
            std::cout << "no solution"<<std::endl;
            get_interval(d1,d2,e0,bin);
        }

        return {solution,interval};
    }

    void generate_direction(){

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


    double proba_internal(std::piecewise_constant_distribution<double> prob_distrib,double dist,double gauss_sd){
        std::vector<double> intervals = prob_distrib.intervals();
        int num_intervals = intervals.size()/2;
        double prob_interval = 0;

        for(int i = 0; i < num_intervals;i++){
            if(dist > intervals[2*i] && dist < intervals[2*i+1])
                prob_interval = 1./num_intervals / (intervals[2*i+1]-intervals[2*i]);
        }

        double prob_gauss = exp(-dist*dist/2/gauss_sd/gauss_sd)/gauss_sd/sqrt(2*M_PI);

        double prob_final = 0.99*prob_interval + 0.01 * prob_gauss;
        return prob_final;
    }

    double proba_internal(const Conformation* const conformation,double dist,double gauss_sd){

        //compute distriubution
        std::piecewise_constant_distribution<double> prob_distrib = generate_distribution(conformation);

        return proba_internal(prob_distrib,dist,gauss_sd);

    }

    void generate_conformation(const Conformation* const startingConf, Conformation* const newConformation){

        //std::cout << std::endl << std::endl;

        //first we pick a direction
        generate_direction();
        double dist = 0;
        energy_function fun;

        //then we generate the distribution
        std::piecewise_constant_distribution<double> prob_distrib = generate_distribution(startingConf);
        double gauss_sd = startingConf->current_move_params.radius;

        /*std::pair<double,double> taylor = get_Taylor(startingConf);
        double d1 = taylor.first;
        double d2 = taylor.second;
        double e0 = startingConf->get_energy();
        get_interval(d1,d2,e0,startingConf->current_move_params.current_bin);*/

        bool use_gauss = false;

        std::bernoulli_distribution bernoulli(0.99);
        if(bernoulli(rng)){
            dist = prob_distrib(rng);
            //std::cout << "prob 1 " << dist << std::endl;
        }
        else{
            std::normal_distribution<> gaussian(0,gauss_sd);

            dist = gaussian(rng);
            use_gauss = true;
            // std::cout << "prob 2 " << dist << std::endl;
        }

        //last step is to compute the probability of the dist we just computed for metropolis-hasting correction
        double proba = proba_internal(prob_distrib,dist,gauss_sd);

        for (int i = 0; i < startingConf->data.size(); i++){
            newConformation->data[i] = startingConf->data[i] + dist * direction[i];
        }

        newConformation->compute_energy();

        newConformation->metropolis_correction = proba_internal(newConformation,-dist,gauss_sd) / proba;
        //std::cout << newConformation->metropolis_correction << std::endl;


        //sucess? check if point is in on of the bins
        if(use_gauss){
            newConformation->current_move_params.sucess = true;
        }
        else{
            newConformation->current_move_params.sucess = false;
            double e = newConformation->energy;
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

            if(prob_distrib.intervals().size() == 6){
                //std::cout << " 6!";

                if(dist > prob_distrib.intervals()[0] && dist < prob_distrib.intervals()[1]){
                    //std::cout << "SAME";
                    newConformation->current_move_params.try_same = true;
                    if(e > startingConf->current_move_params.current_bin.first && e < startingConf->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > prob_distrib.intervals()[2] && dist < prob_distrib.intervals()[3]){
                    newConformation->current_move_params.try_up = true;
                    if(e > startingConf->current_move_params.bin_up.first && e < startingConf->current_move_params.bin_up.second){
                        newConformation->current_move_params.sucess_up = true;
                    }
                    else{
                        /*std::cout << " UP FAILED"  << std::endl;
                        std::cout << "[" << startingConf->current_move_params.bin_down.first << "," << startingConf->current_move_params.bin_down.second << "]  ";
                        std::cout << "[" << startingConf->current_move_params.current_bin.first << "," << startingConf->current_move_params.current_bin.second << "]  " ;
                        std::cout << "[" << startingConf->current_move_params.bin_up.first << "," << startingConf->current_move_params.bin_up.second << "]  " << e <<std::endl;*/
                    }
                }

                if(dist > prob_distrib.intervals()[4] && dist < prob_distrib.intervals()[5]){
                    newConformation->current_move_params.try_down = true;
                    if(e > startingConf->current_move_params.bin_down.first && e < startingConf->current_move_params.bin_down.second){
                        newConformation->current_move_params.sucess_down = true;
                    }
                    else{
                        /*std::cout << "DOWN FAILED"  << std::endl;
                        std::cout << "[" << startingConf->current_move_params.bin_down.first << "," << startingConf->current_move_params.bin_down.second << "]  ";
                        std::cout << "[" << startingConf->current_move_params.current_bin.first << "," << startingConf->current_move_params.current_bin.second << "]  " ;
                        std::cout << "[" << startingConf->current_move_params.bin_up.first << "," << startingConf->current_move_params.bin_up.second << "]  " << e <<std::endl;*/
                    }
                }
            }
        }
        newConformation->current_move_params.num_interval = prob_distrib.intervals().size()/2;

    }

    std::array<double,2> internal_pos;

    std::array<double,2> direction;

private:
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)
};


template <class energy_function>
class Physical_System_2D_2{
public:

    class Physical_Conformation{
    public:

        void compute_energy(){
            energy_function fun;
            energy = fun.get_value(data);
            grad = fun.get_grad(data);
        }

        double get_grad()const{
            return grad;
        }

        double get_energy() const{
            return energy;
        }

    public:
        std::array < double, 2 > data;
        double energy;
        std::array<double,2> grad;
    };

    typedef Move_Set_Hess<Physical_Conformation,energy_function> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        double radius;
    };

private:
    Move_Set move_set;

public:

    Physical_System_2D_2(Initial_Parameters parameters):
        move_set()
    {
    }

    bool check_boundary_condition_fast(const Conformation* const pt){
        return pt->data[0] > 0 && pt->data[0] < 1 &&pt->data[1] > 0 && pt->data[1] < 1;
        return true;
    }

    //!
    //! \brief check_boundary_condition_slow we do nothing more than with fast as the boundary condition is trivial here
    //! \param pt
    //! \return
    //!
    bool check_boundary_condition_slow(const Conformation* const pt){
        return true;
        bool a = pt->data[0] > 0 && pt->data[0] < 1 &&pt->data[1] > 0 && pt->data[1] < 1;
        return pt->data[0] > 0 && pt->data[0] < 1 &&pt->data[1] > 0 && pt->data[1] < 1;
    }

    void get_starting_sample(Conformation* conf){
        conf->data[0] = 0.5;
        conf->data[1] = 0.5;
        conf->compute_energy();
    }

    /*void get_constrained_conformation(const Conformation* const startingConf, Conformation* const newConformation){
        move_set.generate_conformation(startingConf,newConformation);

        //TODO:debug rollback
        while(!check_boundary_condition(newConformation)){
            move_set.generate_conformation(startingConf,newConformation);
        }
    }*/

    Move_Set& get_move_set(){
        return move_set;
    }

    //used to restore intrnal states of move sets to get thparameters.radiuse same sequence of points generated
    void set_move_set(const Move_Set& move_set_){
        move_set = move_set_;
    }
};

//typedef Physical_System_2D < example_energy> Physical_System_2D_1;

typedef Physical_System_2D_2<example_energy_2> Physical_System_2D_Hess;


//=======================================================================================================================================
//=======================================================================================================================================
//=======================================================================================================================================
//=======================================================================================================================================
//=======================================================================================================================================
//=======================================================================================================================================
//=======================================================================================================================================
//=======================================================================================================================================



template <class Physical_Conformation,class energy_function>
class Move_Set_Hess_2{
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

    Move_Set_Hess_2():
        rng(std::random_device{}())
    {
    }

    std::pair<double,double> get_Taylor(const Conformation* const startingConf){

        double derivative = 0;
        energy_function fun;

        //very small step to estimate hessian matrix
        double epsilon = 0.0000001;
        for (int i = 0; i < startingConf->data.size(); i++){
            internal_pos[i] = startingConf->data[i] + epsilon * direction[i];
            derivative += startingConf->grad[i] * direction[i];
        }

        std::array<double,2> newGrad = fun.get_grad(internal_pos);
        double derivative2 = 0;
        for (int i = 0; i < startingConf->data.size(); i++){
            derivative2 += newGrad[i] * direction[i];
        }

        double hessianFactor = (derivative2 - derivative) / epsilon;
        return {derivative,hessianFactor};
    }


    std::tuple<double,double,bool> getIntersection(double e0,double d1,double d2,double e){//std::pair<double> current_bin,std::pair<double> bin_up,std::pair<double> bin_down){

        //e(h) = e(x_0 + h*direction) = e_0 + d1*h + d2/2*h^2 + O(h^2)
        //e(h) = e
        //d2*h^2 + d1*h + e_0 - e = 0

        double delta = d1*d1 - 2 * d2 * (e0 - e);
        //std::cout << "delta " << delta << " e0 - e " << e0 - e << " " << d1/(e0 - e);
        if(delta > 0){
            double h1 = (-d1 - sqrt(delta)) / (d2);
            double h2 = (-d1 + sqrt(delta)) / (d2);
            //std::cout << "h " << h1 << " " << h2 << std::endl;
            double res = 0;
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

        //TODO:use sphere distribution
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

    void generate_direction_cone(Cone_Distribution<double*>& cone,const std::array<double,2>& grad){

        double* grad_ = (double*)grad.data();
        double* direction_ = (double*)direction.data();
        cone(rng,direction_,grad_);

        //DEBUG: compute norm:
        /*double norm = 0;
        for(int i = 0; i < direction.size(); i++){
            norm += direction[i][0]*direction[i][0];
            norm += direction[i][1]*direction[i][1];
            norm += direction[i][2]*direction[i][2];
        }

        std::cout << "using cone: norm " << norm << std::endl;*/

        //this generate in the half cone, so with proba one half take -direction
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
                generate_direction_cone(conf->current_move_params.cone_distribution,conf->get_grad());
                used_cone = true;
            }
        }
        else{
            generate_direction_sphere();
        }
    }


    std::tuple<double,double,bool> clamp_value(std::tuple<double,double,bool> val){
        double maxDist = 100;

        std::tuple<double,double,bool> newVal = val;

        if(abs(std::get<0>(val)) > maxDist){
            if(std::get<0>(val) > 0) std::get<0>(newVal) = maxDist;
            else std::get<0>(newVal) = -maxDist;
        }
        if(abs(std::get<1>(val)) > maxDist){
            if(std::get<1>(val) > 0) std::get<1>(newVal) = maxDist;
            else std::get<1>(newVal) = -maxDist;
        }

        return newVal;
    }


    std::pair<bool,std::pair<double,double> > get_interval(double d1,double d2,double e0,std::pair<double,double> bin){

        //std::cout << "tqylor + enery" << d1 << " " << d2 <<  " e " << e0 << std::endl;

        std::tuple<double,double,bool> Ia;
        std::tuple<double,double,bool> Ib;

        int bin_number = 1;

        Ia = clamp_value(getIntersection(e0,d1,d2,bin.first));
        Ib = clamp_value(getIntersection(e0,d1,d2,bin.second));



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
    }


    std::pair<std::vector<double>,std::vector<double>> generate_distribution(const Conformation* const startingConf){
        std::pair<double,double> taylor = get_Taylor(startingConf);
        double d1 = taylor.first;
        double d2 = taylor.second;
        double e0 = startingConf->get_energy();

        std::array<std::tuple<double,double,bool>,3> Ia;
        std::array<std::tuple<double,double,bool>,3> Ib;

        int bin_number = 1;



        //this can probably be optimized with an array instead...
        std::vector<double> intervals;
        std::vector<double> weight;

        double length_same = 0;
        double weight_same = 0;
        double weight_down = 0;
        double weight_up = 0;

        auto res_current = get_interval(d1,d2,e0,startingConf->current_move_params.current_bin);
        if(res_current.first){
            intervals.push_back(res_current.second.first);
            intervals.push_back((res_current.second.second + res_current.second.first) / 2.);
            intervals.push_back((res_current.second.second + res_current.second.first) / 2.);
            intervals.push_back(res_current.second.second);
            weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));
            weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));

            length_same = std::abs(res_current.second.first - res_current.second.second) /2;
        }
        else{
            std::cout << "WTF  [" << startingConf->current_move_params.current_bin.first << "," << startingConf->current_move_params.current_bin.second << "]  " <<
                         d1 << " " << d2 << " " << e0 << std::endl;
        }


        if(startingConf->current_move_params.down){
            auto res_down = get_interval(d1,d2,e0,startingConf->current_move_params.bin_down);
            if(res_down.first){

                if( (res_down.second.first < intervals[1] && intervals[0] * intervals[1] < 0) || (res_down.second.first > intervals[1] && intervals[2] * intervals[3] < 0)){
                    /*intervals.push_back(res_down.second.first);
                intervals.push_back(res_down.second.second);
                weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));*/
                    if(res_down.second.first < intervals[1]){
                        intervals.push_back((res_down.second.second + res_down.second.first) / 2.);
                        intervals.push_back(res_down.second.second);
                    }
                    else{
                        intervals.push_back(res_down.second.first);
                        intervals.push_back((res_down.second.second + res_down.second.first) / 2.);
                    }
                    //weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));

                    double length_down = std::abs(res_down.second.first - res_down.second.second)/2.;
                    //double weight_down_ = startingConf->current_move_params.down_bin_density;
                    //double weight_same_ = startingConf->current_move_params.current_bin_density;
                    double weight_down_ = startingConf->current_move_params.current_bin_density;// startingConf->current_move_params.cone_distribution_down.get_cone_proportion();
                    double weight_same_ = startingConf->current_move_params.down_bin_density;
                    double tot = weight_down_*length_down + weight_same_*length_same;
                    //std::cout << "tot down " << tot << " " << weight_down_ << " "  << weight_same_;
                    if(std::isnan(tot) || std::isnan(weight_down_) || std::isnan(weight_same_) || tot == 0 || std::isnan(weight_down)){
                        std::cout << " NAN down" << tot << " " << weight_down_ << " " << weight_same_ << std::endl;
                    }
                    weight_down = 0.5 * weight_down_ / tot;
                    weight.push_back(weight_down);
                    if(res_down.second.first < intervals[1])
                        weight[0] = 0.5 * weight_same_ / tot;
                    else
                        weight[1] = 0.5 * weight_same_ / tot;
                    //std::cout << weight_down << std::endl ;
                    weight_same = 0.5 * weight_same_ / tot;
                }
            }
            /*else{
                //find minimum:
                //e(h) = e0 + d1 h + d2/2 h^2
                //e'(h) = d1 + d2*h
                //e' = 0 eq h = -d1/d2
                double h = -d1/d2;
                double e_min = e0 + d1*h + d2/2*h*h;
                std::pair<double,double> min_bin = {e_min + 0.1*(e_min - startingConf->current_move_params.current_bin.first),
                                                    e_min - 0.1*(e_min - startingConf->current_move_params.current_bin.second)};
                auto res_down_2 = get_interval(d1,d2,e0,min_bin);
                if(res_down_2.first){
                    intervals.push_back(res_down_2.second.first);
                    intervals.push_back(res_down_2.second.second);
                    weight.push_back(1);
                }
                else{
                    std::cout << "d ";
                }
            }*/
        }

        if(startingConf->current_move_params.up){
            auto res_up = get_interval(d1,d2,e0,startingConf->current_move_params.bin_up);
            if(res_up.first){

                if( (res_up.second.first < intervals[1] && intervals[0] * intervals[1] < 0) || (res_up.second.first > intervals[1] && intervals[2] * intervals[3] < 0)){
                    /*intervals.push_back(res_up.second.first);
                intervals.push_back(res_up.second.second);
                weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));*/
                    if(res_up.second.first < intervals[1]){
                        intervals.push_back((res_up.second.second + res_up.second.first) / 2.);
                        intervals.push_back(res_up.second.second);
                    }
                    else{
                        intervals.push_back(res_up.second.first);
                        intervals.push_back((res_up.second.second + res_up.second.first) / 2.);
                    }
                    double length_up = std::abs(res_up.second.first - res_up.second.second)/2.;
                    //double weight_up_ = startingConf->current_move_params.up_bin_density;
                    //double weight_same_ = startingConf->current_move_params.current_bin_density;
                    double weight_up_ = startingConf->current_move_params.current_bin_density;// startingConf->current_move_params.cone_distribution_down.get_cone_proportion();
                    double weight_same_ = startingConf->current_move_params.up_bin_density;
                    double tot = weight_same_*length_same + weight_up_*length_up;
                    //std::cout << " tot up " << tot << " " << weight_up_ << " "  << weight_same_;
                    weight_up = 0.5 * weight_up_ / tot;
                    weight.push_back(weight_up);
                    if(std::isnan(tot) || std::isnan(weight_up_) || std::isnan(weight_same_) || tot == 0 || std::isnan(weight_up)){
                        std::cout << " NAN up" << tot << " " << weight_up_ << " " << weight_same_ << std::endl;
                    }
                    if(res_up.second.first < intervals[1])
                        weight[0] = 0.5 * weight_same_ / tot;
                    else
                        weight[1] = 0.5 * weight_same_ / tot;
                    //std::cout << weight_up << std::endl;
                    /*if(weight_same > 0){
                    weight_same += 0.5 * weight_same_ / tot;
                    weight_same = weight_same/2.;
                }
                else{
                    weight_same += 0.5 * weight_same_ / tot;
                }*/
                }
            }
            /*else{
                //find minimum:
                //e(h) = e0 + d1 h + d2/2 h^2
                //e'(h) = d1 + d2*h
                //e' = 0 eq h = -d1/d2
                double h = -d1/d2;
                double e_min = e0 + d1*h + d2/2*h*h;
                std::pair<double,double> min_bin = {e_min + 0.1*(e_min - startingConf->current_move_params.current_bin.first),
                                                    e_min - 0.1*(e_min - startingConf->current_move_params.current_bin.second)};
                auto res_up_2 = get_interval(d1,d2,e0,min_bin);
                if(res_up_2.first){
                    intervals.push_back(res_up_2.second.first);
                    intervals.push_back(res_up_2.second.second);
                    weight.push_back(1);
                }
                else{
                    std::cout << "u ";
                }
            }*/
        }
        //std::cout << weight_same << std::endl;
        //if(weight_same > 0)
        //weight[0] = weight_same;

        //std::piecewise_constant_distribution<double> distrib(intervals.begin(),intervals.end(),weight.begin());
        //return distrib;
        //std::cout << std::endl;

        for(int i = 0; i < weight.size();i++){
            if(std::isnan(weight[i])){
                std::cout << "NAN" << i << std::endl;
                std::cout << weight_down << " " << weight_same << " " <<weight_up << std::endl;
            }
        }
        return {intervals,weight};
    }

    bool is_direction_in_cone(const std::array<double,2>& cone_dir,double cone_angle){
        double dot_cone_direction = 0;
        for(int i = 0; i < direction.size();i++){
            dot_cone_direction += direction[i] * cone_dir[i];
        }
        double angle = std::acos(dot_cone_direction);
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

            bool is_in_cone = is_direction_in_cone(conf->grad,conf->current_move_params.cone_distribution.get_angle());
            double cone_ratio = conf->current_move_params.cone_distribution.get_cone_proportion();
            /*double gauss_sd = conf->current_move_params.radius;
            double cone_ratio = conf->current_move_params.cone_distribution.get_cone_proportion();
            double proba_exploration = 0.1; // what is the probability of exploring the state space using the gaussian?
            double proba_sphere = 0.3;
            double proba_cone = 0.6;*/

            return is_in_cone*proba_cone/cone_ratio + proba_sphere;
        }
        else{

            /*double gauss_sd = conf->current_move_params.radius;
            double proba_exploration = 0.1; // what is the probability of exploring the state space using the gaussian?
            double proba_sphere = 0.9;*/

            return 1;//proba_sphere;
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
                prob_interval = weights[i];//1./num_intervals / (intervals[2*i+1]-intervals[2*i]);
            prob_tot += weights[i]* std::abs(intervals[2*i+1]-intervals[2*i]);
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

        return get_proba_of_direction(conf) * ( (1 - proba_exploration) * proba_from_intervals(intervals,weights,distance) + proba_exploration * prob_gauss );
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

        std::pair<std::vector<double>,std::vector<double>> new_distrib_params = generate_distribution(newConformation);
        std::pair<std::vector<double>,std::vector<double>> old_distrib_params = generate_distribution(startingConf);//TODO remove,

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
        }
        std::cout << std::endl;*/

        double proba_return = probability_of_move(-dist_last_move,new_distrib_params.first,new_distrib_params.second,newConformation);
        /*if( std::abs(startingConf->current_move_params.current_bin_density/newConformation->current_move_params.current_bin_density - 1)> 0.01)
            std::cout << "metropolis " << proba_return / proba_last_move << " ratio "
                      << startingConf->current_move_params.current_bin_density/newConformation->current_move_params.current_bin_density
                      << " tot " << startingConf->current_move_params.current_bin_density/newConformation->current_move_params.current_bin_density * proba_return / proba_last_move
                      << std::endl <<std::endl;*/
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
        std::pair<std::vector<double>,std::vector<double>> distrib_params = generate_distribution(startingConf);

        std::bernoulli_distribution bernoulli(proba_exploration);

        bool use_exploration = bernoulli(rng);

        if(use_exploration){
            //std::cout << "use exploration" << std::endl;
            double gauss_sd = startingConf->current_move_params.radius;
            std::normal_distribution<> gaussian(0,gauss_sd);
            dist = gaussian(rng);
            use_gauss = true;
        }
        else{

            //this is dumb, optimize this some day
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
            dist = prob_distrib(rng);

        }

        //ecjking error
        if(std::abs(dist) > 1 || std::isnan(dist)){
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
        }

        //last step is to compute the probability of the dist we just computed for metropolis-hasting correction
        proba_last_move = probability_of_move(dist,distrib_params.first,distrib_params.second,startingConf);
        dist_last_move = dist;

        //compute new comfomation position and gradient
        for (int i = 0; i < startingConf->data.size(); i++){
            newConformation->data[i] = startingConf->data[i] + dist * direction[i];
        }
        newConformation->compute_energy();


        //final step: compute metropolis correction
        //std::pair<std::vector<double>,std::vector<double>> new_distrib_params = generate_distribution(newConformation);
        //newConformation->metropolis_correction = probability_of_move(-dist,new_distrib_params.first,newConformation) / proba_last_move;
        //std::cout << probability_of_move(-dist,new_distrib_params.first,newConformation) << " " << proba << std::endl;

        //==================================================================================================================
        //this is for stats for adaptivity
        //sucess? check if point is in on of the bins

        newConformation->current_move_params.cone_down = false;
        if(!use_exploration && used_cone){
            std::vector<double> intervals = distrib_params.first;
            //we are using the cone, study the metropolis correction
            if(dist > intervals[2] && dist < intervals[3]){
                newConformation->current_move_params.cone_down = true;
                newConformation->current_move_params.cone_down_metropolis = newConformation->metropolis_correction;
            }
        }

        std::vector<double> intervals = distrib_params.first;
        if(use_gauss){
            newConformation->current_move_params.sucess = true;
            newConformation->current_move_params.try_same = false;
            newConformation->current_move_params.try_up = false;
            newConformation->current_move_params.try_down = false;
        }
        else{
            newConformation->current_move_params.sucess = false;
            double e = newConformation->energy;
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

            if(intervals.size() == 6){

                /*std::cout << "[" << startingConf->current_move_params.bin_down.first << "," << startingConf->current_move_params.bin_down.second << "]  ";
                                            std::cout << "[" << startingConf->current_move_params.current_bin.first << "," << startingConf->current_move_params.current_bin.second << "]  " ;
                                            std::cout << "[" << startingConf->current_move_params.bin_up.first << "," << startingConf->current_move_params.bin_up.second << "]  " << e <<std::endl;
                std::cout << "intervals [ " << intervals[0] << "," << intervals[1] << "]  [" << intervals[2] << "," << intervals[3] << "]  [" << intervals[4] << "," << intervals[5]<<"]"<<std::endl;

                char a;
                std::cin >> a;*/

                if(dist > intervals[0] && dist < intervals[1]){
                    newConformation->current_move_params.try_same = true;
                    if(e > startingConf->current_move_params.current_bin.first && e < startingConf->current_move_params.current_bin.second){
                        newConformation->current_move_params.sucess_same = true;
                    }
                }
                if(dist > intervals[2] && dist < intervals[3]){
                    newConformation->current_move_params.try_down = true;
                    if(e > startingConf->current_move_params.bin_down.first && e < startingConf->current_move_params.bin_down.second){
                        newConformation->current_move_params.sucess_down = true;
                    }
                    else{

                    }
                }

                if(dist > intervals[4] && dist < intervals[5]){
                    newConformation->current_move_params.try_up = true;
                    if(e > startingConf->current_move_params.bin_up.first && e < startingConf->current_move_params.bin_up.second){
                        newConformation->current_move_params.sucess_up = true;
                    }
                    else{
                        /*std::cout << "[" << startingConf->current_move_params.bin_down.first << "," << startingConf->current_move_params.bin_down.second << "]  ";
                                                                        std::cout << "[" << startingConf->current_move_params.current_bin.first << "," << startingConf->current_move_params.current_bin.second << "]  " ;
                                                                        std::cout << "[" << startingConf->current_move_params.bin_up.first << "," << startingConf->current_move_params.bin_up.second << "]  " << e <<std::endl;
                                            std::cout << "intervals [ " << intervals[0] << "," << intervals[1] << "]  [" << intervals[2] << "," << intervals[3] << "]  [" << intervals[4] << "," << intervals[5]<<"]"<<std::endl;

                                            char a;
                                            std::cin >> a;*/
                    }
                }
            }
        }
        newConformation->current_move_params.num_interval = intervals.size()/2;
    }


    double proba_last_move = 0;
    double dist_last_move = 0;

    double proba_sphere = 0.6;
    double proba_cone = 0.4;

    bool used_cone = false;//internal state for stats

    double proba_exploration = 0.01;


    std::array<double,2> internal_pos;

    std::array<double,2> direction;

private:
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)
};


template <class energy_function>
class Physical_System_2D_Fast{
public:

    class Physical_Conformation{
    public:

        void compute_energy(){
            energy_function fun;
            energy = fun.get_value(data);
            grad = fun.get_grad(data);
        }

        std::array<double,2> get_grad()const{
            return grad;
        }

        double get_energy() const{
            return energy;
        }

    public:
        std::array < double, 2 > data;
        double energy;
        std::array<double,2> grad;
    };

    typedef Move_Set_Hess_2<Physical_Conformation,energy_function> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        double radius;
    };

private:
    Move_Set move_set;

public:

    Physical_System_2D_Fast(Initial_Parameters parameters):
        move_set()
    {
    }

    bool check_boundary_condition_fast(const Conformation* const pt){
        return pt->data[0] > 0 && pt->data[0] < 1 &&pt->data[1] > 0 && pt->data[1] < 1;
        return true;
    }

    //!
    //! \brief check_boundary_condition_slow we do nothing more than with fast as the boundary condition is trivial here
    //! \param pt
    //! \return
    //!
    bool check_boundary_condition_slow(const Conformation* const pt){
        return true;
        bool a = pt->data[0] > 0 && pt->data[0] < 1 &&pt->data[1] > 0 && pt->data[1] < 1;
        return pt->data[0] > 0 && pt->data[0] < 1 &&pt->data[1] > 0 && pt->data[1] < 1;
    }

    void get_starting_sample(Conformation* conf){
        conf->data[0] = 0.5;
        conf->data[1] = 0.5;
        conf->compute_energy();
    }

    /*void get_constrained_conformation(const Conformation* const startingConf, Conformation* const newConformation){
        move_set.generate_conformation(startingConf,newConformation);

        //TODO:debug rollback
        while(!check_boundary_condition(newConformation)){
            move_set.generate_conformation(startingConf,newConformation);
        }
    }*/

    Move_Set& get_move_set(){
        return move_set;
    }

    //used to restore intrnal states of move sets to get thparameters.radiuse same sequence of points generated
    void set_move_set(const Move_Set& move_set_){
        move_set = move_set_;
    }
};

//typedef Physical_System_2D < example_energy> Physical_System_2D_1;

typedef Physical_System_2D_Fast<example_energy_2> Physical_System_2D_Hess_Fast;




#endif
