#ifndef SURFACE_MOVE_SET_HPP
#define SURFACE_MOVE_SET_HPP


#include <SBL/CSB/Cone_Distribution.hpp>
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Eigenvalues>

template <class Physical_Conformation>
class Surface_Move_Set{
public:

    //TODO remove garbage parameters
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
    void compute_surfaces(Conformation* conf){

        Eigen::MatrixXd H = conf->get_hessian();

        //copies and new might happen here.... .... .... .... TODO: optimize?
        eigen = Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(H);

        auto g = conf->get_grad();

        double e = conf->get_energy();

        ellipse_center = conf->get_data();

        E0 = e;
        //TODO: check if an eigenvalue is 0
        for(int i = 0; i < dim; i++){
            double gi = g.dot(eigen.eigenvectors().col(i));
            ellipse_center += - gi / eigen.eigenvalues()[i] * eigen.eigenvectors().col(i);
            E0 += - 0.5 * gi*gi / eigen.eigenvalues()[i];
        }

    }

    double get_interesection_volume(int num_steps,std::pair<double,double> bin,Conformation* conf){
        //generate points in the ellipse
        double C0 = bin.first - E0;
        double C1 = bin.second - E0;

        if(C0 < 0) C0 = 0;
        if(C1 < 0) C1 = 0;


        double r0 = sqrt(C0);
        double r1 = sqrt(C1);

        if(r0 < r1){
            double a = r0;
            r0 = r1;
            r1 = a;
        }

        //r1 = r0 * min^(1/d))
        //(r1/r0)^d = min
        double min = std::pow(r1/r0,dim);
        std::uniform_real_distribution<double> unif_min1(min, 1);
        double r = r0 * std::pow(unif_min1(rng), 1./(double)dim);

        //to do that, first generate points in a ball
        std::normal_distribution<double> normal_dist(0,1);

        unsigned int num_trial = 0;
        unsigned int num_sampled = 0;

        do{
            double norm = 0;
            for (int i = 0; i < dim; i++) {
                internal_pos[i] = normal_dist(rng);
                norm += internal_pos[i] * internal_pos[i];
            }
            norm = std::sqrt(norm);

            internal_pos = internal_pos/norm * r;

            double debug_1 = internal_pos.norm();

            //then apply transformations
            for (int i = 0; i < dim; i++) {
                internal_pos[i] /= sqrt(eigen.eigenvalues()[i]/2);
            }
            double debug_2 = internal_pos.norm();
            internal_pos = eigen.eigenvectors()*internal_pos;
            internal_pos += ellipse_center;

            double debug_3 = internal_pos.norm();

            num_trial++;

        }while((conf->get_data() - internal_pos).norm() > radius); //finally, check if it's in the ball

        num_sampled++;
        for(int i = 0; i < num_steps; i++){
            double norm = 0;
            for (int i = 0; i < dim; i++) {
                internal_pos[i] = normal_dist(rng);
                norm += internal_pos[i] * internal_pos[i];
            }
            norm = std::sqrt(norm);

            internal_pos = internal_pos/norm * r;

            //then apply transformations
            for (int i = 0; i < dim; i++) {
                internal_pos[i] /= sqrt(eigen.eigenvalues()[i]/2);
            }
            internal_pos = eigen.eigenvectors()*internal_pos;
            internal_pos += ellipse_center;

            num_trial++;

            if((conf->get_data() - internal_pos).norm() < radius) num_sampled++;

        }

        double ratio = (double)num_sampled/(double)num_trial;
        double vol_ellipse = 1;
        for(int i = 0; i < dim; i++){
            vol_ellipse /= sqrt(eigen.eigenvalues()[i]);
        }
        vol_ellipse *= (std::pow(r0,dim) - std::pow(r1,dim));



        return ratio*vol_ellipse;
        //return vol_ellipse;
    }

    double sample_point_in_surface(Conformation* conf, Conformation* new_conf,std::pair<double,double> bin,int num_steps){//Eigen::VectorXd& pt){

        //generate points in the ellipse
        double C0 = bin.first - E0;
        double C1 = bin.second - E0;

        if(C0 < 0) C0 = 0;
        if(C1 < 0) C1 = 0;

        double r0 = sqrt(C0);
        double r1 = sqrt(C1);

        if(r0 < r1){
            double a = r0;
            r0 = r1;
            r1 = a;
        }

        //r1 = r0 * min^(1/d))
        //(r1/r0)^d = min
        double min = std::pow(r1/r0,dim);
        std::uniform_real_distribution<double> unif_min1(min, 1);
        double r = r0 * std::pow(unif_min1(rng), 1./(double)dim);

        //to do that, first generate points in a ball
        std::normal_distribution<double> normal_dist(0,1);

        unsigned int num_trial = 0;
        unsigned int num_sampled = 0;

        do{
            double norm = 0;
            for (int i = 0; i < dim; i++) {
                new_conf->get_data()[i] = normal_dist(rng);
                norm += new_conf->get_data()[i] * new_conf->get_data()[i];
            }
            norm = std::sqrt(norm);

            new_conf->get_data() = new_conf->get_data()/norm * r;

            double debug_1 = new_conf->get_data().norm();

            //then apply transformations
            for (int i = 0; i < dim; i++) {
                new_conf->get_data()[i] /= sqrt(eigen.eigenvalues()[i]/2);
            }
            double debug_2 = new_conf->get_data().norm();
            new_conf->get_data() = eigen.eigenvectors()*new_conf->get_data();
            new_conf->get_data() += ellipse_center;

            double debug_3 = new_conf->get_data().norm();

            num_trial++;

        }while((conf->get_data() - new_conf->get_data()).norm() > radius); //finally, check if it's in the ball

        num_sampled++;
        for(int i = 0; i < num_steps; i++){
            double norm = 0;
            for (int i = 0; i < dim; i++) {
                new_conf->get_data()[i] = normal_dist(rng);
                norm += new_conf->get_data()[i] * new_conf->get_data()[i];
            }
            norm = std::sqrt(norm);

            new_conf->get_data() = new_conf->get_data()/norm * r;

            //then apply transformations
            for (int i = 0; i < dim; i++) {
                new_conf->get_data()[i] /= sqrt(eigen.eigenvalues()[i]/2);
            }
            new_conf->get_data() = eigen.eigenvectors()*new_conf->get_data();
            new_conf->get_data() += ellipse_center;

            num_trial++;

            if((conf->get_data() - new_conf->get_data()).norm() < radius) num_sampled++;

        }

        /*if(bin.first < 0.05){
            double xx = 0;
            std::cout << (std::pow(r0,dim) - std::pow(r1,dim)) << " " << std::pow(r1,dim) << std::endl;
        }*/

        if(std::isnan(new_conf->get_data()[0])){
            std::cout << "nan";
        }

        /*if(num_sampled < 5000){
            std::cout << "precision small";
        }*/

        double ratio = (double)num_sampled/(double)num_trial;
        double vol_ellipse = 1;
        for(int i = 0; i < dim; i++){
            vol_ellipse /= sqrt(eigen.eigenvalues()[i]);
        }
        vol_ellipse *= (std::pow(r0,dim) - std::pow(r1,dim));

        return ratio*vol_ellipse;
        //return vol_ellipse;

    }

    void generate_conformation(Conformation* const startingConf, Conformation* const newConformation){

        std::bernoulli_distribution explore_dist(0.0);
        bool explore = false;
        if(explore_dist(rng)){
            explore = true;
            newConformation->get_data() = startingConf->get_data();
            std::normal_distribution<double> normal_dist(0,1);

            for(int i = 0; i < dim; i++){


                newConformation->get_data()[i] += 0.1 * normal_dist(rng);
            }
            newConformation->compute_energy();
        }
        else{
            compute_surfaces(startingConf);

            //choose which bin to sample
            std::pair<double,double> bin_to_sample;
            if(startingConf->current_move_params.down && startingConf->current_move_params.up){

                std::discrete_distribution<int> distribution {1,1,1};
                int a = distribution(rng);
                if(a == 0) bin_to_sample = startingConf->current_move_params.current_bin;
                if(a == 1) bin_to_sample = startingConf->current_move_params.bin_up;
                if(a == 2) bin_to_sample = startingConf->current_move_params.bin_down;
            }
            else{

                if(startingConf->current_move_params.down){

                    std::discrete_distribution<int> distribution {2,1};
                    int a = distribution(rng);
                    if(a == 0) bin_to_sample = startingConf->current_move_params.current_bin;
                    if(a == 1) bin_to_sample = startingConf->current_move_params.bin_down;
                }
                else if(startingConf->current_move_params.up){

                    std::discrete_distribution<int> distribution {2,1};
                    int a = distribution(rng);
                    if(a == 0) bin_to_sample = startingConf->current_move_params.current_bin;
                    if(a == 1) bin_to_sample = startingConf->current_move_params.bin_up;
                }
                else{

                    bin_to_sample = startingConf->current_move_params.current_bin;
                }
            }

            /*double num_possible_bin = 1;
            if(startingConf->current_move_params.down) num_possible_bin = num_possible_bin +1;
            if(startingConf->current_move_params.up) num_possible_bin = num_possible_bin +1;*/
            proba_last_move = 1/sample_point_in_surface(startingConf,newConformation,bin_to_sample,1000);///num_possible_bin;
            newConformation->compute_energy();

            if(newConformation->get_energy() <= 0 || newConformation->get_energy() >= 1){
                std::cout << "missed " << newConformation->get_energy() << " " << bin_to_sample.first << bin_to_sample.second << std::endl;
            }
            if(!explore){
                if(newConformation->get_energy() < bin_to_sample.first || newConformation->get_energy() > bin_to_sample.second){
                    std::cout << "missed " << newConformation->get_energy() << " " << bin_to_sample.first << bin_to_sample.second << std::endl;
                }
            }
        }
    }

    void compute_metropolis_correction(Conformation* const startingConf, Conformation* const newConformation){
        compute_surfaces(newConformation);
        /*double num_possible_bin = 1;
        if(newConformation->current_move_params.down) num_possible_bin = num_possible_bin +1;
        if(newConformation->current_move_params.up) num_possible_bin = num_possible_bin +1;*/
        double proba_return = 1/get_interesection_volume(1000,startingConf->current_move_params.current_bin,newConformation);///num_possible_bin;

        newConformation->metropolis_correction = proba_return/proba_last_move;
        if( startingConf->current_move_params.current_bin.first > 0.85){
            //std::cout << newConformation->current_move_params.current_bin.first << " " << newConformation->metropolis_correction << " " << proba_return << " " << proba_last_move << std::endl;

        }
        //return 1;
    }

    //TODO remve...
    double get_proba_cone(){return 0;}

    void set_dimension(unsigned int dim_){
        dim = dim_;
        internal_pos.resize(dim);
    }
    void set_radius(double radius_){radius = radius_;}

    Eigen::VectorXd ellipse_center;
    double E0;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen;
    unsigned int dim;

    double radius;

    Eigen::VectorXd internal_pos;

    double proba_last_move;

    std::mt19937 rng;

};

template<class Energy_Calculator>
class Default_Physical_System_Surface{
public:

    class Physical_Conformation{
    public:
        typedef Eigen::VectorXd Data_Type;
        typedef double Float_Type;

    private:
        Eigen::VectorXd data;
        Eigen::VectorXd grad;
        Eigen::MatrixXd Hessian;

    public:
        double energy;

    public:
        double get_energy() const {return energy;}
        Eigen::VectorXd& get_data(){return data;}
        const Eigen::VectorXd& get_data()const{return data;}

        Eigen::VectorXd& get_grad(){return grad;}
        const Eigen::VectorXd& get_grad()const {return grad;}

        //double* get_grad_as_C_array(){return grad.data();}

        Eigen::MatrixXd& get_hessian(){return Hessian;}

        void compute_energy(){
            Energy_Calculator::compute_energy(data,energy,grad,Hessian);
        }
    };

    typedef Surface_Move_Set<Physical_Conformation> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        unsigned int dimension;
        double radius; //used for exploration maybe? TODO check this!
        //double proba_exploration = 0.1;
        //double proba_cone = 0.1;
        //bool adaptative = false;
    };

public:

    Default_Physical_System_Surface() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Default_Physical_System_Surface(Initial_Parameters parameters)
    {
        move_set.set_dimension(parameters.dimension);
        move_set.set_radius(parameters.radius);
        //get_starting_sample(&move_set.conf_internal);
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

#endif // SURFACE_MOVE_SET_HPP
