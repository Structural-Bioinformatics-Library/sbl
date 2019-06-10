#ifndef CURVATURE_MOVE_SET_H
#define CURVATURE_MOVE_SET_H

#include <SBL/CSB/Cone_Distribution.hpp>
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Eigenvalues>
#include <list>

template <class Physical_Conformation>
class Curvature_Move_Set{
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



    void gramm_schmidt(Eigen::MatrixXd& M, unsigned int max_rank){
        //M.cols();
        for(int i = 1; i < max_rank; i++){
            for(int j = 0; j < i; j++){
                M.col(i) -= M.col(j).dot(M.col(i)) * M.col(j);
            }
            M.col(i) = M.col(i) / M.col(i).norm();
        }
    }


    void compute_surfaces(Conformation* conf){

        Eigen::MatrixXd H = conf->get_hessian();

        //copies and new might happen here.... .... .... .... TODO: optimize?
        eigen = Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(H);

        auto g = conf->get_grad();

        double e = conf->get_energy();

        ellipse_center = conf->get_data();

        E0 = e;

        double epsilon = 0.001;

        auto g_ = g;

        std::vector<unsigned int> base_list;
        std::vector<unsigned int> curv_list;

        non_zero_eigen_values.clear();

        //TODO: do something with negative eigenvalues?
        for(int i = 0; i < dim; i++){

            if(eigen.eigenvalues()[i] < epsilon){
                base_list.push_back(i);
            }
            else{
                double gi = g.dot(eigen.eigenvectors().col(i));
                ellipse_center += - gi / eigen.eigenvalues()[i] * eigen.eigenvectors().col(i);
                E0 += - 0.5 * gi*gi / eigen.eigenvalues()[i];
                g_ -= gi*eigen.eigenvectors().col(i);
                curv_list.push_back(i);
                non_zero_eigen_values.push_back(eigen.eigenvalues()[i]);
            }
        }


        Eigen::MatrixXd M(dim,dim);
        for(int i = 0; i < base_list.size();i++){
            M.col(i) = eigen.eigenvectors().col(base_list[i]);
        }

        if(g_.norm() > 0){
            g_ = g_/g_.norm();
            for(int i =0; i < base_list.size();i++){
                double dot = g_.dot(M.col(i));
                double diff = std::abs( dot - 1);
                if(diff < 0.0000001 ){ //TODO: change this?
                    auto a = M.col(0);
                    M.col(0) = g_;
                    M.col(i) = a;
                    break;
                }
            }
        }

        gramm_schmidt(M,base_list.size());

        for(int i = base_list.size(); i < dim; i++){
            M.col(i) = eigen.eigenvectors().col(curv_list[i]);
        }

        Basis = M;//TODO:remove copy?

    }


    double project_on_ellipsoid(std::vector<double>& move){

    }

    double sample_point_in_surface(Conformation* conf, Conformation* new_conf,std::pair<double,double> bin,int num_steps){//Eigen::VectorXd& pt){

        Eigen::VectorXd rand_vec(dim);
        for(int i = 0; i < dim; i++){
            rand_vec(i) = 0;
        }


        //first compute the 'useless' dim move (these dim are orthogonal to the gradient and have no curvature)
        double radius = 1;
        std::normal_distribution<double> normal_dist(0,radius);

        for(int i = 1; i < dim - non_zero_eigen_values.size(); i++){
            double r = normal_dist(rng);
            rand_vec += r * Basis.col(i);
        }

        if(non_zero_eigen_values.size() < dim){
            std::cout << "zero eigenvalues non handled atm" << std::endl;
            return -1;
        }

        std::vector<double> move(non_zero_eigen_values.size());
        double proba_move_ellipse = 1;

        for (int i = 0; i < move.size(); i++){
            move = normal_dist(rng);
        }

        proba_move_ellipse = proba_move_ellipse * project_on_ellipsoid(move);

        return proba_move;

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

            proba_last_move = 1./sample_point_in_surface(startingConf,newConformation,bin_to_sample,1000);///num_possible_bin;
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

    Eigen::MatrixXd Basis;

    std::vector<double> non_zero_eigen_values;

    double radius;

    Eigen::VectorXd internal_pos;

    double proba_last_move;

    std::mt19937 rng;

};

template<class Energy_Calculator>
class Curvature_Physical_System_Surface{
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

    typedef Curvature_Move_Set<Physical_Conformation> Move_Set;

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

    Curvature_Physical_System_Surface() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Curvature_Physical_System_Surface(Initial_Parameters parameters)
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

#endif // CURVATURE_MOVE_SET_H
