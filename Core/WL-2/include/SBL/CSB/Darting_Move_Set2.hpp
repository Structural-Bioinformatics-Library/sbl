#ifndef DARTING_MOVE_SET_HPP
#define DARTING_MOVE_SET_HPP

#include <algorithm>
#include <vector>

#include <eigen3/Eigen/Dense>

#include "Cone_Distribution.hpp"









struct Darting_Move_Params{

};


struct Darting_Move_Stats{

    bool move_set_used = false;
    double p_xy;
    double p_yx;
    //int staring_min;
    int ending_min;
};



//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================

class Darting_Move_Set_Controller{
public:

    struct Parameters{

    };

    class Move_Set_Controller_Data{
    public:

        double accepted;
        double tried;
        double out;

        double p_xy;
        double p_yx;
    };


    Darting_Move_Set_Controller() = default;

    Darting_Move_Set_Controller(Parameters params):controller_params(params){}

    Darting_Move_Params get_move_params(auto& x,auto& data_interface){

        Darting_Move_Params params;

        return params;
    }

    void update_parameters_before_move(auto& current_ds_conformation,auto& next_ds_conformation,auto& WL_DS_Interface,auto& move_set,auto* physical_system){

    }

    std::vector<int> update_parameters(auto& WL_DS_Interface){

        std::vector<int> bins_to_split;

        if(WL_DS_Interface.get_num_steps() % 10000 == 0){
            int tot = 0;
            for (int i = 0; i < WL_DS_Interface.get_number_of_bins(); i++){
                tot += WL_DS_Interface.get_ms_bin_info(i).accepted;
                std::cout << i << " tried " << WL_DS_Interface.get_ms_bin_info(i).tried << " accepted " << WL_DS_Interface.get_ms_bin_info(i).accepted
                          << " ratio " << WL_DS_Interface.get_ms_bin_info(i).accepted/WL_DS_Interface.get_ms_bin_info(i).tried
                          << " out " << WL_DS_Interface.get_ms_bin_info(i).out << std::endl;
            }
            std::cout << "total number of jumps: " << tot << std::endl;

        }

        return bins_to_split;
    }

    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, Darting_Move_Stats& move_stats,
                     auto& data_interface){

        if(move_stats.move_set_used){
            /*if(boundary_check)
                std::cout << "new bin index " << newpt.bin_index << " old bin index " << oldpt.bin_index << "\n";
            else
                std::cout << "new bin index " << "-1" << " old bin index " << oldpt.bin_index << "\n";*/
            data_interface.get_ms_bin_info(oldpt.bin_index).tried += 1;
            if(accepted)
                data_interface.get_ms_bin_info(oldpt.bin_index).accepted += 1;
            if(!boundary_check){
                std::cout << "out " << newpt.energy << std::endl;
                data_interface.get_ms_bin_info(oldpt.bin_index).out += 1;
            }
            else{
                double a = 0;
            }
        }
    }

    void reset_bin_info(Move_Set_Controller_Data& move_set_data){
        move_set_data.accepted = 0;
        move_set_data.tried = 0;
        move_set_data.out = 0;
    }

private:
    Parameters controller_params;
};


//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================


double dist(std::vector<double>&a ,std::vector<double>& b){
    double d = 0;
    for(int i = 0; i <a.size(); i++){
        d += (a[i]-b[i])*(a[i]-b[i]);
    }
    return std::sqrt(d);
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

//Physical conformation needs a function get_grad, compute_energy and get_energy and a member data
//TODO: get_hess?
template <class Conformation>
class Darting_Move_Set{
public:

    typedef std::vector<double> Data_Type;
    typedef double Float_Type;

    typedef Darting_Move_Params Move_Params;
    using Move_Stats = Darting_Move_Stats;

    struct Parameters{
        std::vector<std::vector<double>> minimas;
        std::vector<int> coord_to_remove;
        double threshold;
        double min_eigenvalue = 10;
    };

public:

    Darting_Move_Set() = default;

    Darting_Move_Set(auto* physical_system,Parameters params):
    coord_to_remove(params.coord_to_remove),threshold(params.threshold),rng(std::random_device{}()),min_eigenvalue(params.min_eigenvalue),minimas(params.minimas){
        Conformation conf;
        physical_system->get_starting_sample(&conf);

        dim = conf.get_data().size() - coord_to_remove.size();
        u.resize(dim);

        for(int i =0; i < conf.get_data().size();i++){
            if(std::find(coord_to_remove.begin(),coord_to_remove.end(),i) == coord_to_remove.end())
                coordinates_map.push_back(i);
        }

        minimas_eig.resize(params.minimas.size());
        for(int i = 0; i < params.minimas.size();i++){
            for(int j = 0; j < params.minimas[i].size(); j++){
                conf.get_data()[j] = params.minimas[i][j];
            }

            physical_system->compute_energy(&conf);
            physical_system->compute_hessian(&conf);

            auto H = conf.get_hessian();
            //remove useless coordinates from hessian
            for(int i =0; i < coord_to_remove.size();i++){
                removeColumn(H,i);
                removeRow(H,i);
            }

            minimas_Hessian.push_back(H);
            minimas_grad.push_back(conf.get_grad());
            minimas_E.push_back(conf.get_energy());
            minimas_eig[i].compute(H);

            std::cout << " minima " << i << " energy " << conf.get_energy() << std::endl;
        }
    }


    void update_pos(Conformation* const C, double lambda,int min){
        for(int i = 0; i < dim; i++){
            C->get_data()[coordinates_map[i]] = minimas[min][coordinates_map[i]] + u[i] * lambda;
        }
    }

    double line_search(int min,double T_E,Conformation* const C,auto* physical_system){
        //TODO: first guess using hessian?

        //std::cout << "line search T_E" << T_E << "\n" ;
        double a = 0;
        double b = 1;

        update_pos(C,b,min);
        physical_system->compute_energy(C);
        //std::cout << " b " << C->get_energy() << std::endl;

        while(C->get_energy() < T_E){
            b += 1;
            update_pos(C,b,min);
            physical_system->compute_energy(C);
            //std::cout << " b " << C->get_energy() << " " << b << std::endl;
        }


        double eps = 0.00001;
        double c = (b+a)/2.;
        update_pos(C,c,min);
        physical_system->compute_energy(C);
        //std::cout << " c " << C->get_energy() << std::endl;

        while(std::abs(C->get_energy() - T_E) > eps){
            if(C->get_energy() > T_E){
                b = c;
            }
            else{
                a = c;
            }
            c = (b+a)/2.;
            update_pos(C,c,min);
            physical_system->compute_energy(C);
            //std::cout << " c " << C->get_energy() << std::endl;
            //std::cout << a << " " << b << " " << c << std::endl;
        }
        return c;
    }


    void rescale_vector(std::vector<double>& v,int min){
        std::vector<double> h(dim);
        for(int i = 0; i < dim; i++){
            h[i] = 0;
            for(int j = 0; j < dim; j++){
                h[i] += v[j] * minimas_eig[min].eigenvectors().col(i)[j];
            }
        }
        for(int i = 0; i < dim; i++){
            v[i] = 0;
        }
        for(int i = 0; i < dim; i++){
            for(int j = 0; j < dim; j++){
                v[j] += h[i]*minimas_eig[min].eigenvectors().col(i)[j] / std::sqrt(minimas_eig[min].eigenvalues()[i]);
            }
        }
    }

    double get_deltaE(Conformation* const conf, auto* physical_system){
        int closest_min = get_closest_min(conf);
        double deltaE = conf->get_energy() - minimas_E[closest_min];
        return deltaE;
    }

    std::pair<double,Darting_Move_Stats> generate_conformation(Conformation* const start, Conformation* const end,Move_Params& move_params, auto* physical_system){


        //std::cout << "slurp " << std::endl;
        int closest_min = get_closest_min(start);
        //std::cout << "min " << closest_min << std::endl;
        //first choose a minima to jump to
        std::uniform_int_distribution<int> minima_distrib(0,minimas.size() - 1);
        int min_index = minima_distrib(rng);


        //REMOVE
        //min_index = closest_min;

        //then pick a random direction
        Distribution_Sphere_Uniform<std::vector<double>> S(dim,1);
        S(rng,u);
        rescale_vector(u,min_index);
        //std::cout << "rescaled " << std::endl;

        //pick a target energy
        double deltaE = start->get_energy() - minimas_E[closest_min];
        if(deltaE < 0){
            std::cout << "BUUUUG";
        }
        double eps = 0.001;
        double a = std::max(minimas_E[min_index],minimas_E[min_index] + deltaE -eps);
        double b = minimas_E[min_index] + eps +deltaE;
        std::uniform_real_distribution e_distrib(a,b);
        double T_E = e_distrib(rng);

        /*double d = 0;
        for(int i = 0; i < dim; i++){
            u[i] = start->get_data()[i]  -minimas[min_index][i];
            d = u[i] * u[i];
        }
        d = std::sqrt(d);
        for(int i = 0; i < dim; i++){
            u[i] = u[i]/d;
        }*/

        //do a line search from the choosen local minima
        //std::cout << "ls" << std::endl;
        double lambda = line_search(min_index,T_E,end,physical_system);
        /*std::cout << "lambda  " << lambda << std::endl;
        double d2 = dist(end->get_data(),minimas[min_index]);
        double d1 = dist(start->get_data(),minimas[closest_min]);
        std::cout << "d1 " << d1 << " d2 " << d2 << std::endl;

        Eigen::VectorXd Xstart(dim);
        for(int i = 0; i < dim; i++){
            Xstart(i) = start->get_data()[coordinates_map[i]] - minimas[closest_min][coordinates_map[i]];
        }
        double de1 = 0;
        for(int i = 0; i < dim; i++){
            de1 += std::pow(Xstart.dot(minimas_eig[closest_min].eigenvectors().col(i)),2) * minimas_eig[closest_min].eigenvalues()[i];
        }
        std::cout << "de1 " << de1 << std::endl;

        Eigen::VectorXd Xend(dim);
        for(int i = 0; i < dim; i++){
            Xend(i) = end->get_data()[coordinates_map[i]] - minimas[min_index][coordinates_map[i]];
        }
        double de2 = 0;
        for(int i = 0; i < dim; i++){
            de2 += std::pow(Xend.dot(minimas_eig[min_index].eigenvectors().col(i)),2) * minimas_eig[min_index].eigenvalues()[i];
        }
        std::cout << "de1 " << std::sqrt(de1) << " de2 " << std::sqrt(de2) << std::endl;*/


        //std::cout << "E " << end->get_energy() << " " << start->get_energy() << std::endl;

        //std::cout << "olde " << e << " e " << newe << " true lavel " << minimas[min_index].get_energy_level(newConformation->get_data()) << " -- ";
        //physical_system->compute_energy(newConformation);
        double proba = get_move_probability(start,end,move_params,physical_system);
        //double proba_return = get_move_probability(end,start,move_params,physical_system);
        //std::cout << "P " << proba << " " << proba_return << " " << proba/proba_return << std::endl;
       // double proba = 1.;///std::pow(lambda,dim);

        Move_Stats move_stats;
                 return {proba,move_stats};
    }

    double get_move_probability(Conformation* const start, Conformation* const end,Move_Params params, auto* physical_system){

        double proba = 0;

        int closest_min = get_closest_min(start);
        double deltaE = start->get_energy() - minimas_E[closest_min];

        //TODO: true?
        int min_index = get_closest_min(end);

        //for(int k = 0; k < minimas.size(); k++){
        double eps = 0.001;
        double a = std::max(minimas_E[min_index],minimas_E[min_index] + deltaE -eps);
        double b = minimas_E[min_index] + eps +deltaE;
        if(a < end->get_energy() && end->get_energy() < b){
            /*double dotprod = 0;
            double lambda = 0;
            for(int i = 0; i < dim; i++){
                double v = end->get_data()[i] - minimas[k][i];
                dotprod += v* end->get_grad()[i];
                lambda += v*v;
            }
            lambda = std::sqrt(lambda);*/

            Eigen::VectorXd Xend(dim);
            Eigen::VectorXd gradvec(dim);
            for(int i = 0; i < dim; i++){
                Xend(i) = end->get_data()[coordinates_map[i]] - minimas[min_index][coordinates_map[i]];
                gradvec(i) = end->get_grad()[coordinates_map[i]];
            }
            double de2 = 0;
            for(int i = 0; i < dim; i++){
                de2 += std::pow(Xend.dot(minimas_eig[min_index].eigenvectors().col(i)),2) * minimas_eig[min_index].eigenvalues()[i];
            }
            double lambda = std::sqrt(de2);

            //double dotprod = gradvec.dot(minimas_Hessian[min_index]*Xend);
            double dotprod = gradvec.dot(Xend);
            double change_coord_factor = 1;
            for(int i = 0; i < dim; i++){
                change_coord_factor *= std::sqrt(minimas_eig[min_index].eigenvalues()[i]);
            }
            //std::cout << "lambda " << lambda << " dotprod " << dotprod << std::endl;

            proba += std::abs(dotprod)/std::pow(lambda,dim)/(b-a)*change_coord_factor;
        }
        //}

        return proba;
    }

    double get_energy_level(Conformation* const conf,int min){
        double e = 0;
        for(int i = 0; i < dim; i++){

        }
    }

    int get_closest_min(Conformation* const conf){
        double min_d = dist(conf->get_data(),minimas[0]);
        int index = 0;
        for(int i = 1; i < minimas.size(); i++){
            double d = dist(conf->get_data(),minimas[i]);
            if(d < min_d){
                min_d = d;
                index = i;
            }
        }
        //std::cout min_E
        return index;
    }


public:

    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

public:
    //Parameters params;
    std::vector<std::vector<double>> minimas;
    std::vector<std::vector<double>> minimas_grad;
    std::vector<Eigen::MatrixXd> minimas_Hessian;
    std::vector<Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>> minimas_eig;
    std::vector<double> minimas_E;
    std::vector<int> coord_to_remove;
    double threshold;
    double min_eigenvalue;
    int dim;
    std::vector<int> coordinates_map;

    std::vector<double> u;
};


//template <class Conformation>
class Darting_Move_Set_Traits{
public:

    template<class Conformation>
    using Move_Set = Darting_Move_Set<Conformation>;

    template<class Conformation>
    using Controller = Darting_Move_Set_Controller;
};

#endif
