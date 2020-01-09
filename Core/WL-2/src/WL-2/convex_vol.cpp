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
#include "convex_algos.h"


#include <eigen3/Eigen/Eigen>

template <int dim>
class Half_Sphere{
public:

    Half_Sphere(){}

    //only valid when inside the cube
    std::pair<double,double> get_intersection(const std::vector<double>& pt, const std::vector<double>& direction,bool cull = true){

        double eps = 0.00000001;//arbitrary...
        double t1 = -1000000000000;
        double t2 = 1000000000000;
        if(std::abs(direction[0]) > eps) {
            if(- pt[0]/direction[0] < 0)
                t1 = - pt[0]/direction[0];
            else
                t2 = - pt[0]/direction[0];
        }

        //don't go too far:
        double rmax = radius;
        if(cull){
            double rmax = rmax_sampling;
        }

        std::tuple<bool,double,double> res = intersection_sphere_line(pt,direction,rmax);
        if(t1 < std::get<1>(res)) t1 = std::get<1>(res);
        if(t1 > std::get<2>(res)) t1 = std::get<2>(res);
        if(t2 < std::get<1>(res)) t2 = std::get<1>(res);
        if(t2 > std::get<2>(res)) t2 = std::get<2>(res);

        if(t1 < t2) return {t1,t2};
        else return {t2,t1};
    }

    bool is_inside(const std::vector<double>& pt){

        double r = std::sqrt(dot(pt,pt));
        return (r < radius) && (pt[0] > 0);

    }

    double get_max_radius(){
        return radius;
    }

    //that's kindof dumb
    double get_min_radius(){
        return 0.5;
    }


    double get_volume(){
        return 0;
        //return std::pow(2*halfsize,dim);
    }

    double get_rmax_sampling(){return rmax_sampling;}

    void set_rmax_sampling(double rmax){rmax_sampling = rmax;}

    constexpr int get_dimension(){
        return dim;
    }

private:

    double rmax_sampling = 0;

    double radius = 1;
};


template <int dim>
class Isotropic_Simplex{
public:

    Isotropic_Simplex(){
        Eigen::MatrixXd x= Eigen::MatrixXd::Zero(dim,dim+1);
        for (int i = 0; i < dim; i++){
            //x(i,i)=sqrt(1-norm(x(:,i))^2);
            x(i,i) = std::sqrt(1 - std::pow(x.col(i).norm(),2));
            for (int j=i+1; j < dim+1; j++){
                //x(i,j)=(-1/dim-dot(x(:,i),x(:,j)))/x(i,i);
                x(i,j)=(-1./dim-x.col(i).dot(x.col(j)))/x(i,i);
            }
        }

        Eigen::MatrixXd vol_mat = Eigen::MatrixXd::Zero(dim,dim);
        for (int i = 1; i < dim+1; i++){
            vol_mat.row(i-1)=x.col(i)-x.col(0);
        }

        volume = std::pow(dim,dim)/std::tgamma(dim+1)*std::abs(vol_mat.determinant());

        A = x.transpose();
        b = Eigen::MatrixXd::Zero(dim+1,1);
        for(int i = 0; i < dim+1; i++){
            b(i,0) = 1;
        }

        /*%get the distances to each plane of P={x|Ax<=b}
        if ~isempty(K.A)
            dists = zeros(size(K.A,1),1);
            for i=1:size(dists,1)
                dists(i) = K.b(i)/norm(K.A(i,:));
            end
        else
            dists=1e10;
        end

        lower = 0;
        upper = 1;*/

        std::vector<double> dists(dim+1,0.);// = Eigen::MatrixXd::Zero(size(K.A,1),1);
        for (int i=0; i < dists.size(); i++){
            dists[i] = b(i)/A.row(i).norm();
        }

        min_radius = *std::min_element(std::begin(dists), std::end(dists));
    }

    std::pair<double,double> get_boundary_pts(const Eigen::VectorXd& x,const Eigen::VectorXd& dir){

        Eigen::VectorXd bAx = b-A*x;
        Eigen::VectorXd Au = A*dir;

        Eigen::VectorXd temp = bAx;//./Au;
        for(int i = 0; i < temp.size(); i++){
            temp(i) = bAx(i)/Au(i);
        }
        //%     for i=1:size(bAx,1)
        //%         if Au(i)<0
        //%             lower = max(lower, tmp(i));
        //%         else
        //%             upper = min(upper, tmp(i));
        //%         end
        //%     end
        //%MATLAB is dumb and slow unless you do vectorized stuff
        //%the below is equivalent to the above commented out for-loop

        //TODO change this
        double lower = -1000000;
        double upper = 1000000;

        for (int i=0; i < bAx.size(); i++){
            if (temp(i)<0)
                lower = std::max(lower, temp(i));
            else
                upper = std::min(upper, temp(i));
        }

        return {lower,upper};

    }


    //only valid when inside the cube
    std::pair<double,double> get_intersection(const std::vector<double>& pt, const std::vector<double>& direction,bool cull = true){

        std::pair<double,double> cvi = get_boundary_pts(Eigen::VectorXd::Map(pt.data(), pt.size() ),
                                                        Eigen::VectorXd::Map(direction.data(), direction.size() ) );
        if(cull){
            std::tuple<bool,double,double> res = intersection_sphere_line(pt,direction,rmax_sampling);
            if(cvi.first < std::get<1>(res)) cvi.first = std::get<1>(res);
            if(cvi.second > std::get<2>(res)) cvi.second = std::get<2>(res);
        }

        return cvi;
    }

    /*bool is_inside(const std::vector<double>& pt){

        for(int i = 0; i < dim; i++){
            if(pt[i] > halfsize) return false;
            if(pt[i] < -halfsize) return false;
        }

        return true;
    }*/

    double get_max_radius(){
        return sqrt(dim * halfsize * halfsize);
    }

    double get_min_radius(){
        return min_radius;
        //return 1;
        //return 0.01;
    }


    double get_volume(){
        return volume;
    }

    double get_rmax_sampling(){return rmax_sampling;}

    void set_rmax_sampling(double rmax){rmax_sampling = rmax;}

    constexpr int get_dimension(){
        return dim;
    }

private:

    Eigen::MatrixXd A;
    Eigen::MatrixXd b;

    double volume;

    double rmax_sampling = 0;
    double min_radius = 0;

    double halfsize = 1;
};


template <int dim>
class Cube{
public:

    Cube():pos_vec(dim),neg_vec(dim){}

    std::pair<double,double> intersec_internal(int i, const std::vector<double>& pt, const std::vector<double>& direction,bool cull){
        double eps = 0.00000001;//arbitrary...
        if(std::abs(direction[i]) < eps) {
            return {-100000000000000000.,1000000000000000000.};//arbitrary again
        }
        double t1 = (halfsize - pt[i])/direction[i];
        double t2 = (-halfsize - pt[i])/direction[i];

        //don't go too far:
        if(cull){
            double rmax = rmax_sampling;
            std::tuple<bool,double,double> res = intersection_sphere_line(pt,direction,rmax);
            if(t1 < std::get<1>(res)) t1 = std::get<1>(res);
            if(t1 > std::get<2>(res)) t1 = std::get<2>(res);
            if(t2 < std::get<1>(res)) t2 = std::get<1>(res);
            if(t2 > std::get<2>(res)) t2 = std::get<2>(res);
        }
        if(t1 < t2) return {t1,t2};
        else return {t2,t1};
    }

    //only valid when inside the cube
    std::pair<double,double> get_intersection(const std::vector<double>& pt, const std::vector<double>& direction,bool cull = true){

        for(int i = 0; i < dim; i++){
            auto res = intersec_internal(i,pt,direction,cull);
            neg_vec[i] = res.first;
            pos_vec[i] = res.second;
        }
        std::sort(pos_vec.begin(),pos_vec.end());
        std::sort(neg_vec.begin(),neg_vec.end());
        return {neg_vec[dim-1],pos_vec[0]};
    }

    bool is_inside(const std::vector<double>& pt){

        for(int i = 0; i < dim; i++){
            if(pt[i] > halfsize) return false;
            if(pt[i] < -halfsize) return false;
        }

        return true;
    }

    double get_max_radius(){
        return sqrt(dim * halfsize * halfsize);
    }

    double get_min_radius(){
        return 1;
        //return 0.01;
    }


    double get_volume(){
        return std::pow(2*halfsize,dim);
    }

    double get_rmax_sampling(){return rmax_sampling;}

    void set_rmax_sampling(double rmax){rmax_sampling = rmax;}

    constexpr int get_dimension(){
        return dim;
    }

private:

    double rmax_sampling = 0;

    double halfsize = 1;
    std::vector<double> pos_vec;
    std::vector<double> neg_vec;
};




//typedef  T_Wang_Landau_2_Adaptative_Convex<Convex_Physical_System_HAR<Cube<dim>>> WL;
//typedef  T_Wang_Landau_2_Adaptative_Hess<Convex_Physical_System_Ball<Cube<dim>>> WL;

template<class Convex>
using WL = T_Wang_Landau_2_Adaptative_Convex<Convex_Physical_System_HAR<Convex>>;

template<class Convex>
void create_figure(uint64_t num_steps,int num_repeats,std::string filename){

    //typedef  T_Wang_Landau_2_Adaptative_Convex<Convex_Physical_System_HAR<Convex>> WL;

    double ratio = 0.9;
    Convex convex;
    convex.set_rmax_sampling(find_max_ball(convex,ratio));

    //return;

    /*Convex_Physical_System_HAR<Cube<dim>>::Initial_Parameters params;
    params.convex = convex;
    params.dimension = dim;


    Convex_Physical_System_HAR<Cube<dim>> syst(params);*/


    typename WL<Convex>::Initial_Parameters params_test_adaptative;
    typename WL<Convex>::Physical_systems_initial_parameters params_phy;
    typename WL<Convex>::WL_DS_Initial_Parameters params_ds;

    params_phy[0].radius = 0.1;
    params_phy[0].dimension = convex.get_dimension();
    params_phy[0].convex = convex;
    params_phy[0].proba_cone = 0.8;

    params_ds.base_ds_params.gamma_0 = 1;
    params_ds.base_ds_params.learning_rate = -1;
    params_ds.base_ds_params.histo_check_frequency = 50;
    params_ds.base_ds_params.flat_histogram_threshold = 0.2;
    params_ds.base_ds_params.density_updater_type = 2;
    params_ds.base_ds_params.accept_new_bins = true;
    params_ds.base_ds_params.energy_levels_continuous = true;
    params_ds.base_ds_params.new_bins_size = 1;
    params_ds.base_ds_params.one_over_t_algo = WL<Convex>::WL_DS_Initial_Parameters::One_Over_t_Policy::Original_WL;


    params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
    params_ds.base_ds_params.save_events = false;
    params_test_adaptative.save_frequency = 10000;
    params_test_adaptative.debug_display_rate = 100000;
    params_test_adaptative.use_cone = true;
    params_test_adaptative.bin_splits_stopping_time = 7;
    params_test_adaptative.bin_split_check_frequency = 1000;//10000;
    params_test_adaptative.allow_splitting = false;


    params_test_adaptative.roll_back_check_frequency = 2;
    //params_test.WL_DS_params

    std::vector<std::vector<std::pair<uint64_t,double>>> error(num_repeats);
#pragma omp parallel for
    for(int i =0; i < num_repeats; i++){
        WL<Convex> WL_test(params_test_adaptative,params_phy,params_ds);
        WL_test.run_WL(num_steps);

        for(auto& snap:WL_test.get_snapshots()){

            double estimated_vol = compute_volume(snap,convex.get_min_radius(),convex.get_dimension()) / ratio;

            std::cout << "estimated volume: " << estimated_vol << std::endl;
            std::cout << "exact volume    : " << convex.get_volume() << std::endl;
            std::cout << "ratio           : " << estimated_vol/convex.get_volume() << std::endl;
            error[i].push_back({snap.ds_snapshot.num_steps, std::abs(1-estimated_vol/convex.get_volume())});
        }
    }

    std::vector<std::pair<uint64_t,double>> mean_error = error[0];
    for(int i = 1; i < num_repeats; i++){
        for(int j = 0; j < mean_error.size();j++){
            mean_error[j].second += error[i][j].second;
            std::cout << error[i][j].first << " " << error[i][j].second << std::endl;
        }
    }

    //std::string filename = "convex_cube_50.txt";
    std::ofstream myfile;
    myfile.open (filename);

    for(int j = 0; j < mean_error.size();j++){
        mean_error[j].second /= (double) num_repeats;
        myfile << mean_error[j].first << " " << mean_error[j].second << std::endl;
        std::cout << "mean error :"  << mean_error[j].first << "   " << mean_error[j].second << std::endl;
    }

    myfile.close();

}


int main(int argc, char* argv[]){

   // Isotropic_Simplex<2> simplex;
    //std::cout << simplex.get_volume();
    //return 0;

    /*Cube<50> cv;
    for(int i = 0; i < 1; i++)
        find_max_ball(cv,0.85);

    cv.compute_sampling_radius(0.9);
    cv.get_spheres();
    return 0;*/

    namespace po = boost::program_options;

    uint64_t num_steps;
    int num_repeats;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(1000000),  "number of steps")
            ("num_repeats,r", po::value<int>(&num_repeats)->default_value(1), "number of repeats for the computation of the average error")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    //constexpr int dim = 50;
    create_figure<Isotropic_Simplex<10>>(num_steps,num_repeats,"isotropic_simplex_10.txt");
    create_figure<Isotropic_Simplex<50>>(num_steps,num_repeats,"isotropic_simplex_50.txt");
    create_figure<Isotropic_Simplex<100>>(num_steps,num_repeats,"isotropic_simplex_100.txt");

    create_figure<Cube<10>>(num_steps,num_repeats,"cube_10.txt");
    create_figure<Cube<50>>(num_steps,num_repeats,"cube_50.txt");
    create_figure<Cube<100>>(num_steps,num_repeats,"cube_100.txt");
    return 1;


    //char a;
    //std::cin >> a;
}
