#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>


#include <SBL/CSB/WL_simulation.hpp>
#include <SBL/CSB/Change_of_measure.hpp>
//#include <SBL/CSB/WL_XML_Serializer.hpp>


#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/numeric/interval.hpp>
#include <boost/circular_buffer.hpp>

#include <Eigen/Eigen>

using namespace SBL::GT;


class Boltzman_Energy_Well_Physical_System{
public:

    class Conformation{
    public:
        typedef std::vector<double> Data_Type;
        typedef double Float_Type;

    public:
        std::vector<double> data;
        std::vector<double> grad;

    public:
        double energy;
        double boltz_density;

    public:
        double get_energy() const {return energy;}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}

        std::vector<double>& get_grad(){return grad;}
        const std::vector<double>& get_grad()const {return grad;}

        double* get_grad_as_C_array(){return grad.data();}

    };

    struct Initial_Parameters{
        int dimension = 0;
        double sigma = std::sqrt(0.4);
        double T = 0.1;
    };

public:

    Boltzman_Energy_Well_Physical_System(Initial_Parameters params):
        dim(params.dimension),sigma(params.sigma),T(params.T)
    {
    }

    void compute_energy(Conformation* conf){
        double r2 = 0;
        for(int i = 0 ; i < conf->data.size(); i++){
            r2+= std::pow(conf->data[i],2);
        }

        double renorm = 1;//./std::pow(2*M_PI*sigma*sigma,dim/2.);

        conf->energy = r2;//renorm * std::exp(-r2/2/sigma/sigma);
        //std::cout << conf->energy << " ";

        for(int i = 0 ; i < conf->data.size(); i++){
            conf->grad[i] = 2*conf->data[i];//renorm * std::exp(-r2/2/sigma/sigma) * (-conf->data[i]/sigma/sigma);
        }

        conf->boltz_density = std::exp(-conf->energy/kb/T);
    }

    virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
        return std::sqrt(pt->energy) < 1;
        return true;
    }

    virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
        return true;
    }

    virtual void get_starting_sample(Conformation* conf) final{

        conf->get_data().resize(dim);
        conf->get_grad().resize(dim);
        for(int i =0;i<dim;i++){
            conf->get_data()[i] = 0;
        }
        conf->get_data()[0] = 0;
        compute_energy(conf);
    }

    //density in A / density in B
    double ratio_density(Conformation* A,Conformation* B){//Conformation* A,Conformation* B){

        //double T = 10;
        //double kb = 1;

        //std::cout << "DDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDD  " <<  T << std::endl;
        return std::exp((B->energy - A->energy)/kb/T);
    }

    unsigned int get_dimension(){
        return dim;

    }

    int dim;
    double sigma;
    double T = 100000000000;//0.1;
    //double T = 0.1;
    double kb = 1;
};


class WL_Simulation_Boltzman_Energy_Well: public T_WL_Simulation_Combined<Boltzman_Energy_Well_Physical_System>{
public:
    WL_Simulation_Boltzman_Energy_Well(WL_Simulation_Parameters wl_params,double T_,int dim, double sigma_):
        T_WL_Simulation_Combined<Boltzman_Energy_Well_Physical_System>(wl_params),Base(wl_params),
        T(T_),dimension(dim),sigma(sigma_)
    {

    }

    virtual typename WL::Physical_systems_parameters set_physical_system_parameters(){

        typename WL::Physical_systems_parameters params_phy;

        params_phy[0].dimension = dimension;
        params_phy[0].T = T;
        params_phy[0].sigma = sigma;

        return params_phy;
    }

    virtual typename WL::WL_DS_Parameters set_WL_DS_parameters(){

        typename WL::WL_DS_Parameters params_ds = Base::set_WL_DS_parameters();

        params_ds.integration_function = [](const auto& x){return 1./x.pt->boltz_density;};
        params_ds.integrate_function = true;

        return params_ds;
    }

    virtual void save_results(WL& WL_instance){

        Base::save_results(WL_instance);

        std::string filename = params.get_filename();
        std::string folder = params.get_folder();

        std::string res_filename = folder + params.output_prefix + "integral_" + filename;
        std::ofstream res_file;
        res_file.open (res_filename);

        for (auto &snap : WL_instance.get_snapshots()){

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

            //boost::multiprecision::mpfr_float error = 0;
            //boost::multiprecision::mpfr_float I_f = 0;

            std::vector<boost::multiprecision::mpfr_float> g_boltz( snap.ds_snapshot.bin_properties.size());
            std::vector<boost::multiprecision::mpfr_float> I_boltz( snap.ds_snapshot.bin_properties.size());

            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                if(bin_down < 0) bin_down = 0;
                boost::multiprecision::mpfr_float proba = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;


                g_boltz[i] = boost::multiprecision::exp(log_theta[i] - max) / tot;
                I_boltz[i] = snap.ds_snapshot.bin_properties[i].f_accumulate / (double)snap.ds_snapshot.bin_properties[i].num_f_eval;
                //std::cout << estimated << " " << proba << std::endl;
                //error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
                std::cout << i << " I boltz " << I_boltz[i] << std::endl;
            }

            //create the system matrix to go from blotzman to lebesgue
            Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, Eigen::Dynamic> A(snap.ds_snapshot.bin_properties.size(),snap.ds_snapshot.bin_properties.size());
            //Eigen::MatrixXd A(snap.ds_snapshot.bin_properties.size(),snap.ds_snapshot.bin_properties.size());
            //Eigen::VectorXd b(snap.ds_snapshot.bin_properties.size());
            //Eigen::Vector

            Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1> b(snap.ds_snapshot.bin_properties.size());
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
                for(int j = 0; j < snap.ds_snapshot.bin_properties.size(); j++){
                    if( i == j){
                        //A(i,j) = (g_boltz[i] / I_boltz[j]).convert_to<double>();
                        A(i,j) = (g_boltz[i] / I_boltz[j]);
                    }
                    else{
//                        A(i,j) = (g_boltz[i] / I_boltz[j] + 1./I_boltz[i]).convert_to<double>();
                        A(i,j) = (g_boltz[i] / I_boltz[j] + 1./I_boltz[i]);
                    }
                }
                b(i) = 1./I_boltz[i];
            }

            //Eigen::VectorXd g_lambda = A.colPivHouseholderQr().solve(b);
            //Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1> g_lambda = A.colPivHouseholderQr().solve(b);
            Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1> g_lambda = WL_histo_change_measure()(I_boltz,g_boltz).first;
            std::cout << g_lambda << std::endl;
            boost::multiprecision::mpfr_float error = 0;
            boost::multiprecision::mpfr_float sum = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                if(bin_down < 0) bin_down = 0;
                if(bin_up > 1*1) bin_up = 1*1;
                double true_val = (get_ball_volume(std::sqrt(bin_up),dimension) -get_ball_volume(std::sqrt(bin_down),dimension)) / get_ball_volume(1,dimension);
                //std::cout << true_val << " " << bin_down << " " << bin_up << "\n";
                error += boost::multiprecision::abs(g_lambda[i] - true_val) / true_val;
                sum += g_lambda[i];
                //std::cout <<  "["<<bin_down<<","<<bin_up<<"]  True " << true_val << " estimated " << g_lambda[i] << " boltz " << g_boltz[i].convert_to<double>() << "\n";
            }
            //std::cout << g_lambda << std::endl;
            //std::cout << "integral " << I_f <<  std::endl;
            error = error / snap.ds_snapshot.bin_properties.size();
            std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error << "sum " << sum << std::endl;
            res_file << snap.ds_snapshot.num_steps << " " << error << std::endl;

        }

        res_file.close();

        std::string I_filename = folder+params.output_prefix + "Ieps_" + filename;
        std::ofstream I_file;
        I_file.open (I_filename);

        std::string cond_filename = folder+params.output_prefix + "cond_" + filename;
        std::ofstream cond_file;
        cond_file.open (cond_filename);

        //get last snapshot
        auto snap = WL_instance.get_snapshots()[WL_instance.get_snapshots().size()-1];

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


        std::vector<boost::multiprecision::mpfr_float> I_boltz( snap.ds_snapshot.bin_properties.size());
        std::vector<boost::multiprecision::mpfr_float> g_boltz( snap.ds_snapshot.bin_properties.size());
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){

            g_boltz[i] = boost::multiprecision::exp(log_theta[i] - max) / tot;
            I_boltz[i] = snap.ds_snapshot.bin_properties[i].f_accumulate / (double)snap.ds_snapshot.bin_properties[i].num_f_eval;
            std::cout << "Iboltz " << I_boltz[i] << " " << snap.ds_snapshot.bin_properties[i].f_accumulate << " " << (double)snap.ds_snapshot.bin_properties[i].num_f_eval << std::endl;
            I_file << I_boltz[i] << std::endl;
        }

        //create the system matrix to go from blotzman to lebesgue
        Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, Eigen::Dynamic> A(snap.ds_snapshot.bin_properties.size(),snap.ds_snapshot.bin_properties.size());
        Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1> b(snap.ds_snapshot.bin_properties.size());
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            for(int j = 0; j < snap.ds_snapshot.bin_properties.size(); j++){
                if( i == j){
                    //A(i,j) = (g_boltz[i] / I_boltz[j]).convert_to<double>();
                    A(i,j) = (g_boltz[i] / I_boltz[j]);
                }
                else{
//                        A(i,j) = (g_boltz[i] / I_boltz[j] + 1./I_boltz[i]).convert_to<double>();
                    A(i,j) = (g_boltz[i] / I_boltz[j] + 1./I_boltz[i]);
                }
            }
            b(i) = 1./I_boltz[i].convert_to<double>();
        }

        using Matrix = Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, Eigen::Dynamic>;
        Eigen::JacobiSVD<Matrix> svd(A);
        boost::multiprecision::mpfr_float cond = svd.singularValues()(0)/ svd.singularValues()(svd.singularValues().size()-1);

        std::cout << "svd " << svd.singularValues()(0) << " " << svd.singularValues()(svd.singularValues().size()-1) << std::endl;

        if(std::isinf(cond.convert_to<double>())){
            std::cout << "nan cond" << std::endl;
            std::cout << svd.singularValues()(svd.singularValues().size()-1) << std::endl;
            std::cout << A;
        }
        std::cout << "cond " << cond << " " << cond.convert_to<double>() << std::endl;

        auto Ainv = A.inverse();

        //std::cout << A.norm() - (Ainv*Ainv).norm();
        //std::cout << A;
        //std::cout << Ainv;

        cond = A.norm() * (Ainv).norm();

        cond_file << cond << std::endl;

        I_file.close();
        cond_file.close();

    }

    double T;
    int dimension;
    double sigma;
};

int main(int argc, char* argv[]){

    namespace po = boost::program_options;


    WL_Simulation_Parameters params;

    double T;
    int dim;

    po::options_description desc("Allowed options");
    params.add_program_options(desc);
    desc.add_options()
        ("dim,d", po::value<int>(&dim)->default_value(2), "dimension of the system")
        ("T", po::value<double>(&T)->default_value(0.1), "temperature")
    ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);


    params.reduced_dimension = dim;
    params.simulation_name = "boltzmann_singe_well_T" + std::to_string(T) + "_";

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    WL_Simulation_Boltzman_Energy_Well sim(params,T,dim,std::sqrt(0.4));
    sim.run(params.num_steps);

    /*uint64_t num_steps;
    int num_repeats;
    int dim;
    int use_cone;
    int allow_split;
    double proba_cone = 0.5;
    double proba_gaussian = 0.1;
    double flat_hist = 0.1;
    double gaussian_sigma;*/
    /*Parameters params;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&params.num_steps)->default_value(1000000),  "number of steps")
            ("num_repeats,r", po::value<int>(&params.num_repeats)->default_value(1), "number of repeats for the computation of the average error")
            ("dim,d", po::value<int>(&params.dim)->default_value(2), "dimension of the system")
            ("cone", po::value<int>(&params.use_cone)->default_value(1), "use cone")
            ("splitting", po::value<int>(&params.allow_split)->default_value(0), "allow splitting bins")
            ("proba_cone", po::value<double>(&params.proba_cone)->default_value(0.5), "probability of using a cone when not using guassian move")
            ("proba_gaussian", po::value<double>(&params.proba_gaussian)->default_value(0), "probability to use a gaussian move")
            ("gaussian_sigma", po::value<double>(&params.gaussian_sigma)->default_value(0.1), "variance for gaussian move")
            ("flat_hist", po::value<double>(&params.flat_hist)->default_value(0.1), "flat histogram threshold")
            ("output_names", po::value<std::string>(&params.output_names)->default_value(""), "prefix to put in front of output files")
            ("T", po::value<double>(&params.T)->default_value(0.1), "temperature")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    Gaussian_Simulation sim(params);
    sim.run(params.num_steps);*/

    //return -1;

}
