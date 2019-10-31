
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


//#include <SBL/CSB/Adaptative_Move_Set.hpp>
//#include <SBL/CSB/Hessian_Move_Set.hpp>
//#include <SBL/CSB/Hessian_Move_Set_Local.hpp>
//#include <SBL/CSB/surface_move_set.hpp>
#include <SBL/CSB/Gradient_Move_Set.hpp>
#include <SBL/CSB/Darting_Move_Set2.hpp>
#include <SBL/CSB/Composition_Move_Set.hpp>


#include "Force_field_atomic_amber_gradient.hpp"
#include "Force_field_atomic_amber_hess.hpp"

//#include "2Dexample.h"

//#include "WL_density_of_states_updater.hpp"

#include <SBL/CSB/WL_v3.hpp>
//#include <SBL/CSB/WL_XML_Serializer.hpp>

//#include "BLN69_example.hpp"

#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/numeric/interval.hpp>

#include <omp.h>

//DEBUG
//#include "SFML/Graphics.hpp"
//#include <SFML/Window.hpp>

#include <iostream>
#include <fstream>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>

#include <SBL/CSB/Molecular_covalent_structure_constraints_for_proteins.hpp>

#include <SBL/CSB/Real_value_function_minimizer_LBFGS.hpp>



//TODO: ising convergence/flat_hist
//TODO: example 2D convergence/bin splitting

//TODO list: save errors every 10000000 steps



/*typedef T_Wang_Landau<generator_darting, Bin_builder_default, Default_density_updater_2,1> WL_Darting;
typedef T_Wang_Landau<generator_darting_ref, Bin_builder_default, Default_density_updater_2,1> WL_Darting_ref;// ie no darting

typedef T_Wang_Landau<generator_10D, Bin_builder_default, Default_density_updater_2,1> WL_10D;
typedef T_Wang_Landau<generator_2D_1, Bin_builder_default, Default_density_updater_2,1> WL_2D;

typedef T_Wang_Landau<Spin_conformation_generator<16>, Bin_builder_default, Default_density_updater_2,1> WL_Ising;*/

//typedef T_Wang_Landau_Default_2<Spin_conformation_generator<16>,Snapshot_Saver_XML_Default<Spin_conformation_generator<16> > > WL_Ising_2;
//typedef T_Wang_Landau_2<Physical_System_2D_1> WL_2D_2;
//typedef T_Wang_Landau_2_Adaptative<Physical_System_2D_1> WL_2D_2_adaptative;
//typedef T_Wang_Landau_2_Adaptative_Grad<Physical_System_2D> WL_2D_2_adaptative;

//typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System_2D_Hess> WL_2D_2_adaptative;

//typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System_2D_Hess_Fast> WL_2D_2_adaptative;


double f(double x,double delta){
    if(x <=0) return 0;
    else return std::exp(-delta/x);
}

double df(double x,double delta){
    if(x <=0) return 0;
    else return delta/x/x*std::exp(-delta/x);
}


double g(double x,double delta){
    return f(x,delta)/(f(x,delta) + f(delta-x,delta));
}

double dg(double x,double delta){
    return df(x,delta)/(f(x,delta) + f(delta-x,delta))
            - f(x,delta)/std::pow(f(x,delta) + f(delta-x,delta),2) * (df(x,delta) - df(delta -x,delta));
}

//function who is 1 on [0,a] and 0 at a+delta
double bump_function(double x){
    double a = 1;
    double delta = 4;

    return 1 - g(x-a,delta);
}

double dbump_function(double x){
    double a = 0.05;
    double delta = 0.2;

    return - dg(x-a,delta);
}


class Energy_Calculator_Amber{
public:
    static void compute_energy(const std::vector<double>& pt, std::vector<SBL::Molar_energy_gradient_quantity>& grad,
                               SBL::Unit_system_traits::Molar_energy_quantity & energy,SBL::Covalent_structure& C){

        static SBL::Bond_length_gradient_contribution bg;
        static SBL::Bond_angle_gradient_contribution ag;
        static SBL::Torsion_angle_gradient_contribution tg;
        static SBL::Lennard_Jones_gradient_contribution ljg;
        static SBL::Electrostatic_gradient_contribution eg;
        static SBL::Molecular_potential_energy ecalc;


        //std::vector<Molar_energy_gradient_quantity> C;
        bg(pt, C, grad);
        ag(pt, C, grad);
        tg(pt, C, grad);
        ljg(pt, C, grad);
        eg(pt, C, grad);
        //out << C.size();
        energy = ecalc(pt, C);

    }
};

SBL::CSB::Matrix<double > Hessian_Calculator_Amber(const std::vector<double>& pt,SBL::Covalent_structure& C){
    Bond_angle_hessian_contribution ah;
    Bond_length_hessian_contribution lh;
    Lennard_Jones_hessian_contribution LJh;
    Electrostatic_hessian_contribution eh;
    Torsion_angle_hessian_contribution tah;

    int num_atoms = pt.size();
    SBL::CSB::Matrix<Molar_energy_hessian_quantity> hess(num_atoms,num_atoms);
    ah(pt, C,hess);
    lh(pt, C,hess);
    LJh(pt, C,hess);
    eh(pt, C,hess);
    tah(pt, C,hess);

    return hess;
}

class Energy_evaluator
{
public:

    typedef Energy_evaluator Self;

    //typedef K::FT            FT;

    Molecular_potential_energy energy;

    //! Covalent structure common to all conformations for which the gradient is computed.
    static Covalent_structure* s_SE;

    inline auto operator()(const Conformation& C)const
    {
      return Unit_system_traits::value(energy(C, *s_SE));
    }

    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline auto operator()(double* const C)const
    {
        std::vector<double> coords(s_SE->get_number_of_embedded_particles()*3);
        for(unsigned i = 0; i < s_SE->get_number_of_embedded_particles()*3; i++)
            coords[i] = C[i];
        return Energy_evaluator::operator()(coords);
    }

};//end class Energy_evaluator

Covalent_structure* Energy_evaluator::s_SE = 0;

class Gradient_evaluator
{
public:

    typedef Gradient_evaluator Self;

    //! Covalent structure common to all conformations for which energy is computed.
    static Covalent_structure*          s_SG;

    double operator()(const auto& C, auto& G)const
    {
        SBL::Bond_length_gradient_contribution bg;
        SBL::Bond_angle_gradient_contribution ag;
        SBL::Torsion_angle_gradient_contribution tg;
        SBL::Lennard_Jones_gradient_contribution ljg;
        SBL::Electrostatic_gradient_contribution eg;

        std::vector<SBL::Molar_energy_gradient_quantity> g(G.size());
        std::vector<double> coords(C.size());
        for(std::size_t i = 0; i < G.size(); i++){
            coords[i] = C[i];
            g[i] = 0.*g[i];
        }

        bg(coords,*s_SG,g);
        ag(coords,*s_SG,g);
        tg(coords,*s_SG,g);
        ljg(coords,*s_SG,g);
        eg(coords,*s_SG,g);

        for(std::size_t i = 0; i < G.size(); i++){
            G[i] = Unit_system_traits::value(g[i]);
            //G[i] = 0;
        }

        Molecular_potential_energy energy;
        return Unit_system_traits::value(energy(coords,*s_SG));
        //gradient(C, *s_SG, coords);

    }

    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    /*inline void operator()(double* const C, double* G)const
    {
        std::vector<FT> coords(s_SG->get_number_of_embedded_particles()*3);
        for(unsigned i = 0; i < s_SG->get_number_of_embedded_particles()*3; i++)
            coords[i] = C[i];
        Gradient_evaluator::operator()(coords, G);
    }*/

};//end class Gradient_evaluator

Covalent_structure* Gradient_evaluator::s_SG = 0;

struct Dihedrals{
    double phi;
    double psi;
};

void save_conformation(std::string filename,std::vector<double>& C){
    std::ofstream myfile;
    myfile.open (filename);
    myfile << C.size() << std::endl;
    for(int i = 0; i < C.size(); i++){
        myfile << C[i] << " ";
    }
    myfile << std::endl;

    myfile.close();
}

Eigen::Matrix3d get_matrix(Eigen::Vector3d a,Eigen::Vector3d b){//const std::vector<OpenMM::Vec3>& pos){
    /*OpenMM::Vec3 a = pos[1] / norm(pos[1]);
     *	OpenMM::Vec3 b(1,0,0);*/

    Eigen::Vector3d v = a.cross(b);//crossProd(a,b);
    double s = v.norm();
    double c = a.dot(b);

    Eigen::Matrix3d vm;
    //vm.row(0) = {0,-v[2],v[1]};
    vm.row(0)[0] = 0;
    vm.row(0)[1] = -v[2];
    vm.row(0)[2] = v[1];
    //vm.row(1) = {v[2],0,-v[0]};
    vm.row(1)[0] = v[2];
    vm.row(1)[1] = 0;
    vm.row(1)[2] = -v[0];
    //vm.row(2) = {-v[1],v[0],0};
    vm.row(2)[0] = -v[1];
    vm.row(2)[1] = v[0];
    vm.row(2)[2] = 0;

    Eigen::Matrix3d vm2 = vm*vm;

    Eigen::Matrix3d Id = Eigen::Matrix3d::Identity();

    Eigen::Matrix3d R = Id;
    R = R + vm;
    R = R + vm2*(1./(1.+c));

    return R;
}

//gives a conformation a fixed rotation and translation
void align_conformation(std::vector<double>& vec){

    //first translate BLN so that the first bead is in 0
    std::array<double,3> x0 = {vec[0],vec[1],vec[2]};
    for(int i = 0; i < vec.size()/3; i++){
        for(int j = 0; j < 3; j++)
            vec[3*i + j] -= x0[j];
    }

    //then rotate BLN such that the 2nd bead is in the z axis
    Eigen::Vector3d vec1;
    vec1 << vec[3] , vec[3 +1] , vec[3 +2];
    Eigen::Vector3d zAxis;
    zAxis << 0 , 0 , 1;
    Eigen::Matrix3d matA = get_matrix(vec1/vec1.norm(),zAxis);
    for(int i = 0; i < vec.size()/3;i++){
        Eigen::Vector3d veci;
        veci << vec[3*i] , vec[3*i +1] , vec[3*i +2];
        Eigen::Vector3d v = matA * veci;
        vec[3*i] = v[0];
        vec[3*i+1] = v[1];
        vec[3*i+2] = v[2];
    }


    Eigen::Vector3d dirA;
    dirA << vec[3*2] , vec[3*2 +1] , vec[3*2 +2];
    //OpenMM::Vec3 dirA = posA[2];
    //dirA[0] = 0;
    dirA[2] = 0;
    dirA = dirA / dirA.norm();

    Eigen::Vector3d yAxis;
    yAxis << 0 , 1 , 0;
    matA = get_matrix(dirA,yAxis);

    for(int i = 1; i < vec.size()/3;i++){
        Eigen::Vector3d veci;
        veci << vec[3*i] , vec[3*i +1] , vec[3*i +2];
        Eigen::Vector3d v = matA * veci;
        vec[3*i] = v[0];
        vec[3*i+1] = v[1];
        vec[3*i+2] = v[2];
    }
}

class Physical_System_Amber{
public:

    //special version for dialanine where we store dihedrals angles too
    class Conformation{
    public:
        typedef std::vector<double> Data_Type;
        typedef double Float_Type;

    public:
        std::vector<double> data;
        std::vector<SBL::Molar_energy_gradient_quantity> grad;

    public:
        SBL::Unit_system_traits::Molar_energy_quantity energy;
        Dihedrals angles;

        Eigen::MatrixXd hessian;
        SBL::CSB::Matrix<double> hess_internal;

    public:
        double get_energy() const {return Unit_system_traits::value(energy);}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}

        std::vector<double>& get_grad(){return *((std::vector<double>*)&grad);} //niiiiiiiiiiicceeeeeeeeee TODO:fix this? Good luck! Not gonna do it  PS:screw the compiler
        const std::vector<double>& get_grad()const {return *((std::vector<double>*)&grad);}//suppppperrrrrrrr niiiiiiiiiceeeee TODO: fix this too? Not doing it either

        double* get_grad_as_C_array(){return (double*)grad.data();}

        Dihedrals get_dihedrals() {return angles;}

        Eigen::MatrixXd& get_hessian(){return hessian;}

    };

    //typedef Adaptative_Move_Set<Physical_Conformation> Move_Set;
    //typedef Hessian_Move_Set_Local<Physical_Conformation> Move_Set;

    //typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        unsigned int dimension;
        //double radius; //used for exploration maybe? TODO check this!
        //double proba_exploration = 0.1;
        //double proba_cone = 0.1;
        //bool adaptative = false;
        SBL::Covalent_structure S;
        std::vector<double> initial_pos;
        /*Eigen::MatrixXd Hessian;
        std::vector<double> local_minimum;
        double local_minimum_energy;*/
        double emin;
        double emax;

        std::string constraints_file = "";

        std::vector<std::vector<double>> local_mins;
        std::vector<int> coords_to_remove;
    };

    typedef SBL::CSB::T_Molecular_covalent_structure_constraints_for_proteins<SBL::Covalent_structure, std::vector<double>> Constraints;

public:

    Physical_System_Amber() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Physical_System_Amber(Initial_Parameters parameters)
    {
        initial_pos = parameters.initial_pos;
        dim = parameters.dimension;
        emin = parameters.emin;
        emax = parameters.emax;
        C = parameters.S;

        if(parameters.constraints_file == ""){
            no_constraints = true;
        }
        else{
            //constraints.set_covalent_structure(&C);
            constraints = new Constraints(C);
            constraints->load(parameters.constraints_file);
            if(!constraints->operator()(initial_pos)){
                throw std::invalid_argument( "Initial position does not satisfy constraints!" );
            }
        }

        Conformation conf;
        get_starting_sample(&conf);
        for(int i =0; i < conf.get_data().size();i++){
            if(std::find(parameters.coords_to_remove.begin(),parameters.coords_to_remove.end(),i) == parameters.coords_to_remove.end())
                coordinates_map.push_back(i);
        }

        minima_conf = parameters.local_mins;
        internal_vec = Eigen::VectorXd(parameters.local_mins[0].size() - parameters.coords_to_remove.size());

        for(int i = 0; i < parameters.local_mins.size();i++){
            for(int j = 0; j < parameters.local_mins[i].size(); j++){
                conf.get_data()[j] = parameters.local_mins[i][j];
            }

            Eigen::VectorXd minpos(parameters.local_mins[i].size() - parameters.coords_to_remove.size());
            for(int j = 0; j < minpos.size(); j++){
                minpos[j] = parameters.local_mins[i][coordinates_map[j]];
            }

            minima.push_back(minpos);

            compute_energy_internal(&conf);
            compute_hessian(&conf);

            auto H = conf.get_hessian();
            //remove useless coordinates from hessian
            for(int j =0; j < parameters.coords_to_remove.size();j++){
                //we assume coords to remove is in ascending order!
                removeColumn(H,parameters.coords_to_remove[j]-j);
                removeRow(H,parameters.coords_to_remove[j]-j);
            }

            minima_hess.push_back(H);
            minima_E.push_back(conf.get_energy());


            /*std::cout << minimas_eig[i].eigenvalues() << std::endl;
            std::cout << " minima " << i << " energy " << conf.get_energy() << std::endl;
            if(minimas_eig[i].eigenvalues()[0] < 0){
                std::cerr << "ERROR: negative eigen value in Hessian of a minimum for darting!" << std::endl;
                std::cerr << "min number: " << i << std::endl;
                std::cerr << "eigenvales: " ;
                std::cout << minimas_eig[i].eigenvalues();
                std::cerr << "now aborting";
                throw std::invalid_argument( "negative eigenvalue in darting minimum list" );
            }*/

        }
        get_starting_sample(&conf);
        sampled_min = get_closest_min(&conf);
    }

    int get_closest_min(const Conformation* const conf){
        for(int i = 0; i < internal_vec.size(); i++){
            internal_vec[i] = conf->get_data()[coordinates_map[i]];
        }
        return get_closest_min(internal_vec);
    }

    int get_closest_min(Eigen::VectorXd& x){

        double min_d = (x - minima[0]).norm();
        int index = 0;
        for(int i = 1; i < minima.size(); i++){
            double d = (x - minima[i]).norm();
            if(d < min_d){
                min_d = d;
                index = i;
            }
        }
        return index;
    }

    void compute_energy(Conformation* conf){

        compute_energy_internal(conf);
        //compute_hessian(conf);

        return;

        /*for(int i = 0; i < internal_vec.size(); i++){
            internal_vec[i] = conf->get_data()[coordinates_map[i]];
        }
        for(int i =0; i < conf->get_grad().size();i++){
            conf->get_grad()[i] = 0;
        }
        bg(conf->get_data(), C, conf->grad);
        ag(conf->get_data(), C, conf->grad);
        tg(conf->get_data(), C, conf->grad);
        ljg(conf->get_data(), C, conf->grad);
        eg(conf->get_data(), C, conf->grad);

        int closest_min = get_closest_min(conf);
        //std::cout << " E_closest min " << closest_min << " ";
        auto unit = ecalc(conf->get_data(), C)/Unit_system_traits::value(ecalc(conf->get_data(), C));
        auto e0 = ecalc(conf->get_data(), C) - minima_E[closest_min] * unit;
        auto e1 = unit * 0.5 * (internal_vec - minima[closest_min]).dot(minima_hess[closest_min] * (internal_vec - minima[closest_min]));

        double p = bump_function(Unit_system_traits::value(e1));
        if(Unit_system_traits::value(e0) < 0.05 && p < 0.0001){
            std::cout << " p " << p << " e0 " << e0 << " e1 " << e1;
            char a;
            std::cout << "HERE WE GO" << std::endl;
            std::cin >> a;
            save_conformation("bugconf.txt",conf->get_data());
            save_conformation("bugminconf.txt",minima_conf[closest_min]);
        }

        conf->energy = p * e1 + (1-p)*e0 + minima_E[closest_min] * unit;

        Eigen::VectorXd grad = 2 * minima_hess[closest_min] * (internal_vec - minima[closest_min]);
        auto grad_unit = conf->grad[0] / Unit_system_traits::value(conf->grad[0]);
        double dp = dbump_function(Unit_system_traits::value(e1));
        for(int i = 0; i < internal_vec.size(); i++){
            auto gi = conf->grad[coordinates_map[i]];
            conf->grad[coordinates_map[i]] = (1 - p)*gi + p*grad[i]*grad_unit
                    -dp*grad[i]*Unit_system_traits::value(e0)*grad_unit + dp*grad[i]*Unit_system_traits::value(e1)*grad_unit;
        }*/


        //compute_dihedrals();
        //std::cout << energy << " " ;
    }

    void compute_energy_internal(Conformation* conf){

        for(int i =0; i < conf->get_grad().size();i++){
            conf->get_grad()[i] = 0;
        }
        bg(conf->get_data(), C, conf->grad);
        ag(conf->get_data(), C, conf->grad);
        tg(conf->get_data(), C, conf->grad);
        ljg(conf->get_data(), C, conf->grad);
        eg(conf->get_data(), C, conf->grad);

        conf->energy = ecalc(conf->get_data(), C);
    }

    void compute_hessian(Conformation* conf){
        //compute the hessian
        for(int i =0; i < conf->grad.size();i++){
            for(int j =0; j < conf->grad.size();j++){
                conf->hess_internal.at(i,j) = 0;
            }
        }
        ah(conf->get_data(), C,conf->hess_internal);
        lh(conf->get_data(), C,conf->hess_internal);
        LJh(conf->get_data(), C,conf->hess_internal);
        eh(conf->get_data(), C,conf->hess_internal);
        tah(conf->get_data(), C,conf->hess_internal);
        //Molecular_potential_energy_numerical_hessian nH;
        //nH(conf->get_data(), C, conf->hess_internal,0.05);

        for(int i = 0; i < conf->get_data().size(); i++){
            for(int j = 0; j < conf->get_data().size(); j++){
                conf->hessian(i,j) = conf->hess_internal.at(i,j);
            }
        }

    }

    Dihedrals compute_dihedrals(const Conformation* const conf){
        Dihedrals angles;
        SBL::CSB::T_Molecular_primitive_internal_coordinates< SBL::Conformation, SBL::Covalent_structure > internal_coord;
        auto it = C.dihedral_angles_begin() + 9;
        angles.phi = internal_coord.get_torsion_angle(conf->data,C, *it)*180/3.14;
        it = C.dihedral_angles_begin() + 13;
        angles.psi = internal_coord.get_torsion_angle(conf->data,C, *it)*180/3.14;
        return angles;
    }


    bool check_boundary_condition_fast(const Conformation* const pt){
        //std::cout << pt->get_energy() << " ";

        /*auto angles = compute_dihedrals(pt);
        double phi = angles.phi;
        double psi = angles.psi;
        double min_phi = 57;
        double max_phi = 62;
        double min_psi = -50;
        double max_psi = -20;*/

        /*Gradient_evaluator::s_SG = &C;
        LBFGSpp::LBFGSParam<double> param;
        param.epsilon = 0.01;
        param.max_iterations = 10;
        LBFGSpp::LBFGSSolver<double> solver(param);
        Gradient_evaluator eval;
        double fx;
        Eigen::VectorXd x(pt->get_data().size());
        for(int i = 0; i < x.size(); i++){
            x[i] = pt->get_data()[i];
        }
        int niter = solver.minimize(eval, x, fx);
        for(int i = 0; i < internal_vec.size(); i++){
            internal_vec[i] = x[coordinates_map[i]];
        }*/


        //int closest_min = get_closest_min(internal_vec);
        //int closest_min = get_closest_min(pt);
        /*Eigen::LLT<Eigen::MatrixXd> lltOfH(pt->hessian); // compute the Cholesky decomposition of A
        bool neg_eig = false;
        if(lltOfH.info() == Eigen::NumericalIssue)
        {
            neg_eig = true;
        }*/

        //std::cout << "phi " << phi << " psi " << psi << std::endl;
        //bool in_box = true;
        //if(!no_constraints) in_box = constraints(pt->get_data());//  (phi > min_phi) && (phi < max_phi) && (psi > min_psi) && (psi < max_psi);

        return (pt->get_energy() < emax)&&(pt->get_energy() > emin);// && in_box && closest_min == sampled_min;// && neg_eig == false;
    }

    //!
    //! \brief check_boundary_condition_slow we do nothing more than with fast as the boundary condition is trivial here
    //! \param pt
    //! \return
    //!
    bool check_boundary_condition_slow(const Conformation* const pt){

        Gradient_evaluator::s_SG = &C;
        LBFGSpp::LBFGSParam<double> param;
        param.epsilon = 0.001;
        param.max_iterations = 1000;
        LBFGSpp::LBFGSSolver<double> solver(param);
        Gradient_evaluator eval;
        double fx;
        Eigen::VectorXd x(pt->get_data().size());
        for(int i = 0; i < x.size(); i++){
            x[i] = pt->get_data()[i];
        }
        int niter = solver.minimize(eval, x, fx);
        std::vector<double> y(x.size());
        for(int i = 0; i < x.size(); i++)
            y[i] = x[i];
        align_conformation(y);
        for(int i = 0; i < internal_vec.size(); i++){
            internal_vec[i] = y[coordinates_map[i]];
        }
        double dist = (internal_vec - minima[0]).norm();
        //int closest_min = get_closest_min(internal_vec);
        //std::cout << dist << " " << niter << " " << fx  << std::endl;

        return dist < 0.1;
    }

    void get_starting_sample(Conformation* conf){
        conf->get_data() = initial_pos;
        conf->get_grad().resize(initial_pos.size());
        conf->hess_internal = SBL::CSB::Matrix<double>(initial_pos.size(),initial_pos.size());
        conf->hessian = Eigen::MatrixXd(initial_pos.size(),initial_pos.size());
        compute_energy_internal(conf);
    }

    /*Move_Set& get_move_set(){
        return move_set;
    }

    //used to restore intrnal states of move sets to get thparameters.radiuse same sequence of points generated
    void set_move_set(const Move_Set& move_set_){
        move_set = move_set_;
    }*/

    unsigned int get_dimension(){return dim;}

public:
    Conformation move_set_internal_conf;

   // Move_Set move_set;
    std::vector<double> initial_pos;

    unsigned int dim;
    double emin;
    double emax;

private:

    int sampled_min;

    Constraints* constraints;
    bool no_constraints;

    SBL::Bond_length_gradient_contribution bg;
    SBL::Bond_angle_gradient_contribution ag;
    SBL::Torsion_angle_gradient_contribution tg;
    SBL::Lennard_Jones_gradient_contribution ljg;
    SBL::Electrostatic_gradient_contribution eg;
    SBL::Molecular_potential_energy ecalc;

    Bond_angle_hessian_contribution ah;
    Bond_length_hessian_contribution lh;
    Lennard_Jones_hessian_contribution LJh;
    Electrostatic_hessian_contribution eh;
    Torsion_angle_hessian_contribution tah;

    SBL::Covalent_structure C;

    std::vector<Eigen::VectorXd> minima;
    std::vector<std::vector<double>> minima_conf;
    std::vector<Eigen::MatrixXd> minima_hess;
    std::vector<double> minima_E;
    std::vector<int> coordinates_map;
    Eigen::VectorXd internal_vec;
};

//SBL::Covalent_structure Physical_System_Amber::Conformation::C;

//darting is disabled here! (it has 0 probability)
class Move_Set_Selector{
public:
    std::array<double,2> operator()(auto* const startingConf, auto* const newConformation,
                    auto& move_params, auto* physical_system, auto& move_sets) const{

        bool can_dart = std::get<1>(move_sets).get_deltaE(startingConf,physical_system) < std::get<1>(move_sets).threshold;
        std::array<double,2> selector;
        if (can_dart){
            selector[0] = 1;
            selector[1] = 0;
        }
        else{
            selector[0] = 1;
            selector[1] = 0;
        }
        return selector;
    }
};

using Move_Set_Traits = Composition_Move_Set_Traits_WL<Move_Set_Selector,Gradient_Move_Set_Traits,Darting_Move_Set_Traits>;

typedef T_Wang_Landau<Physical_System_Amber,Move_Set_Traits> WL_Amber;


//make copies of the arguments for paraleisation
std::tuple<std::vector<std::pair<uint64_t,double>>,
std::vector<std::tuple<double,double,double>>,
std::vector<std::vector<double>>> run(uint64_t num_steps,double T,WL_Amber::Parameters WL_params,
                                      WL_Amber::Physical_systems_parameters params_phy,
                                      WL_Amber::WL_DS_Parameters params_ds,
                                      WL_Amber::MS_controllers_parameters ms_controller_params,
                                      WL_Amber::Move_Set_Parameters ms_params){

    WL_Amber WL_test_amber(WL_params,params_ds,params_phy,ms_controller_params,ms_params);
    WL_test_amber.run_WL(num_steps);

    //std::vector<Dihedrals> angles = WL_test_amber.get_data_structure().angles_list;
    //std::vector<std::vector<double>> pos = WL_test_amber.get_data_structure().pos_list;

    std::vector<std::pair<uint64_t,double>> results_cv;
    std::vector<std::tuple<double,double,double>> results_distribution;
    std::vector<std::vector<double>> pos = WL_test_amber.get_data_structure().pos_list;;

    //compute integral
    for (auto &snap : WL_test_amber.get_snapshots()){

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

        boost::multiprecision::mpfr_float integral_res = 0;
        //boost::multiprecision::mpfr_float error = 0;
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
            double bin_up = snap.ds_snapshot.bin_ranges[i].second;
            double bin_down = snap.ds_snapshot.bin_ranges[i].first;
            boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;

            //integral_res += estimated.convert_to<double>() * snap.ds_snapshot.bin_properties[i].energy_average;//(bin_up + bin_down)/2;
            //std::cout << snap.ds_snapshot.bin_properties[i].energy_average << "    " << (bin_up + bin_down)/2 << std::endl;
            //integral_res += estimated * bin_up;

            //double E = (bin_up + bin_down)/2 * 6.9477 * std::pow(10,-21);
            //double Kb = 1.38064852 * std::pow(10,-23);
            //we simplify the std::pow
            double E = (bin_up + bin_down)/2 * 6.9477;
            double Kb = 1.38064852 / 100.;

            double val = std::exp(-E/(Kb*T));
            //std::cout << val << " " << E << " " << Kb << " " << estimated.convert_to<double>() << std::endl;
            integral_res += val * estimated.convert_to<double>();
            //std::cout << integral_res << std::endl;
        }
        //std::cout << "====" << std::endl;
        results_cv.push_back({snap.ds_snapshot.num_steps,integral_res.convert_to<double>()});
    }

    auto snap = WL_test_amber.get_snapshots().back();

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

    boost::multiprecision::mpfr_float integral_res = 0;
    //boost::multiprecision::mpfr_float error = 0;
    for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
        double bin_up = snap.ds_snapshot.bin_ranges[i].second;
        double bin_down = snap.ds_snapshot.bin_ranges[i].first;
        boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
        results_distribution.push_back({bin_down,bin_up,estimated.convert_to<double>()});
        //std::cout << (bin_up + bin_down)/2 << " " << proba << std::endl;
    }


    return {results_cv,results_distribution,pos};
}


int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    uint64_t num_steps;
    double bin_size;
    double max_energy;
    double min_eigenvalue;
    std::string config_file = "diala_single_well_config.txt";
    std::string darting_file;
    std::string constraints_file;
    std::string min_file;
    std::string energy_levels_file;
    int allow_splitting;
    double darting_threshold;
    double gaussian_exploration_probability;
    double gaussian_exploration_sigma;
    double proba_cone;
    double flat_hist_threshold;
    int use_cone;
    std::string output_names;
    int flat_hist_freq;
    double gamma0;

    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(1000000),  "number of steps")
            ("bin_size,b", po::value<double>(&bin_size)->default_value(0.5), "default bin size")
            ("allow_splitting", po::value<int>(&allow_splitting)->default_value(0), "0 if bin splitting is not allowded, 1 if allowded")
            ("max_energy", po::value<double>(&max_energy)->default_value(10), "max energy sampled")
            ("starting_pt_file", po::value<std::string>(&min_file)->default_value("diala_wl_starting_pt"), "file with starting point coordinates")
            ("constraints_file", po::value<std::string>(&constraints_file)->default_value("constraints.txt"), "constraints file")
            ("darting_file", po::value<std::string>(&darting_file)->default_value("darting_diala.txt"), "darting file")
            ("min_eigenvalue", po::value<double>(&min_eigenvalue)->default_value(10), "minumum eigenvalue for darting")
            ("energy_levels_file", po::value<std::string>(&energy_levels_file)->default_value(""), "file containing energy starting energy levels list. Can be empty")
            ("darting_threshold", po::value<double>(&darting_threshold)->default_value(1), "threshold under which darting takes place")
            ("gaussian_exploration_probability", po::value<double>(&gaussian_exploration_probability)->default_value(0.01), "probability of using a gaussian move")
            ("gaussian_exploration_sigma", po::value<double>(&gaussian_exploration_sigma)->default_value(0.01), "sigma for gaussian moves")
            ("cone_probability", po::value<double>(&proba_cone)->default_value(0.3), "probability of using the cone")
            ("flat_hist_threshold", po::value<double>(&flat_hist_threshold)->default_value(0.1), "threshold for flat histogram criterion.")
            ("use_cone", po::value<int>(&use_cone)->default_value(1), "use cone")
            ("output_names", po::value<std::string>(&output_names)->default_value(""), "prefix to put in front of output files")
            ("flat_hist_freq", po::value<int>(&flat_hist_freq)->default_value(100000), "frequency at which flat histogram criterion is checked")
            ("gamma0", po::value<double>(&gamma0)->default_value(1.), "gamma 0")
            ;


    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);

    std::ifstream c_file;
     c_file.open(config_file.c_str());
    po::store(po::parse_config_file(c_file, desc), vm);
    po::notify(vm);


    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }


    std::list<Bin_energy_range> bins_list;
    if(!energy_levels_file.empty()){
        std::cout << "loading energy levels list...";
        std::ifstream eFile;
        eFile.open(energy_levels_file);
        double current_elevel = 0;
        double previous_elevel = 0;
        bool first = true;
        while(eFile >> current_elevel){
            if(!first){
                bins_list.push_back({previous_elevel,current_elevel});
            }
            else first = false;
            previous_elevel = current_elevel;
        }
    }


    std::string structure_file = "diala_good.pdb";
    std::string pdb_file = "pdb.txt";
    std::string force_field_file = "amber-ff14sb.xml";


    //! [Creating the covalent structure]
    SBL::Covalent_structure_loader structure_loader;
    structure_loader.add_input_file_name(structure_file);
    structure_loader.set_coarse_level(0);
    structure_loader.load(false, std::cout);
    //! [Creating the covalent structure]


    //! [Loading conformations]
    SBL::Conformations_loader conformation_loader;
    conformation_loader.set_loaded_hydrogen(true);
    //conformation_loader.add_input_points_file_name("ala5_mini.txt");
    conformation_loader.add_input_pdb_file_name(pdb_file);
    conformation_loader.load(false, std::cout);


    std::vector<double> min_pos;
    std::ifstream inFile;
    inFile.open(min_file);
    int size;
    inFile >> size;
    min_pos.resize(size);
    std::string unit;
    for(int i =0; i < size; i++){
        inFile >> min_pos[i];// >> unit;
        //std::cout << min_pos[i] << unit;
    }
    //convert everything from nm to angstroms. This should be done with the unit module in theory.
    /*if(unit == "nm"){
        for(int i =0; i < size; i++){
            min_pos[i] *= 10;
            std::cout << min_pos[i] << " " << conformation_loader.get_geometric_model_ensemble()[0][i] << std::endl;
        }
    }*/

    align_conformation(min_pos);

    std::vector<std::vector<double>> darting_pos;
    std::ifstream dartFile;
    dartFile.open(darting_file);

    while(dartFile >> size){
        std::vector<double> dpos;
        dpos.resize(size);
        std::string unit;
        for(int i =0; i < size; i++){
            dartFile >> dpos[i];// >> unit;
            //std::cout << min_pos[i] << unit;
        }


        align_conformation(dpos);
        darting_pos.push_back(dpos);
    }
    dartFile.close();

    //! [Loading conformations]

    //! [Loading force field parameters]
    SBL::Potential_energy_parameters_loader parameters_loader;
    parameters_loader.set_file_name(force_field_file);
    parameters_loader.set_is_nanometer(true);//Amber metric scale in nanometer
    parameters_loader.set_is_degree(false);//Amber angles in radian
    parameters_loader.set_is_kilojoule(true);//Amber constants are for joule, not calories
    parameters_loader.set_is_coulomb(true);
    parameters_loader.set_ignore_1_3_interactions(true);
    parameters_loader.load(true);

    SBL::Covalent_structure S;
    SBL::Build_structure_parameters()(structure_loader.get_covalent_structure(0), S);


    //computing hessian at local minimum
    auto hess_ = Hessian_Calculator_Amber(min_pos,S);
    Eigen::MatrixXd Hessian(min_pos.size(),min_pos.size());
    for(int i = 0; i < min_pos.size(); i++){
        for(int j = 0; j < min_pos.size(); j++){
            Hessian(i,j) = hess_.at(i,j);
        }
    }

    SBL::Molecular_potential_energy ecalc;
    double min_energy = Unit_system_traits::value(ecalc(min_pos,S));

    //adjusting min_pos with hessian and gradient
    Energy_Calculator_Amber gcalc;
    SBL::Unit_system_traits::Molar_energy_quantity e_min;
    std::vector<SBL::Molar_energy_gradient_quantity> g_min(min_pos.size());
    Eigen::VectorXd grad(min_pos.size());
    for(int i = 0; i < min_pos.size();i++){
        grad[i] = Unit_system_traits::value(g_min[i]);
    }
    gcalc.compute_energy(min_pos, g_min,e_min,S);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es;
    es.compute(Hessian);
    Eigen::VectorXd h(min_pos.size());
    for(int i = 0; i < h.size();i++)
        h[i] = 0;

    for(int i = 0; i < es.eigenvalues().size();i++){
        double dotg = grad.dot(es.eigenvectors().col(i));
        double lambda = es.eigenvalues()[i];

        if(lambda > 0.01){
            //e(min+hi) = e_min + dotg*hi + lambda/2 * hi^2
            //dotg = -lambda* hi
            //hi = -dotg/lambda
            double hi = -dotg/lambda;
            h = h + hi * es.eigenvectors().col(i);
        }
    }
    for(int i = 0; i < min_pos.size();i++){
        min_pos[i] += h[i];
    }
    align_conformation(min_pos);



    //=======================================================================================================================================
    //========================================================================================================================================
    //=====================================  set simulation parameters  =====================================================================
    //========================================================================================================================================

    WL_Amber::Parameters params_test_adaptative;
    WL_Amber::Physical_systems_parameters params_phy;
    WL_Amber::WL_DS_Parameters params_ds;
    WL_Amber::MS_controllers_parameters params_controller;
    WL_Amber::Move_Set_Parameters params_ms;

    std::vector<int> coords_to_remove = {0,1,2,3,4,6};

    std::get<0>(params_ms[0].params).coords_to_remove = coords_to_remove;
    std::get<1>(params_ms[0].params).minimas = darting_pos;
    std::get<1>(params_ms[0].params).coord_to_remove = coords_to_remove;
    std::get<1>(params_ms[0].params).threshold = darting_threshold;
    std::get<1>(params_ms[0].params).min_eigenvalue = min_eigenvalue;

    params_phy[0].dimension = conformation_loader.get_geometric_model_ensemble()[0].size();
    params_phy[0].coords_to_remove = coords_to_remove;
    params_phy[0].local_mins = darting_pos;

    params_phy[0].S = S;
    params_phy[0].initial_pos = min_pos;//conformation_loader.get_geometric_model_ensemble()[0];
    //params_phy[0].initial_pos = conformation_loader.get_geometric_model_ensemble()[0];

    params_phy[0].emin = -100;
    params_phy[0].emax = max_energy;
    params_phy[0].constraints_file = constraints_file;

    /*params_phy[0].local_minimum = min_pos;
    params_phy[0].Hessian = Hessian;
    params_phy[0].local_minimum_energy = min_energy;*/

    params_ds.base_ds_params.gamma_0 = gamma0;
    params_ds.base_ds_params.learning_rate = -1;
    params_ds.base_ds_params.histo_check_frequency = flat_hist_freq;
    params_ds.base_ds_params.flat_histogram_threshold = flat_hist_threshold;
    params_ds.base_ds_params.density_updater_type = 2;
    params_ds.base_ds_params.accept_new_bins = true;
    params_ds.base_ds_params.energy_levels_continuous = true;
    params_ds.base_ds_params.new_bins_size = bin_size;
    params_ds.base_ds_params.initial_bins = bins_list;
    //params_ds.base_ds_params.one_over_t_algo = WL_Amber::WL_DS_Parameters::One_Over_t_Policy::One_Over_t_Deterministic;


    std::get<0>(params_controller[0].params).use_cone = use_cone;

    std::get<0>(params_controller[0].params).allow_splitting = allow_splitting;
    std::get<0>(params_controller[0].params).update_stopping_time = 7;
    std::get<0>(params_controller[0].params).update_parameters_frequency = 10000;//10000;
    std::get<0>(params_controller[0].params).reduced_dimension = conformation_loader.get_geometric_model_ensemble()[0].size() - coords_to_remove.size();

    std::get<0>(params_controller[0].params).proba_exploration = gaussian_exploration_probability;
    std::get<0>(params_controller[0].params).adaptative = false;
    std::get<0>(params_controller[0].params).proba_cone = proba_cone;
    std::get<0>(params_controller[0].params).radius = gaussian_exploration_sigma;

    params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
    params_ds.base_ds_params.save_events = false;
    params_test_adaptative.save_rate = 1.005;
    params_test_adaptative.debug_display_rate = 10000;

    params_test_adaptative.roll_back_check_frequency = 100;
    //params_test.WL_DS_params
    //WL_Amber WL_test_amber(params_test_adaptative,params_phy,params_ds);
    //WL_test_amber.run_WL(100000000);




    //=======================================================================================================================================
    //========================================================================================================================================
    //=====================================  start simulation  ==============================================================================
    //========================================================================================================================================
    double T = 300; //room temperature

    WL_Amber WL_test_amber(params_test_adaptative,params_ds,params_phy,params_controller,params_ms);
    WL_test_amber.run_WL(num_steps);

    //std::vector<Dihedrals> angles = WL_test_amber.get_data_structure().angles_list;
    //std::vector<std::vector<double>> pos = WL_test_amber.get_data_structure().pos_list;

    std::vector<std::pair<uint64_t,double>> results_cv;
    std::vector<std::tuple<double,double,double>> results_distribution;
    std::vector<std::vector<double>> pos_list = WL_test_amber.get_data_structure().pos_list;

    //compute integral
    for (auto &snap : WL_test_amber.get_snapshots()){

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

        boost::multiprecision::mpfr_float integral_res = 0;
        //boost::multiprecision::mpfr_float error = 0;
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
            double bin_up = snap.ds_snapshot.bin_ranges[i].second;
            double bin_down = snap.ds_snapshot.bin_ranges[i].first;
            boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;

            //integral_res += estimated.convert_to<double>() * snap.ds_snapshot.bin_properties[i].energy_average;//(bin_up + bin_down)/2;
            //std::cout << snap.ds_snapshot.bin_properties[i].energy_average << "    " << (bin_up + bin_down)/2 << std::endl;
            //integral_res += estimated * bin_up;

            //double E = (bin_up + bin_down)/2 * 6.9477 * std::pow(10,-21);
            //double Kb = 1.38064852 * std::pow(10,-23);
            //we simplify the std::pow
            double E = (bin_up + bin_down)/2 * 6.9477;
            double Kb = 1.38064852 / 100.;

            double val = std::exp(-E/(Kb*T));
            //std::cout << val << " " << E << " " << Kb << " " << estimated.convert_to<double>() << std::endl;
            integral_res += val * estimated.convert_to<double>();
            //std::cout << integral_res << std::endl;
        }
        //std::cout << "====" << std::endl;
        results_cv.push_back({snap.ds_snapshot.num_steps,integral_res.convert_to<double>()});
    }

    auto snap = WL_test_amber.get_snapshots().back();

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

    boost::multiprecision::mpfr_float integral_res = 0;
    //boost::multiprecision::mpfr_float error = 0;
    for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
        double bin_up = snap.ds_snapshot.bin_ranges[i].second;
        double bin_down = snap.ds_snapshot.bin_ranges[i].first;
        boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
        results_distribution.push_back({bin_down,bin_up,estimated.convert_to<double>()});
        //std::cout << (bin_up + bin_down)/2 << " " << proba << std::endl;
    }


    std::string filename = output_names + std::string("diala_res.txt");
    std::ofstream myfile;
    myfile.open (filename);

    for(int i = 0; i < results_cv.size(); i++){
        myfile << results_cv[i].first << " " <<results_cv[i].second << std::endl;
    }

    myfile.close();

    std::string filename2 = output_names + "diala_distribution" + ".txt";
    std::ofstream myfile2;
    myfile2.open (filename2);

    //only save the first distribution
    for(int j = 0; j < results_distribution.size() ; j++){
        myfile2 << std::get<0>(results_distribution[j]) << " " << std::get<1>(results_distribution[j]) << " " << std::get<2>(results_distribution[j]) << std::endl;
    }

    myfile2.close();

    std::string filename_connectivity = output_names + "diala_connectivity.txt";
    WL_Stats_Serializer WLSS;
    WLSS.save_connectivity(filename_connectivity,snap);

    std::string filename4 = output_names + "wl_conf_history.txt";
    std::ofstream myfile4;
    myfile4.open (filename4);

    //std::vector<std::vector<double>> pos_list = std::get<2>(results[0]);
    for(auto& pos : pos_list){
        myfile4 << pos.size() << std::endl;
        for(int i = 0; i < pos.size(); i++){
            myfile4 << pos[i] << " ";
        }
        myfile4 << std::endl;
    }
    myfile4.close();
    /*for(int i =0; i < results[0].size(); i++){
        std::cout << results[0][i].first << ": " << results[0][i].second << std::endl;
    }*/

    return 1;

}
