#ifndef AMBER_PHYSICAL_SYSTEM_H
#define AMBER_PHYSICAL_SYSTEM_H

#include "Force_field_atomic_amber_gradient.hpp"

#ifdef SBL_AMBER_HESSIAN
#include "Force_field_atomic_amber_hess.hpp"
#endif

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Molecular_covalent_structure_constraints_for_proteins.hpp>
#include <SBL/CSB/Real_value_function_minimizer_LBFGS.hpp>

#include <Eigen/Geometry>

using namespace SBL;

//special namespace for helper function to avoid name collisions
namespace Helper_Functions_Amber{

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

Eigen::Matrix3d get_matrix(Eigen::Vector3d a,Eigen::Vector3d b){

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


//we do this special class to have a energy gradient evaluator without unit to interface it easily with other libraries (for minimisation)
class Gradient_evaluator_No_Units
{
public:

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
};
Covalent_structure* Gradient_evaluator_No_Units::s_SG = 0;


class Minimizer{
public:
    std::vector<double> operator()(auto& C,auto& coord_vec){

        Gradient_evaluator_No_Units::s_SG = &C;
        LBFGSpp::LBFGSParam<double> param;
        param.epsilon = 0.001;
        param.max_iterations = 1000;
        LBFGSpp::LBFGSSolver<double> solver(param);
        Gradient_evaluator_No_Units eval;
        double fx;
        Eigen::VectorXd x(coord_vec.size());
        for(int i = 0; i < x.size(); i++){
            x[i] = coord_vec[i];
        }
        int niter = solver.minimize(eval, x, fx);
        std::vector<double> y(x.size());
        for(int i = 0; i < x.size(); i++)
            y[i] = x[i];
        align_conformation(y);

        return y;
    }
};


}

struct Dihedrals{
    double phi;
    double psi;
};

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

#ifdef SBL_AMBER_HESSIAN
        Eigen::MatrixXd hessian;
        SBL::CSB::Matrix<double> hess_internal;
#endif

    public:
        double get_energy() const {return Unit_system_traits::value(energy);}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}

        //NOTE: why do we do these strange casts here?
        //REASON: you cannot convert std::vector<some boost unit> to std::vector<double>
        //However, the unit system is just a compiler thing, therefore the underlying data is still double
        //This relies on the assumption that the unit system do not do anything stupid and add data at run time
        //This might be a UB though.
        std::vector<double>& get_grad(){return *((std::vector<double>*)&grad);}
        const std::vector<double>& get_grad()const {return *((std::vector<double>*)&grad);}

        double* get_grad_as_C_array(){return (double*)grad.data();}

        Dihedrals get_dihedrals() {return angles;}

#ifdef SBL_AMBER_HESSIAN
        Eigen::MatrixXd& get_hessian(){return hessian;}
#endif

    };

    class Initial_Parameters{
    public:
        //unsigned int dimension;

        SBL::Covalent_structure S;
        std::vector<double> initial_pos;

        double emin;
        double emax;

        std::string constraints_file = "";

        //std::vector<double> local_min;
        std::vector<int> coords_to_remove;
    };

    typedef SBL::CSB::T_Molecular_covalent_structure_constraints_for_proteins<SBL::Covalent_structure, std::vector<double>> Constraints;

public:

    Physical_System_Amber() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Physical_System_Amber(Initial_Parameters parameters)
    {
        initial_pos = parameters.initial_pos;
        //dim = parameters.dimension;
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

        //minima_conf = parameters.local_mins;
        internal_vec = Eigen::VectorXd(initial_pos.size() - parameters.coords_to_remove.size());

        Helper_Functions_Amber::Minimizer minimizer;
        std::vector<double> minima_ = minimizer(C,parameters.initial_pos);
        minima = Eigen::VectorXd (initial_pos.size() - parameters.coords_to_remove.size());
        for(int j = 0; j < minima.size(); j++){
            minima[j] = minima_[coordinates_map[j]];
        }


        /*for(int i = 0; i < parameters.local_mins.size();i++){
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
                Helper_Functions_Amber::removeColumn(H,parameters.coords_to_remove[j]-j);
                Helper_Functions_Amber::removeRow(H,parameters.coords_to_remove[j]-j);
            }

            minima_hess.push_back(H);
            minima_E.push_back(conf.get_energy());

        }*/
        get_starting_sample(&conf);
        //sampled_min = get_closest_min(&conf);
    }

    /*int get_closest_min(const Conformation* const conf){
        for(int i = 0; i < internal_vec.size(); i++){
            internal_vec[i] = conf->get_data()[coordinates_map[i]];
        }
        return get_closest_min(internal_vec);
    }*/

    /*int get_closest_min(Eigen::VectorXd& x){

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
    }*/

    void compute_energy(Conformation* conf){

        compute_energy_internal(conf);
        //compute_hessian(conf);

        return;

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

#ifdef SBL_AMBER_HESSIAN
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
#endif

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

        //if(!no_constraints) in_box = constraints(pt->get_data());//  (phi > min_phi) && (phi < max_phi) && (psi > min_psi) && (psi < max_psi);

        return (pt->get_energy() < emax)&&(pt->get_energy() > emin);// && in_box && closest_min == sampled_min;// && neg_eig == false;
    }

    //!
    //! \brief check_boundary_condition_slow we do nothing more than with fast as the boundary condition is trivial here
    //! \param pt
    //! \return
    //!
    bool check_boundary_condition_slow(const Conformation* const pt){

        Helper_Functions_Amber::Minimizer minimizer;
        std::vector<double> y = minimizer(C,pt->get_data());
        for(int i = 0; i < internal_vec.size(); i++){
            internal_vec[i] = y[coordinates_map[i]];
        }
        double dist = (internal_vec - minima).norm();

        return dist < 0.1;
    }

    void get_starting_sample(Conformation* conf){
        conf->get_data() = initial_pos;
        conf->get_grad().resize(initial_pos.size());
#ifdef SBL_AMBER_HESSIAN
        conf->hess_internal = SBL::CSB::Matrix<double>(initial_pos.size(),initial_pos.size());
        conf->hessian = Eigen::MatrixXd(initial_pos.size(),initial_pos.size());
#endif
        compute_energy_internal(conf);
    }

    //unsigned int get_dimension(){return dim;}

public:
    Conformation move_set_internal_conf;

    std::vector<double> initial_pos;

    //unsigned int dim;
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

#ifdef SBL_AMBER_HESSIAN
    Bond_angle_hessian_contribution ah;
    Bond_length_hessian_contribution lh;
    Lennard_Jones_hessian_contribution LJh;
    Electrostatic_hessian_contribution eh;
    Torsion_angle_hessian_contribution tah;
#endif

    SBL::Covalent_structure C;

    Eigen::VectorXd minima;
    //std::vector<Eigen::VectorXd> minima;
    //std::vector<std::vector<double>> minima_conf;
    //std::vector<Eigen::MatrixXd> minima_hess;
    //std::vector<double> minima_E;
    std::vector<int> coordinates_map;
    Eigen::VectorXd internal_vec;
};

#endif // AMBER_PHYSICAL_SYSTEM_H
