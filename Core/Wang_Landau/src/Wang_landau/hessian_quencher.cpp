
#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>


#include "Force_field_atomic_amber_gradient.hpp"
#include "Force_field_atomic_amber_hess.hpp"

#include "2Dexample.h"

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
#include <SBL/CSB/Least_RMSD_cartesian.hpp>



typedef Conformation                                Sample_type;

class Distance
{
public:
    typedef double      FT;
    typedef Sample_type Point;
    typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Sample_type> Lrmsd;

    FT operator()(const Point& p, const Point& q)const
    {
        return Lrmsd()(p, q);
    }
};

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
    SBL::CSB::Matrix<double > hess(num_atoms,num_atoms);
    ah(pt, C,hess);
    lh(pt, C,hess);
    LJh(pt, C,hess);
    eh(pt, C,hess);
    tah(pt, C,hess);

    return hess;
}

struct Dihedrals{
    double phi;
    double psi;
};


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



class Hessian_Quencher{
public:


    Hessian_Quencher(Covalent_structure C_):C(C_){}


    std::pair<bool,std::vector<double>> operator()(std::vector<double>* initial_pos){


        align_conformation(*initial_pos);
        hess_internal.resize(initial_pos->size(),initial_pos->size(),0);
        grad.resize(initial_pos->size());
        std::vector<int> coordinates_to_remove = {0,1,2,3,4,6};

        std::vector<double> current_pos = *initial_pos;
        int dim = initial_pos->size() - coordinates_to_remove.size();


        //compute the coordinates map for coord to remove:
        std::vector<int> coordinates_map;
        for(int i =0; i < initial_pos->size();i++){
            if(std::find(coordinates_to_remove.begin(),coordinates_to_remove.end(),i) == coordinates_to_remove.end())
                coordinates_map.push_back(i);
        }


        double alpha = 0.05;

        for(int step = 0; step < 1000; step++){

            hessian.resize(initial_pos->size(),initial_pos->size());
            compute_hessian(current_pos);
            compute_energy(current_pos);

            //std::cout << "e " << energy << " " ;

            //hessian = hessian;

            //first thing: remove useless coordinates from hessian
            for(int i =0; i < coordinates_to_remove.size();i++){
                removeColumn(hessian,i);
                removeRow(hessian,i);
            }

            Eigen::VectorXd grad_(grad.size() - coordinates_to_remove.size());
            for(int i = 0; i < grad_.size(); i++){
                grad_[i] = grad[coordinates_map[i]].value();
            }

            //Eigen::MatrixXd hess_inv = hessian.inverse();

            //E(x) = \sum gi xi + hi xi^2 = \sum hi (xi + gi/hi/2)^2 + ...
            Eigen::VectorXd loc_min_(dim);
            for(int i = 0; i < dim; i++){
                loc_min_[i] = 0;
            }

            loc_min_ = - hessian.inverse() * grad_;

            std::cout << loc_min_.norm() << " " ;
            for(int i = 0; i < dim; i++){
                current_pos[coordinates_map[i]] += alpha*loc_min_[i];
            }
        }

        Distance dist;
        std::cout << "dist quenched old " << dist(current_pos,*initial_pos);

        return {true,current_pos};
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



    void compute_energy(std::vector<double>& pos){

        //std::vector<Molar_energy_gradient_quantity> C;
        for(int i =0; i < grad.size();i++){
            grad[i] = 0;
        }
        bg(pos, C, grad);
        ag(pos, C, grad);
        tg(pos, C, grad);
        ljg(pos, C, grad);
        eg(pos, C, grad);
        energy = ecalc(pos, C);


        //compute_dihedrals();
        //std::cout << energy << " " ;
    }

    void compute_hessian(std::vector<double>& pos){
        //compute the hessian
        for(int i =0; i < grad.size();i++){
            for(int j =0; j < grad.size();j++){
                hess_internal.at(i,j) = 0;
            }
        }
        ah(pos, C,hess_internal);
        lh(pos, C,hess_internal);
        LJh(pos, C,hess_internal);
        eh(pos, C,hess_internal);
        tah(pos, C,hess_internal);
        //Molecular_potential_energy_numerical_hessian_angles HC;
        //HC(pos, C,hess_internal);
        for(int i = 0; i < pos.size(); i++){
            for(int j = 0; j < pos.size(); j++){
                hessian(i,j) = hess_internal.at(i,j);
            }
        }

    }

private:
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

    //std::vector<double> pos;
    std::vector<SBL::Molar_energy_gradient_quantity> grad;
    Eigen::MatrixXd hessian;
    SBL::CSB::Matrix<double > hess_internal;
    SBL::Unit_system_traits::Molar_energy_quantity energy;
    Covalent_structure C;
};

struct Options
{
    bool help;

    std::string ffxml_fn;
    std::string conformations_fn;
    std::string pdb_fn;
    std::string output_prefix;
    double      tau_e;
    double      tau_d;
    double      tolerance;
    bool        use_quencher;
    int skip;

    inline Options(void)
        : help(false),
          conformations_fn(""),
          pdb_fn(""),
          output_prefix("quenched_"),
          tau_e(0.001),
          tau_d(0.001),
          tolerance(0.001),
          use_quencher(false),
          skip(1)
    {
    }
};

void parse_command_line(int argc, char *argv[], Options& options)
{
    boost::program_options::options_description description("Options");

    description.add_options()
            ("help,h", boost::program_options::bool_switch(&options.help)->implicit_value(true)->default_value(false), "Print this help message")
            ("conformations,c", boost::program_options::value<std::string>(&options.conformations_fn), "List of conformations")
            ("pdb,p", boost::program_options::value<std::string>(&options.pdb_fn), "PDB file for the covalent structure")
            ("ffxml,f", boost::program_options::value<std::string>(&options.ffxml_fn), "FFXML for the Amber force field")
            ("output-prefix,o", boost::program_options::value<std::string>(&options.output_prefix), "Output prefix to add to all the output files")
            ("use-quencher,q", boost::program_options::bool_switch(&options.use_quencher)->implicit_value(true)->default_value(false), "If true, quench all the conformations before comparison")
            ("tau_e,e", boost::program_options::value<double>(&options.tau_e)->default_value(0.001, "0.001"), "Epsilon value over the energy under which two conformations are considered equal")
            ("tau_d,d", boost::program_options::value<double>(&options.tau_d)->default_value(0.001, "0.001"), "Epsilon value over the distance under which two conformations are considered equal")
            ("skip,s", boost::program_options::value<int>(&options.skip)->default_value(1, "1"), "skip")
            ("tolerance,t", boost::program_options::value<double>(&options.tolerance)->default_value(0.001, "0.001"), "Tolerance factor for the minimizer");

    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
    boost::program_options::notify(vm);

    if(options.help)
    {
        std::cout << description << std::endl;
        exit(EXIT_SUCCESS);
    }
}


template <class OutputIterator>
OutputIterator load_conformations(const std::string& file_name, OutputIterator out,Options options)
{
    std::ifstream in(file_name.c_str());
    assert(in.is_open());
    int i = 0;
    while(!in.eof())
    {
        Sample_type s;
        in >> s;
        if(!in.eof() && i%options.skip == 0)
        {
            *out = new Sample_type(s);
        }
        i++;
        //std::cout << i << std::endl;
    }
    in.close();

    return out;
}

int main(int argv, char** argc){


    Options options;
    parse_command_line(argv, argc, options);

    if(options.conformations_fn.compare("") == 0)
    {
        std::cerr << "Error: Conformations file is mandatory" << std::endl;
        return EXIT_FAILURE;
    }

    std::vector<Sample_type*> conformations;
    if(options.conformations_fn.compare("") != 0)
    {
        std::cout << "Loading conformations ensemble:" << options.conformations_fn << std::endl;
        load_conformations(options.conformations_fn, std::back_inserter(conformations),options);
        std::cout << conformations.size() << " conformations loaded" << std::endl;
    }

    if(options.ffxml_fn.compare("") != 0)
    {
        Potential_energy_parameters_loader parameters_loader;
        parameters_loader.set_file_name(options.ffxml_fn);
        parameters_loader.set_is_nanometer(true);//Amber metric scale in nanometer
        parameters_loader.set_is_degree(false);//Amber angles in radian
        parameters_loader.set_is_kilojoule(true);//Amber constants are for joule, not calories
        parameters_loader.set_is_coulomb(true);
        parameters_loader.set_ignore_1_3_interactions(true);
        parameters_loader.load(true);
    }

    Covalent_structure S;
    if(options.pdb_fn.compare("") != 0)
    {
        Covalent_structure_loader structure_loader;
        structure_loader.add_input_file_name(options.pdb_fn);
        structure_loader.set_coarse_level(0);
        structure_loader.load(true, std::cout);
        Covalent_structure_builder builder;
        Build_structure_parameters()(structure_loader.get_covalent_structure(0), S);
    }
    //Energy_evaluator::s_SE = &S;
    //Gradient_evaluator::s_SG = &S;

    SBL::Molecular_potential_energy energy_comp;
    Hessian_Quencher quench(S);
    //quench.set_tolerance(options.tolerance);

    std::vector<std::pair<bool, Sample_type> > quenched(conformations.size());
    std::vector<double> energies(conformations.size());

    //#ifdef SBL_OPENMP
    //#pragma omp parallel for
    //#endif
    for(unsigned i = 0; i < conformations.size(); i++)
    {
        if(options.use_quencher)
            quenched[i] = quench(conformations[i]);
        else
            quenched[i] = std::make_pair(true, *conformations[i]);
        if(quenched[i].first)
        {
            energies[i] = energy_comp(quenched[i].second,S).value();
            std::cout << "Conformation " << (i+1) << " / " << conformations.size() << ", energy quenched: " << energies[i] << "initial energy " <<
                         energy_comp(*conformations[i],S) << std::endl;
        }
        else
        {
            std::cout << "Conformation " << (i+1) << " / " << conformations.size() << ", quench failed" << std::endl;
        }
    }

    //std::vector<std::pair<double,int>> energy_index;
    std::vector<double> indexes;
    std::ofstream out_conformations((options.output_prefix + "_conformations.txt").c_str());
    std::ofstream out_energies((options.output_prefix + "_energies.txt").c_str());
    std::ofstream out_s2q((options.output_prefix + "_samples_to_quench.txt").c_str());
    Distance distance;
    for(unsigned i = 0; i < conformations.size(); i++)
    {
        if(quenched[i].first)
        {

            double min_dist = 1000000;
            double min_dist2 = 10000000;
            int min_index = -1;
            int index = -1;

            for(auto& j : indexes){

                double dist = distance(quenched[i].second,quenched[j].second);
                if(dist < min_dist){
                    min_dist = dist;
                    min_index = j;
                }
            }

            /*for(int j = 0; j < i; j++){

                double dist2 = distance(quenched[i].second,quenched[j].second);
                if(dist2 < min_dist2) min_dist2 = dist2;
            }*/
            if(min_dist < options.tau_d) index = min_index;

            std::cout << i <<  " min dist " << min_dist << " min index " << min_index <<  "\n";

            if(index < 0){

                index = indexes.size();
                //energy_index.push_back({energies[i],index});
                indexes.push_back(i);
                out_s2q << i << " " << index << std::endl;
                out_conformations << quenched[i].second << std::endl;
                out_energies << energies[i] << std::endl;
            }
            else{
                out_s2q << i << " " << index << std::endl;
            }
        }

        //out_s2q << i << " " << i << std::endl;
        //out_energies << energies[i] << " " << energy_comp(*conformations[i]) << std::endl;
    }

    out_conformations.close();
    out_energies.close();
    out_s2q.close();


    std::cout << std::endl << "final number of conformation: " << indexes.size();

    for(unsigned i = 0; i < conformations.size(); i++)
    {
        delete conformations[i];
        // if(quenched[i].first)
        // 	delete quenched[i].second;
    }

    return 0;

}
