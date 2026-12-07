#ifndef _HMC_POLYTOPE_SAMPLER_HPP
#define _HMC_POLYTOPE_SAMPLER_HPP

#include "HMC_internal_DP.hpp"
#include "HMC_internal_MP.hpp"

#include <CGAL/Cartesian.h>
#include <CGAL/MP_Float.h>
#include <CGAL/Lazy_exact_nt.h>
#include <CGAL/Quotient.h>

namespace SBL{
namespace GT{


std::vector<std::vector<double> > read_CSV_Matrix(std::string filename){
    //std::cout << filename;
    std::ifstream  data(filename);
    std::string line;
    std::vector<std::vector<double> > parsedCsv;
    while(std::getline(data,line))
    {
        std::stringstream lineStream(line);
        std::string cell;
        std::vector<double> parsedRow;
        while(std::getline(lineStream,cell,','))
        {
            parsedRow.push_back(std::stod(cell));
            //std::cout << std::stod(cell) << " ";
        }
        //std::cout << std::endl;
        parsedCsv.push_back(parsedRow);
    }

    return parsedCsv;
}

template <class T=void>
class T_HMC_polytope_sampler{
private:

    class CGAL_Kernel_Exact{
    public:
            using FT = typename CGAL::Lazy_exact_nt<CGAL::Quotient<CGAL::MP_Float>>;
    };

    class CGAL_Kernel_Interval{
    public:
            using FT = typename CGAL::Interval_nt_advanced;
    };
protected:
    double* A = 0;
    double* b = 0;
    unsigned int dim = 0;
    unsigned int nbr_hyperplanes = 0;

    double dist = 100;
    double max_reflections = 100;

    double a = 1; //a is the recall force of the "spring" in HMC steps. It's deduced from the variance of the gaussian by a = 1/(2*sigma^2)

    std::vector<double> x_current;
    std::vector<double> u_current;

    std::vector<double> x_proposed;
    std::vector<double> u_proposed;

    std::default_random_engine rng;

    // to record all samples
    std::vector < std::vector<double> > samples;

public:
    unsigned int get_dimension() const {return dim;}
    double get_current_ith_coord(unsigned i) {return x_current[i];}

    T_HMC_polytope_sampler(std::string file_A,std::string file_b,double sigma,int max_reflections_,double dist_,std::string starting_pt_file):
        a(1./(2*sigma*sigma)),max_reflections(max_reflections_),dist(dist_){

        char null_str[] = "";
        char *argv[] = {null_str, NULL};
        int argc = sizeof(argv) / sizeof(char*) - 1;
        iRRAM_initialize(argc,argv);

        std::random_device dev;
        rng = std::default_random_engine(dev());

        std::vector<std::vector<double> > A_ = read_CSV_Matrix(file_A);
        std::vector<std::vector<double> > b_ = read_CSV_Matrix(file_b);

        nbr_hyperplanes = b_.size();
        dim = A_[0].size();

        A = new double [dim*nbr_hyperplanes];
        b = new double [nbr_hyperplanes];

        for(int i = 0; i < dim; i++){
            for(int j = 0; j < nbr_hyperplanes; j++){
                A[i*nbr_hyperplanes + j] = A_[j][i];
            }
        }
        for(int j = 0; j < nbr_hyperplanes; j++){
            b[j] = b_[j][0];
        }

        std::cout << "number of hyperplanes: " << nbr_hyperplanes << std::endl;
        std::cout << "dimension : " << dim << std::endl;

        x_current = std::vector<double>(dim,0);
        if(starting_pt_file != ""){
            std::vector<std::vector<double>> vec = read_CSV_Matrix(starting_pt_file);
            for(int i = 0; i < dim; i++){
                x_current[i] = vec[i][0];
            }
        }

        u_current = std::vector<double>(dim,0);
        sample_u_current();

        x_proposed = x_current;
        u_proposed = u_current;

        std::cout << "checking if point in convex" << std::endl;
        std::vector<typename CGAL_Kernel_Exact::FT> x_cgal(dim);
        for(int i = 0; i < dim; i++){
            x_cgal[i] = x_proposed[i];
        }
        if(!is_in_convex_interior<CGAL_Kernel_Exact>(x_cgal.data(),A,b,dim,nbr_hyperplanes)){
            std::cout << "not in convex" << std::endl;
            throw "Initial point is not in convex!";
        }
    }


    int step(){
        sample_u_current();
        for(int i = 0; i < dim; i++){
            x_proposed[i] = x_current[i];
            u_proposed[i] = u_current[i];
        }

        double nsteps = HMC_internal_DP(x_proposed.data(),u_proposed.data(),A,b, dim, nbr_hyperplanes,a,dist,max_reflections);

        bool is_in_convex = false;
        try{
            CGAL::Interval_nt_advanced::Protector P;
            //std::cout << "TRY " << std::endl;
            std::vector<typename CGAL_Kernel_Interval::FT> x_cgal(dim);
            for(int i = 0; i < dim; i++){
                    x_cgal[i] = x_proposed[i];
            }

            is_in_convex = is_in_convex_interior<CGAL_Kernel_Interval>(x_cgal.data(),A,b,dim,nbr_hyperplanes);
            //is_in_convex = is_in_convex_interior<Kernel_DP>(x_,A,b,dim,nbr_hyperplanes);
            //std::cout << "END " << std::endl;
        }
        catch (CGAL::Uncertain_conversion_exception&) {
                //std::cout << "CTCH " << std::endl;
                std::vector<typename CGAL_Kernel_Exact::FT> x_cgal(dim);
                for(int i = 0; i < dim; i++){
                        x_cgal[i] = x_proposed[i];
                }
                is_in_convex = is_in_convex_interior<CGAL_Kernel_Exact>(x_cgal.data(),A,b,dim,nbr_hyperplanes);
                //std::cout << "END CATCH" << std::endl;
        }


        if(!is_in_convex){

            for(int i = 0; i < dim; i++){
                x_proposed[i] = x_current[i];
                u_proposed[i] = u_current[i];
            }

            Data_MP data;
            data.A = A;
            data.b = b;
            data.dim = dim;
            data.max_reflections = max_reflections;
            data.nbr_hyperplanes = nbr_hyperplanes;
            data.travel_time = dist;
            data.u = u_proposed.data();
            data.x = x_proposed.data();
            data.a = a;
            std::cout << "iramm" << std::endl;
	    
            nsteps = iRRAM::exec(HMC_internal_MP,data);
        }

        if(nsteps <= max_reflections){
            for(int i = 0 ; i < dim; i++){
                x_current[i] = x_proposed[i];
                u_current[i] = u_proposed[i];
            }
        }
        return nsteps;
    }//step()

    void record_current() {

        std::vector<double> current_sample;
        for(int i = 0; i < this->get_dimension(); i++){
            current_sample.push_back (this->get_current_ith_coord(i));
        }
        samples.push_back(current_sample);
    }

    void sample_u_current(){
        std::normal_distribution<double> normal(0,1);
        for(int i = 0; i < dim; i++){
            u_current[i] = normal(rng);
        }
    }

    void save_samples(std::string ofname) const{
        std::cout << "Dumping samples into " << ofname << "\n";
        std::ofstream out(ofname);
        for(unsigned i=0; i < samples.size(); i++){
            for(int j = 0; j < this->get_dimension(); j++){
                out << samples[i][j] << " ";
            }
            out << "\n";
        }
        out.close();
    }

};

}
}


#endif
