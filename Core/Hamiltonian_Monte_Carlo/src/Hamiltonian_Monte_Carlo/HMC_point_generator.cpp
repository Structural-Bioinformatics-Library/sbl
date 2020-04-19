// ./HMC_point_generator.exe -A ../../../demos/data/10cube_A.csv -b ../../../demos/data/10cube_b.csv -n 10

#include "HMC_internal_DP.hpp"
#include "HMC_internal_MP.hpp"
#include <string>
#include <fstream>
#include <random>
#include <boost/program_options.hpp>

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


class Sampler{
protected:
    double* A = 0;
    double* b = 0;
    unsigned int dim = 0;
    unsigned int nbr_hyperplanes = 0;

    double dist = 100;
    double max_reflections = 100;

    int a = 1; // xfc at aug.: ???

    std::vector<double> x_current;
    std::vector<double> u_current;

    std::vector<double> x_proposed;
    std::vector<double> u_proposed;

    std::default_random_engine rng;

public:
  unsigned int get_dimension() const {return dim;}
  double get_current_ith_coord(unsigned i) {return x_current[i];}

    Sampler(std::string file_A,std::string file_b,int a_,int max_reflections_,double dist_):
        a(a_),max_reflections(max_reflections_),dist(dist_){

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
        u_current = std::vector<double>(dim,0);
        sample_u_current();

        for(int i = 0; i < dim; i++){
            x_current[i] = 0.9999999999999;
        }

        x_proposed = x_current;
        u_proposed = u_current;
    }


    int step(){
        sample_u_current();
        for(int i = 0; i < dim; i++){
            x_proposed[i] = x_current[i];
            u_proposed[i] = u_current[i];
        }

        double nsteps = HMC_internal_DP(x_proposed.data(),u_proposed.data(),A,b, dim, nbr_hyperplanes,a,dist,max_reflections);

        if(!is_in_convexe<Kernel_DP>(x_proposed.data(),A,b,dim,nbr_hyperplanes)){

            for(int i = 0; i < dim; i++){
                x_proposed[i] = x_current[i];
                u_proposed[i] = u_current[i];
            }

            HMC_MP::Data_MP data;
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

            //std::cout << "A"  << std::endl;
            nsteps = iRRAM::iRRAM_exec(HMC_MP::HMC_internal_MP,data);
        }

        if(nsteps <= max_reflections){
            for(int i = 0 ; i < dim; i++){
                x_current[i] = x_proposed[i];
                u_current[i] = u_proposed[i];
            }
        }
        return nsteps;
    }

    void sample_u_current(){
        std::normal_distribution<double> normal(0,1);
        for(int i = 0; i < dim; i++){
            u_current[i] = normal(rng);
        }
    }




};

    /*int irram_step(int fake_data){
        int dim = init_val.dim;
        int nbr_hyperplanes = init_val.nbr_hyperplanes;

        std::vector<iRRAM::REAL> x(dim);
        std::vector<iRRAM::REAL> u(dim);

        for(int i = 0; i < dim; i++){
            x[i] = x_current[i];
            u[i] = u_current[i];
        }

        iRRAM::REAL a = init_val.a;

        int nsteps;

        iRRAM::REAL dist = init_val.travel_time;

        nsteps = HMC_MP::HMC_internal(x,u,A,b, dim, nbr_hyperplanes,a,dist,init_val.max_reflections);

        //std::cout << std::endl << "final pos" << std::endl;
        for(int i = 0 ; i < dim; i++){
            init_val.x_[i] = x[i].as_double();
            init_val.u_[i] = u[i].as_double();
            //iRRAM::cout << x[i] << " ";
        }
        std::cout << std::endl;

        return nsteps;
    }*/


int main(int argc, char *argv[]){

    boost::program_options::options_description description("Options");
    std::string A;
    std::string b;
    uint64_t num_steps;
    double travel_time;
    int max_reflections;
    std::string output_file;
    double sigma;


    description.add_options()
      ("help,h", "produce help message")
      ("A,A", boost::program_options::value<std::string>(&A), "File containnig the A part of the hyperplane equation Ax = b")
      ("b,b", boost::program_options::value<std::string>(&b), "File containnig theb part of the hyperplane equation Ax = b")
      ("travel_time,t", boost::program_options::value<double>(&travel_time)->default_value(1.), "travel time per step")
      ("max_reflections,M", boost::program_options::value<int>(&max_reflections)->default_value(100), "Maximum number of reflections per step")
      ("sigma", boost::program_options::value<double>(&sigma)->default_value(1), "Variance of the Gaussian (centered in 0)")
      ("num_steps,n", boost::program_options::value<uint64_t>(&num_steps), "Number of steps")
      // xfc at aug.: -o does not work here
      ("output,o", boost::program_options::value<std::string>(&output_file), "Output file")
    ;

    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
    boost::program_options::notify(vm);

    // print help
    if (vm.count("help")) {
      std::cout << description << "\n";
      return 1;
    }
    // 
    if (!vm.count("A")){
      std::cout << "Matrix A for Ax=b must be passed. Exiting.\n";
      return 1;
    }
    if (!vm.count("b")){
      std::cout << "Vector b for Ax=b must be passed. Exiting.\n";
      return 1;
    }
    
    Sampler s(A,b,sigma,max_reflections,travel_time);
    for(int i = 0; i < num_steps; i++){
      s.step();
      // xfc at aug.: < 1  replated by get_dimension()
      for(int i = 0; i < s.get_dimension(); i++){
	std::cout << s.get_current_ith_coord(i) << " " ;
      }
      std::cout << "\n";
    }
    return 1;
}


