
#include "coin/IpIpoptApplication.hpp"
#include "Unconstrained_optimizer.hpp"
#include <boost/program_options/options_description.hpp>
#include <boost/program_options/variables_map.hpp>
#include <boost/program_options/parsers.hpp>
#include <iostream>
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

//#include <SBL/Models/BLN_conformation.hpp>
//#include <SBL/Models/File_loader_for_points_d_with_energy.hpp>
//#include <SBL/Models/Points_d_file_loader.hpp>
//using namespace SBL;
//using namespace Models;
using namespace Ipopt;

// typedef CGAL::Cartesian_d<double>          Kernel_d; 

// typedef T_BLN_conformation<Kernel_d>      Sample_rep; 

// typedef T_Points_d_file_loader<Kernel_d::Point_d>                             File_loader; 

struct Options
{

  //for the moment the starting point(center of the hypershere on which the optimization is performed)
  std::string config_file;
  // binary file containing the points
  std::string bin_file;

  double tolerance;
};



void parse_command_line(int argc, char *argv[], Options& options){

  boost::program_options::options_description description("Options");

  description.add_options()
    ("config-file,c", boost::program_options::value<std::string>(&options.config_file), "Configuration file");

  description.add_options()
    ("bin-file,x", boost::program_options::value<std::string>(&options.bin_file), "Configuration file");

  description.add_options()
    ("tolerance,t", boost::program_options::value<double>(&options.tolerance), "Tolerance for the IPOPT");

  
  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

}

// template<class OutputIterator>
// OutputIterator load_from_bin(const Options& options, OutputIterator out)
// {
//   std::ifstream in(options.bin_file.c_str());
//   if(!in.is_open())
//     {
//       std::cerr << "Cannot open trrt file !" << std::endl;
//       exit(EXIT_FAILURE);

//     }
//  std::ifstream in_bin(options.bin_file.c_str(), std::ios::binary);

//   boost::archive::binary_iarchive* bin = new boost::archive::binary_iarchive(in_bin);
//   std::cout<<"Opened"<<std::endl;
//   std::list<Sample_rep*> samples;
//   *bin >> samples;
//   delete bin;
//   in_bin.close();

//   for(typename std::list<Sample_rep*>::const_iterator 
// 	it = samples.begin(); it != samples.end(); it++)
//     {
//       double energy = e_eval(**it);
//       *out = new Sample_rep(**it);
//       out++;
//     }
  
//   return out;
// }

Number* load_init_point_from_file( Options& options){

  std::ifstream in(options.config_file.c_str());
  Number* init_point;
  std::cout<<"Filename"<<options.config_file.c_str()<<std::endl;
  while(!in.eof())
    {
      std::string str1;

      in >> str1;

      if(str1.compare("InitPoint") == 0){
	unsigned dimension;
	in >> dimension;

	double coord;

	init_point = new Number[dimension];
	for (unsigned i = 0; i < dimension; i++){
	  in >> coord;
	  init_point[i] = coord;
	}
	std::cout<<"InitPoint dimension is" << dimension<<std::endl;
	in.close();
	return init_point;
      }
    }
  in.close();
  return init_point;
}
Number* load_points_from_file( Options& options){

  std::ifstream in(options.config_file.c_str());
  Number* init_point;
  std::cout<<"Filename"<<options.config_file.c_str()<<std::endl;
  while(!in.eof())
    {
      std::string str1;

      in >> str1;

      if(str1.compare("InitPoint") == 0){
	unsigned dimension;
	in >> dimension;

	double coord;

	init_point = new Number[dimension];
	for (unsigned i = 0; i < dimension; i++){
	  in >> coord;
	  init_point[i] = coord;
	}
	std::cout<<"InitPoint dimension is" << dimension<<std::endl;
	in.close();
	return init_point;
      }
    }
  in.close();
  return init_point;
}

int main(int argv, char* argc[])
{

  Options options;
  parse_command_line(argv,argc, options);

  Number* init_point = load_init_point_from_file(options); 
  std::cout<<"Loaded init point"<<std::endl;

  // Create a new instance of your nlp
  //  (use a SmartPtr, not raw)
  SmartPtr<TNLP> nlp = new UnconstrainedOptimizer();

  ((UnconstrainedOptimizer*) &*nlp)->set_init_point(init_point);

  // Create a new instance of IpoptApplication
  //  (use a SmartPtr, not raw)

  SmartPtr<IpoptApplication> app = IpoptApplicationFactory();
  app->RethrowNonIpoptException(true);
  //  app->Options()->SetNumericValue("bound_relax_factor",0);
  std::cout<<"Tolerance "<<options.tolerance<<std::endl;
  app->Options()->SetNumericValue("tol",options.tolerance);
  app->Options()->SetStringValue("hessian_approximation" , "limited-memory");
  app->Options()->SetStringValue("output_file", "ipopt.out");
  app->Options()->SetIntegerValue("print_level",5);

  // app->Options()->SetStringValue("derivative_test","first-order");

  std::cout<<"  Initialize the IpoptApplication and process the options "<<std::endl;
  // Initialize the IpoptApplication and process the options
  ApplicationReturnStatus status;
  status = app->Initialize();
  if (status != Solve_Succeeded) {
    std::cout << std::endl << std::endl << "*** Error during initialization!" << std::endl;
    return (int) status;
  }

  // Ask Ipopt to solve the problem
  status = app->OptimizeTNLP(nlp);

  if (status == Solve_Succeeded) {
    std::cout << std::endl << std::endl << "*** The problem solved!" << std::endl;
  }
  else {
    std::cout << std::endl << std::endl << "*** The problem FAILED!" << std::endl;
  }

  // As the SmartPtrs go out of scope, the reference count
  // will be decremented and the objects will automatically
  // be deleted.

  return (int) status;
}
