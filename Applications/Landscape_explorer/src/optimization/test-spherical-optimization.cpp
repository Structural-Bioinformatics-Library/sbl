
#include "coin/IpIpoptApplication.hpp"
#include "Spherical_optimizer.hpp"
#include <boost/program_options/options_description.hpp>
#include <boost/program_options/variables_map.hpp>
#include <boost/program_options/parsers.hpp>
#include <iostream>

using namespace Ipopt;

struct Options
{

  //for the moment the starting point(center of the hypershere on which the optimization is performed)
  std::string config_file;
  double displace_delta;
};



void parse_command_line(int argc, char *argv[], Options& options){

  boost::program_options::options_description description("Options");

  description.add_options()
    ("config-file,c", boost::program_options::value<std::string>(&options.config_file), "Configuration file")
    ("displace-delta,d", boost::program_options::value<double>(&options.displace_delta), "Delta displace");

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

}

Number* load_center_point_from_file( Options& options){

  std::ifstream in(options.config_file.c_str());
  Number* center;
  std::cout<<"Filename"<<options.config_file.c_str()<<std::endl;
  while(!in.eof())
    {
      std::string str1;

      in >> str1;

      if(str1.compare("InitPoint") == 0){
	unsigned dimension;
	in >> dimension;
	double coord;

	center = new Number[dimension];
	for (unsigned i = 0; i < dimension; i++){
	  in >> coord;
	  center[i] = coord;
	}
	std::cout<<"InitPoint dimension is" << dimension<<std::endl;
	in.close();
	return center;
      }
    }
  in.close();
  return center;
}

Number load_displace_delta_from_file(Options& options){
  std::ifstream in(options.config_file.c_str());
  double displace_delta; 
  while(!in.eof())
    {
      std::string str1;
      in >> str1;
      if(str1.compare("Delta") == 0){
	std::string str2;
	in >> str2; 
	std::istringstream iss(str2);
	iss >> displace_delta;
	in.close();
	return displace_delta;

      }
      
    }
  return displace_delta;
}
int main(int argv, char* argc[])
{

  Options options;
  parse_command_line(argv,argc, options);


  std::cout<<"Loading center point"<<std::endl;
  // Number displace_delta = load_displace_delta_from_file(options);

  Number* center = load_center_point_from_file(options);
  Number* init_point = new Number[3*NATOMS]; 
  std::cout<<"Loaded center point"<<std::endl;

  // Create a new instance of your nlp
  //  (use a SmartPtr, not raw)
  SmartPtr<TNLP> nlp = new SphericalOptimizer();

  ((SphericalOptimizer*) &*nlp)->set_center(center);
  ((SphericalOptimizer*) &*nlp)->set_displace_delta(options.displace_delta);

  for (unsigned i =0; i< 3*NATOMS; i++) init_point[i] = center[i];
  MC_toolbox mc;
  mc.uniform_displace_on_sphere(options.displace_delta, init_point, NATOMS);
  ((SphericalOptimizer*) &*nlp)->set_init_point(init_point);

  // Create a new instance of IpoptApplication
  //  (use a SmartPtr, not raw)

  SmartPtr<IpoptApplication> app = IpoptApplicationFactory();
  app->RethrowNonIpoptException(true);
  //  app->Options()->SetNumericValue("bound_relax_factor",0);
  app->Options()->SetNumericValue("tol", 1e-7);
  app->Options()->SetStringValue("hessian_approximation" , "limited-memory");
  app->Options()->SetStringValue("output_file", "ipopt.out");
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
