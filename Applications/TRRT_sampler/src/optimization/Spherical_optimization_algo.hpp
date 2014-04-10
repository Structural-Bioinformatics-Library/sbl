
#include "coin/IpIpoptApplication.hpp"
#include "Spherical_optimizer.hpp"
#include <boost/program_options/options_description.hpp>
#include <boost/program_options/variables_map.hpp>
#include <boost/program_options/parsers.hpp>
#include <iostream>

using namespace Ipopt;

class Spherical_optimization_algo{


public:
  Number* operator()(Number displace_delta, Number* q_center, Number* q_init)
{
  //std::cout<<"Loading center point"<<std::endl;

  Number* center = new Number[3*NATOMS];
  Number* init_point = new Number[3*NATOMS];

  //Init the center point

  for(unsigned i = 0; i < 3*NATOMS; i++)
    center[i] = q_center[i];

  //Init the starting point for optimization 

  for(unsigned i = 0; i < 3*NATOMS; i++)
    init_point[i] = q_init[i];

  // Create a new instance of your nlp
  //  (use a SmartPtr, not raw)
  SmartPtr<TNLP> nlp = new SphericalOptimizer();

  // Set the origin of the sphere, its radius and the starting point on the sphere 
  ((SphericalOptimizer*) &*nlp)->set_center(center);
  ((SphericalOptimizer*) &*nlp)->set_init_point(init_point);

  ((SphericalOptimizer*) &*nlp)->set_displace_delta(displace_delta);
  // Create a new instance of IpoptApplication

  SmartPtr<IpoptApplication> app = IpoptApplicationFactory();
  app->RethrowNonIpoptException(true);
  //  app->Options()->SetNumericValue("bound_relax_factor",0);
  app->Options()->SetNumericValue("tol", 1e-7);
  app->Options()->SetStringValue("hessian_approximation" , "limited-memory");
  app->Options()->SetStringValue("output_file", "ipopt.out");
  app->Options()->SetIntegerValue("print_level",0);
  // app->Options()->SetIntegerValue("print_frequency_iter",0);

  // app->Options()->SetStringValue("derivative_test","first-order");

  //std::cout<<"  Initialize the IpoptApplication and process the options "<<std::endl;
  // Initialize the IpoptApplication and process the options
  ApplicationReturnStatus status;
  status = app->Initialize();
  if (status != Solve_Succeeded) {
     std::cout << std::endl << std::endl << "*** Error during initialization!" << std::endl;
  }


  // Ask Ipopt to solve the problem
  status = app->OptimizeTNLP(nlp);

  if (status != Solve_Succeeded && status != Solved_To_Acceptable_Level){ 
    status = app->ReOptimizeTNLP(nlp);
  std::cout<<"Status rerun : "<<status<<std::endl;
  }
  
  // if (status == Solve_Succeeded) {
  //   std::cout << std::endl << std::endl << "*** The problem solved!" << std::endl;
  // }
   // if (status != Solve_Succeeded) {

   //   std::cout << std::endl << std::endl << "*** The problem FAILED!" << std::endl;
   // }

  // As the SmartPtrs go out of scope, the reference count
  // will be decremented and the objects will automatically
  // be deleted.
  Number* q_sol = new Number[3*NATOMS];
  if (status == Solve_Succeeded || status == Solved_To_Acceptable_Level )
    q_sol = ((SphericalOptimizer*) &*nlp)->get_quenched_point();
  else q_sol = NULL;


  return q_sol;

}
};
