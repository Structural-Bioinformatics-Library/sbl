#ifndef _UNCONSTRAINED_OPTIMIZATION_ALGO_HPP_
#define _UNCONSTRAINED_OPTIMIZATION_ALGO_HPP_

#include "coin/IpIpoptApplication.hpp"
#include "Unconstrained_optimizer.hpp"
#include <boost/program_options/options_description.hpp>
#include <boost/program_options/variables_map.hpp>
#include <boost/program_options/parsers.hpp>
#include <iostream>

using namespace Ipopt;

class Unconstrained_optimization_algo{


public:
  Number* operator()(Number* q_init)
{
  //std::cout<<"Loading center point"<<std::endl;

  Number* center = new Number[3*NATOMS];
  Number* init_point = new Number[3*NATOMS];

  //Init the center point

  for(unsigned i = 0; i < 3*NATOMS; i++)
    init_point[i] = q_init[i];

  // Create a new instance of your nlp
  //  (use a SmartPtr, not raw)
  SmartPtr<TNLP> nlp = new UnconstrainedOptimizer();

  // Set the origin of the sphere, its radius and the starting point on the sphere 
  ((UnconstrainedOptimizer*) &*nlp)->set_init_point(init_point);

  // Create a new instance of IpoptApplication

  SmartPtr<IpoptApplication> app = IpoptApplicationFactory();
  app->RethrowNonIpoptException(true);
  //  app->Options()->SetNumericValue("bound_relax_factor",0);
  app->Options()->SetNumericValue("tol", 1e-3);
  app->Options()->SetStringValue("hessian_approximation" , "limited-memory");
  app->Options()->SetStringValue("output_file", "ipopt.out");
  app->Options()->SetIntegerValue("print_level",0);
  app->Options()->SetIntegerValue("max_iter",1000);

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
  }
  

  Number* q_sol = new Number[3*NATOMS];
  if (status == Solve_Succeeded || status == Solved_To_Acceptable_Level )
    q_sol = ((UnconstrainedOptimizer*) &*nlp)->get_quenched_point();
  else q_sol = NULL;


  return q_sol;

}

  template <class PointD>
  std::pair<bool, PointD> operator()(const PointD& p)
  {
    
    //transform coords in appropriate format in order to perform uniform displace
    Number p_arr[p.dimension()];
    for(unsigned i = 0; i < p.dimension(); i++) 
      p_arr[i] = (Number)CGAL::to_double(p[i]);
        

    Number* psol_arr = (*this)(p_arr);

    if(psol_arr == NULL) 
      return std::make_pair(false, PointD());
    else
      {
	std::vector<Number> coords;
	for(unsigned i = 0; i < p.dimension(); i++) 
	  coords.push_back(psol_arr[i]);
	return std::make_pair(true, PointD(coords.size(), coords.begin(), coords.end()));
      }
  }

};

#endif
