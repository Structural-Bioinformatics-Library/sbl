#include "Unconstrained_optimizer.hpp"

#include <cassert>
#include <boost/math/constants/constants.hpp>
using namespace Ipopt;

/* Constructor. */
UnconstrainedOptimizer::UnconstrainedOptimizer()
{
  m_quenched_point = new Number[3*NATOMS];
}

UnconstrainedOptimizer::~UnconstrainedOptimizer()
{}


void UnconstrainedOptimizer::set_init_point(Number* init_point){
  m_init_point = init_point;
}
bool UnconstrainedOptimizer::get_nlp_info(Index& n, Index& m, Index& nnz_jac_g,
                         Index& nnz_h_lag, IndexStyleEnum& index_style)
{
  // The problem described in UnconstrainedOptimizer.hpp has 3*m variables corresponding to the internal coordinates of a BLN protein model
  n = 3*NATOMS ;

  // m equality constraint,
  //m = NATOMS;
  m =0;

  // m nonzeros in the jacobian
  nnz_jac_g = 0;

  //nb of nonzeros of the Hessian, set to 0 as the hessian is to be computed with quasi-newton methods 
  nnz_h_lag = 0;

  // use the C style indexing (0-based)
  index_style = TNLP::C_STYLE;

  return true;
}

bool UnconstrainedOptimizer::get_bounds_info(Index n, Number* x_l, Number* x_u,
                            Index m, Number* g_l, Number* g_u)
{

  for (Index i = 0; i< 3*NATOMS; i++){
    x_l[i] = -2e19;      x_u[i] = 2e19;
  }
// std::cout<<"Bounds info loaded"<<std::endl;
  return true;
}

bool UnconstrainedOptimizer::get_starting_point(Index n, bool init_x, Number* x,
                               bool init_z, Number* z_L, Number* z_U,
                               Index m, bool init_lambda,
                               Number* lambda)
{
  // Here, we assume we only have starting values for x, if you code
  // your own NLP, you can provide starting values for the others if
  // you wish.
  // std::cout<<"Loading starting point"<<std::endl;

  assert(init_x == true);
  assert(init_z == false);
  assert(init_lambda == false);
  //initialize with center of the sphere
  for (Index i = 0; i < 3*NATOMS; i++ ) x[i] = m_init_point[i];
  // x = m_center;
  //displace with charles' mc step
  // m_mc_toolbox.uniform_displace_on_sphere(m_displace_delta, x, NATOMS);
  
  // std::cout<<"Starting point loaded"<<std::endl;

  return true;
}

bool UnconstrainedOptimizer::eval_f(Index n, const Number* x, bool new_x, Number& obj_value)
{
  //attention x represents a vector internal coordinates that will be processed in bln toolbox in order to get the energy
  // std::cout<<"Evaluating the obj function "<<std::endl;

  Number* x_c = const_cast<Number*>(x);
  obj_value = m_bln_toolbox.get_energy_c(x_c);
  return true;
}

bool UnconstrainedOptimizer::eval_grad_f(Index n, const Number* x, bool new_x, Number* grad_f)
{

  // std::cout<<"Evaluating the obj function gradient"<<std::endl;


  // return the gradient of the objective function grad_{x} f(x)
  Number* x_c = const_cast<Number*> (x);
  m_bln_toolbox.get_gradient_c(x_c, grad_f);

  return true;
}

bool UnconstrainedOptimizer::eval_g(Index n, const Number* x, bool new_x, Index m, Number* g)
{

  return true;
}

bool UnconstrainedOptimizer::eval_jac_g(Index n, const Number* x, bool new_x,
				       Index m, Index nele_jac, Index* iRow, Index *jCol,
				       Number* values)
{
  return true;
}

void UnconstrainedOptimizer::finalize_solution(SolverReturn status,
                              Index n, const Number* x, const Number* z_L, const Number* z_U,
                              Index m, const Number* g, const Number* lambda,
                              Number obj_value,
			      const IpoptData* ip_data,
			      IpoptCalculatedQuantities* ip_cq)
{

  if (x != NULL) 
    for (unsigned i =0 ; i < 3*NATOMS; i++)
      m_quenched_point[i] = x[i];
 
  // here is where we would store the solution to variables, or write to a file, etc
  // so we could use the solution. Since the solution is displayed to the console,
  // we currently do nothing here.
}
