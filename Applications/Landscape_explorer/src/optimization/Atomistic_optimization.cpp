#include "Atomistic_optimization.hpp"

#include <cassert>
#include <boost/math/constants/constants.hpp>
using namespace Ipopt;

/* Constructor. */
AtomisticOptimization::AtomisticOptimization()
{}

AtomisticOptimization::~AtomisticOptimization()
{}

void AtomisticOptimization::set_center(Number* center){
  m_center = center;
}
void AtomisticOptimization::set_displace_delta(Number displace_delta){
  m_displace_delta = displace_delta;
}
bool AtomisticOptimization::get_nlp_info(Index& n, Index& m, Index& nnz_jac_g,
                         Index& nnz_h_lag, IndexStyleEnum& index_style)
{
  // The problem described in AtomisticOptimization.hpp has 3*m variables corresponding to the internal coordinates of a BLN protein model
  n = 3*NATOMS ;

  // m equality constraint,
  m = NATOMS;
  //m =1;

  // m nonzeros in the jacobian
  nnz_jac_g = 3*NATOMS;

  //nb of nonzeros of the Hessian, set to 0 as the hessian is to be computed with quasi-newton methods 
  nnz_h_lag = 0;

  // use the C style indexing (0-based)
  index_style = TNLP::C_STYLE;

  return true;
}

bool AtomisticOptimization::get_bounds_info(Index n, Number* x_l, Number* x_u,
                            Index m, Number* g_l, Number* g_u)
{

  for (Index i = 0; i< 3*NATOMS; i++){
    //std::cout<<"center["<<i<<"]"<<m_center[i]<<"; delta: "<<std::sqrt(NATOMS)<<" "<<m_displace_delta<<std::endl;
    x_l[i] = m_center[i] - std::sqrt(NATOMS)*m_displace_delta;      x_u[i] = m_center[i] + std::sqrt(NATOMS)*m_displace_delta;
  }
 for (Index j =0; j< NATOMS; j++){
	g_u[j] =0;
	g_l[j] =0;  
}
// std::cout<<"Bounds info loaded"<<std::endl;
  return true;
}

bool AtomisticOptimization::get_starting_point(Index n, bool init_x, Number* x,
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
  for (unsigned i =0; i< 3*NATOMS; i++) x[i] = m_center[i];
  //displace with charles' mc step
  m_mc_toolbox.uniform_displace(m_displace_delta, x, NATOMS);
  
  // std::cout<<"Starting point loaded"<<std::endl;

  return true;
}

bool AtomisticOptimization::eval_f(Index n, const Number* x, bool new_x, Number& obj_value)
{
  //attention x represents a vector internal coordinates that will be processed in bln toolbox in order to get the energy
  // std::cout<<"Evaluating the obj function "<<std::endl;

  Number* x_c = const_cast<Number*>(x);
  obj_value = m_bln_toolbox.get_energy_c(x_c);
  return true;
}

bool AtomisticOptimization::eval_grad_f(Index n, const Number* x, bool new_x, Number* grad_f)
{

  // std::cout<<"Evaluating the obj function gradient"<<std::endl;


  // return the gradient of the objective function grad_{x} f(x)
  Number* x_c = const_cast<Number*> (x);
  m_bln_toolbox.get_gradient_c(x_c, grad_f);

  return true;
}

bool AtomisticOptimization::eval_g(Index n, const Number* x, bool new_x, Index m, Number* g)
{

  // std::cout<<"Evaluating the constraints: "<<std::endl;
  // return the value of the constraints: g(x), in this case only the bond_length(dist_prev) is set to a constant value
 for (unsigned i = 0; i < NATOMS ;i++){
      unsigned k = 3*i;
      g[i] = std::pow(x[k] -  m_center[k], 2) +
	std::pow(x[k+1] -  m_center[k+1], 2) +
        std::pow(x[k+2] -  m_center[k+2], 2) -
       NATOMS* std::pow(m_displace_delta,2);
    }

  return true;
}

bool AtomisticOptimization::eval_jac_g(Index n, const Number* x, bool new_x,
				       Index m, Index nele_jac, Index* iRow, Index *jCol,
				       Number* values)
{
  // std::cout<<"Evaluating the jacobian of constraints"<<NATOMS<<std::endl;
  if (values == NULL){
    for (unsigned i = 0; i < NATOMS ;i++ ){
     iRow[3*i] = i;   iRow[3*i+1] = i;     iRow[3*i+2] = i;
     jCol[3*i] = 3*i; jCol[3*i+1] = 3*i+1; jCol[3*i+2] = 3*i+2;
    	}
    // std::cout<<"Evaluated the jacobian of constraints"<<std::endl;

  }
  else{
    for (unsigned i = 0; i <3* NATOMS ;i++ ){
      //unsigned k = 3*i;
      values[i] = 2*x[i]-2*m_center[i];
      //values[k] = 2*x[i] - 2*m_center[i];
      //values[k+1] = 2*x[i+1] - 2*m_center[i+1] ;
      //values[k+2] = 2*x[i+2] - 2*m_center[i+2] ;    
    }

  }  
   //std::cout<<"Happy out"<<std::endl;
  return true;
}

void AtomisticOptimization::finalize_solution(SolverReturn status,
                              Index n, const Number* x, const Number* z_L, const Number* z_U,
                              Index m, const Number* g, const Number* lambda,
                              Number obj_value,
			      const IpoptData* ip_data,
			      IpoptCalculatedQuantities* ip_cq)
{
  // here is where we would store the solution to variables, or write to a file, etc
  // so we could use the solution. Since the solution is displayed to the console,
  // we currently do nothing here.
}
