#ifndef _UNCONSTRAINED_OPTIMIZER_HPP_
#define _UNCONSTRAINED_OPTIMIZER_HPP_

#include "coin/IpTNLP.hpp"
#include "BLN_cfortran/BLN_toolbox.hpp"
#include "BLN_cfortran/MC_toolbox.hpp"
#include <cassert>
#include <boost/math/constants/constants.hpp>

using namespace Ipopt;

class UnconstrainedOptimizer : public TNLP
{

protected:

  //needed for energy and gradient evaluation
  BLN_toolbox m_bln_toolbox;
  MC_toolbox m_mc_toolbox;

  Number* m_init_point;

  Number* m_quenched_point;

public:
  /** default constructor */
  UnconstrainedOptimizer()
  {
    m_quenched_point = new Number[3*NATOMS];
  }

  /** default destructor */
  virtual ~UnconstrainedOptimizer()
  {}

  void set_init_point(Number* init_point){
    m_init_point = init_point;
  }
  Number* get_quenched_point(){
    return m_quenched_point;
  }
 /**@name Overloaded from TNLP */
  //@{
  /** Method to return some info about the nlp */
  virtual bool get_nlp_info(Index& n, Index& m, Index& nnz_jac_g,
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

  /** Method to return the bounds for my problem */
  virtual bool get_bounds_info(Index n, Number* x_l, Number* x_u,
                               Index m, Number* g_l, Number* g_u)
  {

    for (Index i = 0; i< 3*NATOMS; i++){
      x_l[i] = -2e19;      x_u[i] = 2e19;
    }
    // std::cout<<"Bounds info loaded"<<std::endl;
    return true;
  }

  /** Method to return the starting point for the algorithm */
  virtual bool get_starting_point(Index n, bool init_x, Number* x,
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
  
  /** Method to return the objective value */
  virtual bool eval_f(Index n, const Number* x, bool new_x, Number& obj_value)
  {
    //attention x represents a vector internal coordinates that will be processed in bln toolbox in order to get the energy
    // std::cout<<"Evaluating the obj function "<<std::endl;

    Number* x_c = const_cast<Number*>(x);
    obj_value = m_bln_toolbox.get_energy_c(x_c);
    return true;
  }

  /** Method to return the gradient of the objective */
  virtual bool eval_grad_f(Index n, const Number* x, bool new_x, Number* grad_f)
  {

    // std::cout<<"Evaluating the obj function gradient"<<std::endl;


    // return the gradient of the objective function grad_{x} f(x)
    Number* x_c = const_cast<Number*> (x);
    m_bln_toolbox.get_gradient_c(x_c, grad_f);

    return true;
  }

  /** Method to return the constraint residuals */
  virtual bool eval_g(Index n, const Number* x, bool new_x, Index m, Number* g)
  {

    return true;
  }

  /** Method to return:
   *   1) The structure of the jacobian (if "values" is NULL)
   *   2) The values of the jacobian (if "values" is not NULL)
   */
  virtual bool eval_jac_g(Index n, const Number* x, bool new_x,
                          Index m, Index nele_jac, Index* iRow, Index *jCol,
                          Number* values)
  {
    return true;
  }

  /** Method to return:
   *   1) The structure of the hessian of the lagrangian (if "values" is NULL)
   *   2) The values of the hessian of the lagrangian (if "values" is not NULL)
   */
  //  virtual bool eval_h(Index n, const Number* x, bool new_x,
  //                      Number obj_factor, Index m, const Number* lambda,
  //                 bool new_lambda, Index nele_hess, Index* iRow,
  //                    Index* jCol, Number* values);

  //@}

  /** @name Solution Methods */
  //@{
  /** This method is called when the algorithm is complete so the TNLP can store/write the solution */
  virtual void finalize_solution(SolverReturn status,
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
  //@}

private:
  /**@name Methods to block default compiler methods.
   * The compiler automatically generates the following three methods.
   *  Since the default compiler implementation is generally not what
   *  you want (for all but the most simple classes), we usually 
   *  put the declarations of these methods in the private section
   *  and never implement them. This prevents the compiler from
   *  implementing an incorrect "default" behavior without us
   *  knowing. (See Scott Meyers book, "Effective C++")
   *  
   */
  //@{
  //  UnconstrainedOptimizer();
  UnconstrainedOptimizer(const UnconstrainedOptimizer&);
  UnconstrainedOptimizer& operator=(const UnconstrainedOptimizer&);
  //@}
};


#endif

