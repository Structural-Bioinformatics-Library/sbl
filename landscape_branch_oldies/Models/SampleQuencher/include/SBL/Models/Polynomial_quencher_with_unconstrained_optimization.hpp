#ifndef _SBL_MODELS_POLYNOMIAL_QUENCHER_WITH_UNCONSTRAINED_OPTIMIZATION_HPP_
#define _SBL_MODELS_POLYNOMIAL_QUENCHER_WITH_UNCONSTRAINED_OPTIMIZATION_HPP_

/** \file BLN_quencher_with_unconstrained_optimization.hpp
   \brief Model of SamplerQuencher using Ipopt for quenching BLN samples.
   \author A. Roth and T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li CGAL

   \li boost/serialization
*/


#include "coin/IpTNLP.hpp"
#include "coin/IpIpoptApplication.hpp"
#include "SBL/Models/Polynomials_toolbox.hpp"
#include <cassert>
#include <boost/math/constants/constants.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class SampleRep>
    class T_Polynomials_quencher_with_unconstrained_optimization_parameters;
    class Polynomials_quencher_with_unconstrained_optimization;

    /**
       \sbl_add_package_internal_class{SampleQuencher, 

       \class T_Polynomials_quencher_with_unconstrained_optimization_parameters

       \brief Parameters for the Polynomials quencher without constraint
       }
    */
    template <class SampleRep>
    class T_Polynomials_quencher_with_unconstrained_optimization_parameters : public Ipopt::TNLP
    {

    public:
      
      typedef T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep> Self;

      typedef Ipopt::TNLP                                                          Base;

    private:

      //needed for energy and gradient evaluation
      Polynomial_toolbox       m_poly_toolbox;

      const SampleRep&  m_init_sample;

      double            m_energy;

      SampleRep         m_quenched_sample;

    public:

      /** constructor initializing the init point */
      inline T_Polynomials_quencher_with_unconstrained_optimization_parameters(const SampleRep& init_sample);

      inline SampleRep get_quenched_sample(void);

      inline double get_energy(void)const;

      /**@name Overloaded from TNLP */
      //@{

    public:

      /** Method to return some info about the nlp */
      inline bool get_nlp_info(Ipopt::Index& n, Ipopt::Index& m, Ipopt::Index& nnz_jac_g,
			       Ipopt::Index& nnz_h_lag, IndexStyleEnum& index_style);

      /** Method to return the bounds for my problem */
      inline bool get_bounds_info(Ipopt::Index n, Ipopt::Number* x_l, Ipopt::Number* x_u,
				  Ipopt::Index m, Ipopt::Number* g_l, Ipopt::Number* g_u);

      /** Method to return the starting point for the algorithm */
      inline bool get_starting_point(Ipopt::Index n, bool init_x, Ipopt::Number* x,
				     bool init_z, Ipopt::Number* z_L, Ipopt::Number* z_U,
				     Ipopt::Index m, bool init_lambda,
				     Ipopt::Number* lambda);
  
      /** Method to return the objective value */
      inline bool eval_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number& obj_value);

      /** Method to return the gradient of the objective */
      inline bool eval_grad_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number* grad_f);

      /** Method to return the constraint residuals */
      inline bool eval_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Index m, Ipopt::Number* g);

      /** Method to return:
       *   1) The structure of the jacobian (if "values" is NULL)
       *   2) The values of the jacobian (if "values" is not NULL)
       */
      inline bool eval_jac_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
			     Ipopt::Index m, Ipopt::Index nele_jac, Ipopt::Index* iRow, Ipopt::Index *jCol,
			     Ipopt::Number* values);

      //@}

      /** @name Solution Methods */
      //@{
      /** This method is called when the algorithm is complete so the TNLP can store/write the solution */
      inline void finalize_solution(Ipopt::SolverReturn status,
				    Ipopt::Index n, const Ipopt::Number* x, const Ipopt::Number* z_L, const Ipopt::Number* z_U,
				    Ipopt::Index m, const Ipopt::Number* g, const Ipopt::Number* lambda,
				    Ipopt::Number obj_value,
				    const Ipopt::IpoptData* ip_data,
				    Ipopt::IpoptCalculatedQuantities* ip_cq);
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
      //  Polynomials_quencher_with_unconstrained_optimization_parameters(void);
      T_Polynomials_quencher_with_unconstrained_optimization_parameters(const Self&);
      Self& operator=(const Self&);
      //@}


    };//end class Polynomials_quencher_with_unconstrained_optimization_parameters


    /**
       \sbl_add_package_main_class{SampleQuencher, Polynomials_quencher_with_unconstrained_optimization,

       Functor for the Polynomials quencher without constraint,
   
       Functor for the Polynomials quencher without constraint
       }
    */

    class Polynomials_quencher_with_unconstrained_optimization
    {

    public:

      template <class SampleRep>
      inline std::pair<bool, SampleRep> operator()(const SampleRep& p, double& energy)const;

      template <class SampleRep>
      inline std::pair<bool, SampleRep> operator()(const SampleRep& p)const;

    };//end class Polynomials_quencher_with_unconstrained_optimization


    //Implementation

    template <class SampleRep>
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    T_Polynomials_quencher_with_unconstrained_optimization_parameters(const SampleRep& init_sample)
      : Base(),
	m_init_sample(init_sample),
	m_quenched_sample()
    {
      SBL::Models::default_sample(this->m_quenched_sample);
    }

    template <class SampleRep>
    SampleRep 
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    get_quenched_sample(void)
    {
      return this->m_quenched_sample;
    }

    template <class SampleRep>
    double
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    get_energy(void)const
    {
      return this->m_energy;
    }

    template <class SampleRep>
    bool 
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    get_nlp_info(Ipopt::Index& n, Ipopt::Index& m, Ipopt::Index& nnz_jac_g,
		 Ipopt::Index& nnz_h_lag, IndexStyleEnum& index_style)
    {
      // The problem described in Polynomials_quencher_with_unconstrained_optimization.hpp has 3*m variables corresponding to the internal coordinates of a Polynomials protein model
      n = SBL::Models::get_sample(this->m_init_sample).dimension();

      // m equality constraint,
      m =0;

      // m nonzeros in the jacobian
      nnz_jac_g = 0;

      //nb of nonzeros of the Hessian, set to 0 as the hessian is to be computed with quasi-newton methods 
      nnz_h_lag = 0;

      // use the C style indexing (0-based)
      index_style = Ipopt::TNLP::C_STYLE;

      return true;
    }

    template <class SampleRep>
    bool 
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    get_bounds_info(Ipopt::Index n, Ipopt::Number* x_l, Ipopt::Number* x_u,
		    Ipopt::Index m, Ipopt::Number* g_l, Ipopt::Number* g_u)
    {
      
      for (Ipopt::Index i = 0; i < SBL::Models::get_sample(this->m_init_sample).dimension(); i++)
	{
	  x_l[i] = -2e19;      
	  x_u[i] = 2e19;
	}
      return true;
    }
    
    template <class SampleRep>
    bool 
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    get_starting_point(Ipopt::Index n, bool init_x, Ipopt::Number* x,
		       bool init_z, Ipopt::Number* z_L, Ipopt::Number* z_U,
		       Ipopt::Index m, bool init_lambda,
		       Ipopt::Number* lambda)
    {
      // Here, we assume we only have starting values for x, if you code
      // your own NLP, you can provide starting values for the others if
      // you wish.      
      assert(init_x == true);
      assert(init_z == false);
      assert(init_lambda == false);

      //initialize with center of the sphere
      for (Ipopt::Index i = 0; i < SBL::Models::get_sample(this->m_init_sample).dimension(); i++ ) 
	x[i] = SBL::Models::get_sample(this->m_init_sample)[i];

      return true;
    }
  
    template <class SampleRep>
    bool
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    eval_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number& obj_value)
    {
      //attention x represents a vector internal coordinates that will be processed in bln toolbox in order to get the energy
      Ipopt::Number* x_c = const_cast<Ipopt::Number*>(x);
      obj_value = this->m_poly_toolbox.get_energy(x_c);
      return true;
    }

    template <class SampleRep>
    bool
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    eval_grad_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number* grad_f)
    {
      // return the gradient of the objective function grad_{x} f(x)
      Ipopt::Number* x_c = const_cast<Ipopt::Number*> (x);
      this->m_bln_toolbox.get_gradient(x_c, grad_f);
      
      return true;
    }

    template <class SampleRep>
    bool 
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    eval_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Index m, Ipopt::Number* g)
    {
      return true;
    }
    
    template <class SampleRep>
    bool 
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    eval_jac_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
	       Ipopt::Index m, Ipopt::Index nele_jac, Ipopt::Index* iRow, Ipopt::Index *jCol,
	       Ipopt::Number* values)
    {
      return true;
    }
    
    template <class SampleRep>
    void 
    T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>::
    finalize_solution(Ipopt::SolverReturn status,
		      Ipopt::Index n, const Ipopt::Number* x, const Ipopt::Number* z_L, const Ipopt::Number* z_U,
		      Ipopt::Index m, const Ipopt::Number* g, const Ipopt::Number* lambda,
		      Ipopt::Number obj_value,
		      const Ipopt::IpoptData* ip_data,
		      Ipopt::IpoptCalculatedQuantities* ip_cq)
    {

      if (x != NULL) 
	{
	  std::vector<Ipopt::Number> coords;
	  for (unsigned i =0 ; i < SBL::Models::get_sample(this->m_init_sample).dimension(); i++)
	    coords.push_back(x[i]);
	  SBL::Models::make_sample(coords.size(), coords.begin(), coords.end(), this->m_quenched_sample);
	  this->m_energy = obj_value;
	}

	// here is where we would store the solution to variables, or write to a file, etc
	// so we could use the solution. Since the solution is displayed to the console,
	// we currently do nothing here.
      }
    
    template <class SampleRep>
    std::pair<bool, SampleRep> 
    Polynomials_quencher_with_unconstrained_optimization::operator()(const SampleRep& q_init)const
    {

      double energy;

      return (*this)(q_init, energy);
    }
    
    template <class SampleRep>
    std::pair<bool, SampleRep> 
    Polynomials_quencher_with_unconstrained_optimization::operator()(const SampleRep& q_init, double& energy)const
    {
      // Create a new instance of your nlp
      //  (use a SmartPtr, not raw)
      // Set the starting point
      Ipopt::SmartPtr<Ipopt::TNLP> nlp = new T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>(q_init);

      // Create a new instance of IpoptApplication
      Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();

      app->RethrowNonIpoptException(true);

      app->Options()->SetNumericValue("tol", 1e-3);
      app->Options()->SetStringValue("hessian_approximation" , "limited-memory");
      app->Options()->SetStringValue("output_file", "ipopt.out");
#ifndef NDEBUG
      app->Options()->SetIntegerValue("print_level",5);
#else
      app->Options()->SetIntegerValue("print_level",0);
#endif
      app->Options()->SetIntegerValue("max_iter",1000);

      Ipopt::ApplicationReturnStatus status;
      status = app->Initialize();
      if (status != Ipopt::Solve_Succeeded)
	std::cout << std::endl << std::endl << "*** Error during initialization!" << std::endl;
      

      // Ask Ipopt to solve the problem
      status = app->OptimizeTNLP(nlp);
      
      if (status != Ipopt::Solve_Succeeded && status != Ipopt::Solved_To_Acceptable_Level)
	status = app->ReOptimizeTNLP(nlp);
      
      std::pair<bool, SampleRep> res(status == Ipopt::Solve_Succeeded || status == Ipopt::Solved_To_Acceptable_Level,
				     ((T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>*) &*nlp)->get_quenched_sample());
      energy =  ((T_Polynomials_quencher_with_unconstrained_optimization_parameters<SampleRep>*) &*nlp)->get_energy();
      return res;
    }

  }//end namespace Models

}//end namespace SBL


#endif
