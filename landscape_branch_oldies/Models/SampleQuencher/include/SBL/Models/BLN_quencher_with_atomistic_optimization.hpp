#ifndef _SBL_MODELS_BLN_QUENCHER_WITH_ATOMISTIC_OPTIMIZATION_HPP_
#define _SBL_MODELS_BLN_QUENCHER_WITH_ATOMISTIC_OPTIMIZATION_HPP_

/** \file BLN_quencher_with_atomistic_optimization.hpp
   \brief Model of SamplerQuencher using Ipopt for quenching BLN samples.
   \author A. Roth and T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li ESBTL

   \li CGAL

   \li boost/serialization
*/


#include <coin/IpTNLP.hpp>
#include <coin/IpIpoptApplication.hpp>
#include <BLN/BLN_toolbox.hpp>
#include <BLN/MC_toolbox.hpp>
#include <cassert>
#include <boost/math/constants/constants.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class SampleRep>
    class T_BLN_quencher_with_atomistic_optimization_parameters;
    class BLN_quencher_with_atomistic_optimization;

    /**
       \sbl_add_package_internal_class{SampleQuencher, 

       \class T_BLN_quencher_with_atomistic_optimization_parameters

       \brief Parameters for the BLN quencher without constraint
       }
    */
    template <class SampleRep>
    class T_BLN_quencher_with_atomistic_optimization_parameters : public Ipopt::TNLP
    {

    public:
      
      typedef T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep> Self;

      typedef Ipopt::TNLP                                                      Base;

    private:

      //needed for energy and gradient evaluation
      BLN_toolbox       m_bln_toolbox;

      MC_toolbox        m_mc_toolbox;

      const SampleRep&  m_center;

      double            m_displace_delta;

      double            m_energy;

      SampleRep         m_quenched_sample;

    public:

      /** constructor initializing the init point */
      inline T_BLN_quencher_with_atomistic_optimization_parameters(const SampleRep& center, double displace_delta);

      inline void set_displace_delta(double displace_delta);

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
      //  BLN_quencher_with_atomistic_optimization_parameters(void);
      T_BLN_quencher_with_atomistic_optimization_parameters(const Self&);
      Self& operator=(const Self&);
      //@}


    };//end class BLN_quencher_with_atomistic_optimization_parameters


    /**
       \sbl_add_package_main_class{SampleQuencher, BLN_quencher_with_atomistic_optimization,

       Functor for the BLN quencher without constraint,
   
       Functor for the BLN quencher without constraint
       }
    */

    class BLN_quencher_with_atomistic_optimization
    {

    public:

      template <class SampleRep>
      inline std::pair<bool, SampleRep> operator()(const SampleRep& q_center, double displace_delta)const;

      template <class SampleRep>
      inline std::pair<bool, SampleRep> operator()(const SampleRep& q_center, double displace_delta, double& energy)const;

    };//end class BLN_quencher_with_atomistic_optimization


    //Implementation

    template <class SampleRep>
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    T_BLN_quencher_with_atomistic_optimization_parameters(const SampleRep& center, double displace_delta)
      : Base(),
	m_center(center),
	m_displace_delta(displace_delta),
	m_quenched_sample()
    {
      SBL::Models::default_sample(this->m_quenched_sample);
    }

    template <class SampleRep>
    void
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    set_displace_delta(double displace_delta)
    {
      this->m_displace_delta = displace_delta;
    }

    template <class SampleRep>
    SampleRep 
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    get_quenched_sample(void)
    {
      return this->m_quenched_sample;
    }

    template <class SampleRep>
    double
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    get_energy(void)const
    {
      return this->m_energy;
    }

    template <class SampleRep>
    bool 
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    get_nlp_info(Ipopt::Index& n, Ipopt::Index& m, Ipopt::Index& nnz_jac_g,
		 Ipopt::Index& nnz_h_lag, IndexStyleEnum& index_style)
    {
      // The problem described in BLN_quencher_with_atomistic_optimization.hpp has 3*m variables corresponding to the internal coordinates of a BLN protein model
      n = SBL::Models::get_sample(this->m_center).dimension();

      // m equality constraint,
      //m = BLN_toolbox::NATOMS;
      m = n / 3;

      // m nonzeros in the jacobian
      nnz_jac_g = n;

      //nb of nonzeros of the Hessian, set to 0 as the hessian is to be computed with quasi-newton methods 
      nnz_h_lag = 0;

      // use the C style indexing (0-based)
      index_style = Ipopt::TNLP::C_STYLE;

      return true;
    }

    template <class SampleRep>
    bool 
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    get_bounds_info(Ipopt::Index n, Ipopt::Number* x_l, Ipopt::Number* x_u,
		    Ipopt::Index m, Ipopt::Number* g_l, Ipopt::Number* g_u)
    {
      
      for(Ipopt::Index i = 0; i < SBL::Models::get_sample(this->m_center).dimension(); i++)
	{
	  x_l[i] = SBL::Models::get_sample(this->m_center)[i] - std::sqrt(NATOMS)*this->m_displace_delta; 
	  x_u[i] = SBL::Models::get_sample(this->m_center)[i] + std::sqrt(NATOMS)*this->m_displace_delta;
	}

      for(Ipopt::Index i = 0; i < SBL::Models::get_sample(this->m_center).dimension()/3; i++)
	{
	  g_u[i] =0;
	  g_l[i] =0;  
	}

      return true;
    }
    
    template <class SampleRep>
    bool 
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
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
      for(Ipopt::Index i = 0; i < SBL::Models::get_sample(this->m_center).dimension(); i++ ) 
	x[i] = SBL::Models::get_sample(this->m_center)[i];

      this->m_mc_toolbox.uniform_displace(this->m_displace_delta, x, SBL::Models::get_sample(this->m_center).dimension()/3);

      return true;
    }
  
    template <class SampleRep>
    bool
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    eval_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number& obj_value)
    {
      //attention x represents a vector internal coordinates that will be processed in bln toolbox in order to get the energy
      Ipopt::Number* x_c = const_cast<Ipopt::Number*>(x);
      obj_value = this->m_bln_toolbox.get_energy_c(x_c);
      return true;
    }

    template <class SampleRep>
    bool
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    eval_grad_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number* grad_f)
    {
      // return the gradient of the objective function grad_{x} f(x)
      Ipopt::Number* x_c = const_cast<Ipopt::Number*> (x);
      this->m_bln_toolbox.get_gradient_c(x_c, grad_f);
      
      return true;
    }

    template <class SampleRep>
    bool 
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    eval_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Index m, Ipopt::Number* g)
    {
       for(Ipopt::Index i = 0; i < SBL::Models::get_sample(this->m_center).dimension()/3; i++ ) 
	 {
	   unsigned k = 3*i;
	   g[i] = std::pow(x[k] -  SBL::Models::get_sample(this->m_center)[k], 2) +
	     std::pow(x[k+1] -  SBL::Models::get_sample(this->m_center)[k+1], 2) +
	     std::pow(x[k+2] -  SBL::Models::get_sample(this->m_center)[k+2], 2) -
	     SBL::Models::get_sample(this->m_center).dimension()/3 * std::pow(this->m_displace_delta, 2);
	 }
       return true;
    }
    
    template <class SampleRep>
    bool 
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
    eval_jac_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
	       Ipopt::Index m, Ipopt::Index nele_jac, Ipopt::Index* iRow, Ipopt::Index *jCol,
	       Ipopt::Number* values)
    {
      // std::cout<<"Evaluating the jacobian of constraints"<<NATOMS<<std::endl;
      if (values == NULL)
	{
	  for (unsigned i = 0; i < SBL::Models::get_sample(this->m_center).dimension()/3; i++)
	    {
	      iRow[3*i]   = i;   
	      iRow[3*i+1] = i;     
	      iRow[3*i+2] = i;
	      jCol[3*i]   = 3*i; 
	      jCol[3*i+1] = 3*i+1; 
	      jCol[3*i+2] = 3*i+2;
	    }
	  // std::cout<<"Evaluated the jacobian of constraints"<<std::endl;
	  
	}
      else
	{
	  for (unsigned i = 0; i < SBL::Models::get_sample(this->m_center).dimension(); i++)
	    {
	      values[i] = 2*x[i]-2*SBL::Models::get_sample(this->m_center)[i];   
	    }
	  
	}  
      //std::cout<<"Happy out"<<std::endl;
      return true;
    }
    
    template <class SampleRep>
    void 
    T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>::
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
	  for (unsigned i =0 ; i < SBL::Models::get_sample(this->m_center).dimension(); i++)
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
    BLN_quencher_with_atomistic_optimization::operator()(const SampleRep& q_center, double displace_delta)const
    {

      double energy;

      return (*this)(q_center, displace_delta, energy);
    }
    
    template <class SampleRep>
    std::pair<bool, SampleRep> 
    BLN_quencher_with_atomistic_optimization::operator()(const SampleRep& q_center, double displace_delta, double& energy)const
    {
      // Create a new instance of your nlp
      //  (use a SmartPtr, not raw)
      // Set the starting point
      Ipopt::SmartPtr<Ipopt::TNLP> nlp = new T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>(q_center, displace_delta);

      // Create a new instance of IpoptApplication
      Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();

      app->RethrowNonIpoptException(true);

      app->Options()->SetNumericValue("tol", 1e-7);
      app->Options()->SetNumericValue("bound_relax_factor",0);
      app->Options()->SetStringValue("derivative_test","first-order");
      app->Options()->SetStringValue("hessian_approximation" , "limited-memory");
      app->Options()->SetStringValue("output_file", "ipopt.out");
#ifndef NDEBUG
      app->Options()->SetIntegerValue("print_level",1);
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
				     ((T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>*) &*nlp)->get_quenched_sample());
      energy =  ((T_BLN_quencher_with_atomistic_optimization_parameters<SampleRep>*) &*nlp)->get_energy();
      return res;
    }

  }//end namespace Models

}//end namespace SBL


#endif
