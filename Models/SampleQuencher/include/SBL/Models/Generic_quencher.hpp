#ifndef _SBL_MODELS_GENERIC_QUENCHER_HPP_
#define _SBL_MODELS_GENERIC_QUENCHER_HPP_

/** \file Generic_quencher.hpp
   \brief Model of SamplerQuencher using Ipopt for quenching samples.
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
#include <cassert>
#include <boost/math/constants/constants.hpp>

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class HeightFunction, class GradientFunction>
    class T_Generic_quencher_parameters_without_constraint;                                                                                 
    template <class HeightFunction, class GradientFunction>
    class T_Generic_quencher_parameters_with_spherical_constraint;                                                                       
    template <class HeightFunction, class GradientFunction>
    class T_Generic_quencher_parameters_with_atomistic_constraint;

    template <class HeightFunction, class GradientFunction>
    class T_Generic_quencher;

    /**
       \addPackageInternalComponent{SampleQuencher, 

       \class T_Generic_quencher_parameters_without_constraint

       \brief Parameters for the Polynomials quencher without constraint
       }
    */                                                     
    template <class HeightFunction, class GradientFunction>
    class T_Generic_quencher_parameters_without_constraint : public Ipopt::TNLP
    {

    public:
      
      typedef T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction> Self;

      typedef Ipopt::TNLP                                                                          Base;

      typedef typename HeightFunction::EL_sample_type                                              EL_sample_type;

    private:

      EL_sample_type*   m_init_sample;

      EL_sample_type*   m_quenched_sample;

    public:

      /** constructor initializing the init point */
      inline T_Generic_quencher_parameters_without_constraint(EL_sample_type* init_sample);

      inline EL_sample_type* get_quenched_sample(void);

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
      //  Generic_quencher_parameters_without_constraint(void);
      T_Generic_quencher_parameters_without_constraint(const Self&);
      Self& operator=(const Self&);
      //@}


    };//end class T_Generic_quencher_parameters_without_constraint


    /**
       \addPackageComponent{SampleQuencher, Generic_quencher,

       Functor for the Polynomials quencher without constraint,
   
       Functor for the Polynomials quencher without constraint
       }
    */

    template <class HeightFunction, class GradientFunction>
    class T_Generic_quencher
    {

    public:

      typedef typename HeightFunction::EL_sample_type EL_sample_type;

      enum Constraint_type
	{
	  UNCONSTRAINED,
	  ATOMISTIC,
	  SPHERICAL
	};

      inline std::pair<bool, EL_sample_type*> operator()(EL_sample_type* s, Constraint_type constraint)const;

      template <class QuencherParameters>
      inline std::pair<bool, EL_sample_type*> operator()(EL_sample_type* s)const;


    };//end class T_Generic_quencher


    //Implementation

    template <class HeightFunction, class GradientFunction>
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
    T_Generic_quencher_parameters_without_constraint(EL_sample_type* init_sample)
      : Base(),
	m_init_sample(init_sample),
	m_quenched_sample(NULL)
    {
    }

    template <class HeightFunction, class GradientFunction>
    typename T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::EL_sample_type*    
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
    get_quenched_sample(void)
    {
      return this->m_quenched_sample;
    }

    template <class HeightFunction, class GradientFunction>
    bool 
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
    get_nlp_info(Ipopt::Index& n, Ipopt::Index& m, Ipopt::Index& nnz_jac_g,
		 Ipopt::Index& nnz_h_lag, IndexStyleEnum& index_style)
    {
      // The problem described in Generic_quencher.hpp has 3*m variables corresponding to the internal coordinates of a Polynomials protein model
      n = this->m_init_sample->dimension();

      // m equality constraint,
      m = 0;

      // m nonzeros in the jacobian
      nnz_jac_g = 0;

      //nb of nonzeros of the Hessian, set to 0 as the hessian is to be computed with quasi-newton methods 
      nnz_h_lag = 0;

      // use the C style indexing (0-based)
      index_style = Ipopt::TNLP::C_STYLE;

      return true;
    }

    template <class HeightFunction, class GradientFunction>
    bool 
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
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
    
    template <class HeightFunction, class GradientFunction>
    bool 
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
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
      for (Ipopt::Index i = 0; i < this->m_init_sample->dimension(); i++ ) 
	x[i] = (*this->m_init_sample)[i];

      return true;
    }
  
    template <class HeightFunction, class GradientFunction>
    bool
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
    eval_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number& obj_value)
    {
      //attention x represents a vector internal coordinates that will be processed in bln toolbox in order to get the energy
      obj_value = HeightFunction()(x);
      return true;
    }

    template <class HeightFunction, class GradientFunction>
    bool
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
    eval_grad_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number* grad_f)
    {
      // return the gradient of the objective function grad_{x} f(x)
      grad_f = GradientFunction(x);
      return true;
    }

    template <class HeightFunction, class GradientFunction>
    bool 
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
    eval_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Index m, Ipopt::Number* g)
    {
      return true;
    }
    
    template <class HeightFunction, class GradientFunction>
    bool 
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
    eval_jac_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
	       Ipopt::Index m, Ipopt::Index nele_jac, Ipopt::Index* iRow, Ipopt::Index *jCol,
	       Ipopt::Number* values)
    {
      return true;
    }
    
    template <class HeightFunction, class GradientFunction>
    void 
    T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction>::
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
	  for (unsigned i =0 ; i < this->m_init_sample->dimension(); i++)
	    coords.push_back(x[i]);
	  this->m_quenched_sample = new EL_sample_type(coords.size(), coords.begin(), coords.end());
	}
	// here is where we would store the solution to variables, or write to a file, etc
	// so we could use the solution. Since the solution is displayed to the console,
	// we currently do nothing here.
      }

    template <class HeightFunction, class GradientFunction>
    std::pair<bool, typename T_Generic_quencher<HeightFunction, GradientFunction>::EL_sample_type*>
    T_Generic_quencher<HeightFunction, GradientFunction>::operator()(EL_sample_type* s, Constraint_type ct)const
    {
      switch(ct)
	{
	case UNCONSTRAINED : return Self::template operator()<T_Generic_quencher_parameters_without_constraint<HeightFunction, GradientFunction> >(s); break;
	case ATOMISTIC     : return Self::template operator()<T_Generic_quencher_parameters_with_atomistic_constraint<HeightFunction, GradientFunction> >(s); break;
        case SPHERICAL     : return Self::template operator()<T_Generic_quencher_parameters_with_spherical_constraint<HeightFunction, GradientFunction> >(s); break;
	default : assert(false);
	}

      return std::make_pair(false, NULL);
    }
    
    template <class HeightFunction, class GradientFunction>
    template <class QuencherParameters>
    std::pair<bool, typename T_Generic_quencher<HeightFunction, GradientFunction>::EL_sample_type*> 
    T_Generic_quencher<HeightFunction, GradientFunction>::operator()(EL_sample_type* s)const
    {
      // Create a new instance of your nlp
      //  (use a SmartPtr, not raw)
      // Set the starting point
      Ipopt::SmartPtr<Ipopt::TNLP> nlp = new QuencherParameters(s);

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
      
      std::pair<bool, EL_sample_type*> res(status == Ipopt::Solve_Succeeded || status == Ipopt::Solved_To_Acceptable_Level,
					   ((QuencherParameters*) &*nlp)->get_quenched_sample());
      return res;
    }

  }//end namespace Models

}//end namespace SBL


#endif
