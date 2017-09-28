#ifndef _SBL_CSB_REAL_VALUE_FUNCTION_MINIMIZER_IPOPT_HPP_
#define _SBL_CSB_REAL_VALUE_FUNCTION_MINIMIZER_IPOPT_HPP_

/** \file Real_value_function_minimizer_Ipopt.hpp
    \brief Uses Ipopt for minimizing real valued functions.
    \author A. Roth and F. Cazals and T. Dreyfus
    \details 
    <b>Namespace</b>: CSB\n

    <b>Dependency level</b>: 0\n

    <b>Dependency list</b>: None\n
 
    <b>External Dependency list</b> :  

    \li Ipopt

    \li boost/serialization
*/

#ifndef _COIN_IPTNLP_HPP_
#define _COIN_IPTNLP_HPP_

#ifndef HAVE_CSTDDEF
#define HAVE_CSTDDEF
#define UNDEFINED_HAVE_CSTDDEF
#endif

#include "coin/IpTNLP.hpp"

#ifdef UNDEFINED_HAVE_CSTDDEF
#undef HAVE_CSTDDEF
#endif

#endif

#ifndef _COIN_IPIPOPTAPPLICATION_HPP_
#define _COIN_IPIPOPTAPPLICATION_HPP_
#include "coin/IpIpoptApplication.hpp"
#endif

#ifndef _STL_CASSERT_
#define _STL_CASSERT_
#include <cassert>
#endif

#ifndef _BOOST_MATH_CONSTANTS_CONSTANTS_HPP_
#define _BOOST_MATH_CONSTANTS_CONSTANTS_HPP_
#include <boost/math/constants/constants.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class PointType, class RealValueFunction, class GradientFunction>
    class T_Minimizer_Ipopt_parameters_without_constraint;                  
    template <class PointType, class RealValueFunction, class GradientFunction, class MinimizerConstraints>
    class T_Real_value_function_minimizer_Ipopt;

    /**
       \sbl_add_package_main_class{Real_value_function_minimizer, T_Minimizer_Ipopt_parameters_without_constraint,
       Constraints for minimizing without any constraint,

       \details Constraints for minimizing without any constraint

       \tparam PointType Point type argument of the real value function.

       \tparam RealValueFunction Functor taking a Point type and returning a value.

       \tparam GradientFunction Gradient of the function represented by RealValueFunction.
       }
    */                                                     
    template <class PointType, class RealValueFunction, class GradientFunction>
    class T_Minimizer_Ipopt_parameters_without_constraint : public Ipopt::TNLP
    {

    public:
      
      typedef T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction> Self;

      typedef Ipopt::TNLP                                                                    Base;

      typedef PointType                                                                      Point;

      typedef SBL::Models::T_Conformation_traits<Point>                                      Conformation_traits;

    private:

      const Point*    m_point;

      Point*          m_minimum;

      RealValueFunction m_func;

      GradientFunction  m_grad;

    public:

      /** constructor initializing the init point */
      
      inline T_Minimizer_Ipopt_parameters_without_constraint(const Point* point);

      inline Point* get_minimum(void);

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
      //  Minimizer_parameters_without_constraint(void);
      T_Minimizer_Ipopt_parameters_without_constraint(const Self&);
      Self& operator=(const Self&);
      //@}


    };//end class T_Minimizer_Ipopt_parameters_without_constraint


    /**
       \sbl_add_package_main_class{Real_value_function_minimizer, T_Real_value_function_minimizer_Ipopt,
       Minimizer of a real valued function.,

       \details Minimizer of a real valued function.

       \tparam PointType Point type argument of the real value function.

       \tparam RealValueFunction Functor taking a Point type and returning a value.

       \tparam GradientFunction Gradient of the function represented by RealValueFunction.

       \tparam MinimizerConstraints Constraints of the minimizer (default is without constraint).
       }
    */   
    template <class PointType, class RealValueFunction, class GradientFunction,
	      class MinimizerConstraints =
	      T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction> >
    class T_Real_value_function_minimizer_Ipopt
    {

    public:

      typedef T_Real_value_function_minimizer_Ipopt<PointType, RealValueFunction, GradientFunction, MinimizerConstraints> Self;

      typedef PointType                                                                                             Point;

      //! @}
      //! \name Attributes
      //! @{

    private:

      double   m_tolerance;

      unsigned m_max_iter;

      unsigned m_verbose_mode;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      
      inline T_Real_value_function_minimizer_Ipopt(void);
      

      //! @}
      //! \name Functors
      //! @{

    public:
      
      inline std::pair<bool, Point*> operator()(const Point* p)const;

      //! @}
      //! \name Tuning Minimization
      //! @{
      
    public:

      inline void set_tolerance(double tolerance);

      inline void set_maximum_number_of_iterations(unsigned max_iter);

      inline void set_verbose_mode(unsigned verbose_mode);
      
      //! @}


    };//end class T_Real_value_function_minimizer_Ipopt


    //Implementation

    template <class PointType, class RealValueFunction, class GradientFunction>
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
    T_Minimizer_Ipopt_parameters_without_constraint(const Point* point)
      : Base(),
	m_point(point),
	m_minimum(NULL),
	m_func(),
	m_grad()
    {
    }

    template <class PointType, class RealValueFunction, class GradientFunction>
    PointType*
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
    get_minimum(void)
    {
      return this->m_minimum;
    }

    template <class PointType, class RealValueFunction, class GradientFunction>
    bool 
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
    get_nlp_info(Ipopt::Index& n, Ipopt::Index& m, Ipopt::Index& nnz_jac_g,
		 Ipopt::Index& nnz_h_lag, IndexStyleEnum& index_style)
    {
      // The problem described in Real_value_function_minimizer_Ipopt.hpp has 3*m variables corresponding to the internal coordinates of a Polynomials protein model
      n = Conformation_traits::dimension(*this->m_point);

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

    template <class PointType, class RealValueFunction, class GradientFunction>
    bool 
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
    get_bounds_info(Ipopt::Index n, Ipopt::Number* x_l, Ipopt::Number* x_u,
		    Ipopt::Index m, Ipopt::Number* g_l, Ipopt::Number* g_u)
    {
      
      for (Ipopt::Index i = 0; i < Conformation_traits::dimension(*this->m_point); i++)
	{
	  x_l[i] = -2e19;      
	  x_u[i] = 2e19;
	}
      return true;
    }
    
    template <class PointType, class RealValueFunction, class GradientFunction>
    bool 
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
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
      for (Ipopt::Index i = 0; i < Conformation_traits::dimension(*this->m_point); i++ )
	{
	  x[i] = Conformation_traits::at(*this->m_point,i);
	}

      return true;
    }
  
    template <class PointType, class RealValueFunction, class GradientFunction>
    bool
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
    eval_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number& obj_value)
    {
      obj_value = this->m_func(const_cast<Ipopt::Number*>(x));
      return true;
    }

    template <class PointType, class RealValueFunction, class GradientFunction>
    bool
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
    eval_grad_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Number* grad_f)
    {
      // return the gradient of the objective function grad_{x} f(x)
      this->m_grad(const_cast<Ipopt::Number*>(x), grad_f);
      return true;
    }

    template <class PointType, class RealValueFunction, class GradientFunction>
    bool 
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
    eval_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x, Ipopt::Index m, Ipopt::Number* g)
    {
      return true;
    }
    
    template <class PointType, class RealValueFunction, class GradientFunction>
    bool 
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
    eval_jac_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
	       Ipopt::Index m, Ipopt::Index nele_jac, Ipopt::Index* iRow, Ipopt::Index *jCol,
	       Ipopt::Number* values)
    {
      return true;
    }
    
    template <class PointType, class RealValueFunction, class GradientFunction>
    void 
    T_Minimizer_Ipopt_parameters_without_constraint<PointType, RealValueFunction, GradientFunction>::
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
	  for (std::size_t i =0 ; i < Conformation_traits::dimension(*this->m_point); i++)
	    coords.push_back(x[i]);
	  this->m_minimum = new PointType();
	  Conformation_traits::build(*this->m_point, *this->m_minimum);
	}
      // here is where we would store the solution to variables, or write to a file, etc
      // so we could use the solution. 
    }

    template <class PointType, class RealValueFunction, class GradientFunction, class MinimizerConstraints>
    T_Real_value_function_minimizer_Ipopt<PointType, RealValueFunction, GradientFunction, MinimizerConstraints>::T_Real_value_function_minimizer_Ipopt(void)
      : m_tolerance(0.001),
	m_max_iter(1000),
	m_verbose_mode(0)
    {
    }
    
    template <class PointType, class RealValueFunction, class GradientFunction, class MinimizerConstraints>
    std::pair<bool, PointType*>
    T_Real_value_function_minimizer_Ipopt<PointType, RealValueFunction, GradientFunction, MinimizerConstraints>::operator()(const Point* p)const
    {
      // Create a new instance of your nlp
      //  (use a SmartPtr, not raw)
      // Set the starting point
      Ipopt::SmartPtr<Ipopt::TNLP> nlp = new MinimizerConstraints(p);
      
      // Create a new instance of IpoptApplication
      Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();

      app->RethrowNonIpoptException(true);

      app->Options()->SetNumericValue("tol", this->m_tolerance);
      app->Options()->SetStringValue("hessian_approximation" , "limited-memory");
      app->Options()->SetStringValue("output_file", "ipopt.out");
#ifndef NDEBUG
      app->Options()->SetIntegerValue("print_level", 5);
#else
      app->Options()->SetIntegerValue("print_level", this->m_verbose_mode);
#endif
      app->Options()->SetIntegerValue("max_iter", this->m_max_iter);

      Ipopt::ApplicationReturnStatus status;
      status = app->Initialize();
      if (status != Ipopt::Solve_Succeeded)
	{
	  std::cout << std::endl << std::endl << "*** Error during initialization!" << std::endl;
	}
      

      // Ask Ipopt to solve the problem
      status = app->OptimizeTNLP(nlp);
      
      if (status != Ipopt::Solve_Succeeded && status != Ipopt::Solved_To_Acceptable_Level)
	status = app->ReOptimizeTNLP(nlp);
      

      return std::make_pair(status == Ipopt::Solve_Succeeded || status == Ipopt::Solved_To_Acceptable_Level,
			    ((MinimizerConstraints*) &*nlp)->get_minimum());
    }
    
    template <class PointType, class RealValueFunction, class GradientFunction, class MinimizerConstraints>
    void
    T_Real_value_function_minimizer_Ipopt<PointType, RealValueFunction, GradientFunction, MinimizerConstraints>::set_tolerance(double tolerance)
    {
      this->m_tolerance = tolerance;
    }

    template <class PointType, class RealValueFunction, class GradientFunction, class MinimizerConstraints>
    void
    T_Real_value_function_minimizer_Ipopt<PointType, RealValueFunction, GradientFunction, MinimizerConstraints>::set_maximum_number_of_iterations(unsigned max_iter)
    {
      this->m_max_iter = max_iter;
    }

    template <class PointType, class RealValueFunction, class GradientFunction, class MinimizerConstraints>
    void
    T_Real_value_function_minimizer_Ipopt<PointType, RealValueFunction, GradientFunction, MinimizerConstraints>::set_verbose_mode(unsigned verbose_mode)
    {
      this->m_verbose_mode = verbose_mode;
    }

  }//end namespace CSB

}//end namespace SBL


#endif
