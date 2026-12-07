#ifndef _SBL_CSB_REAL_VALUE_FUNCTION_MINIMIZER_LBFGS_HPP_
#define _SBL_CSB_REAL_VALUE_FUNCTION_MINIMIZER_LBFGS_HPP_

/** \file Real_value_function_minimizer_LBFGS.hpp
    \brief Uses the header only library lbfgs++ for minimizing real valued functions.
    \author A. Roth and F. Cazals and T. Dreyfus
    \details 
    <b>Namespace</b>: CSB\n

    <b>Dependency level</b>: 0\n

    <b>Dependency list</b>: None\n
 
    <b>External Dependency list</b> :  

    \li Ipopt

    \li boost/serialization
*/

#ifndef _EIGEN3_EIGEN_CORE_
#define _EIGEN3_EIGEN_CORE
#include <Eigen/Core>
#endif

#ifndef _LBFGS_H_
#define _LBFGS_H_
#include <LBFGS.h>
#endif

#ifndef _STL_CASSERT_
#define _STL_CASSERT_
#include <cassert>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_STDEXCEPT_
#define _STL_STDEXCEPT_
#include <stdexcept>
#endif

#ifndef _BOOST_MATH_CONSTANTS_CONSTANTS_HPP_
#define _BOOST_MATH_CONSTANTS_CONSTANTS_HPP_
#include <boost/math/constants/constants.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/CSB/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes               
    template <class PointType, class RealValueFunction, class GradientFunction>
    class T_Real_value_function_minimizer_LBFGS;

    /**
       \sbl_add_package_main_class{Real_value_function_minimizer, T_Real_value_function_minimizer_LBFGS,
       Minimizer of a real valued function using the header-only library LBFGS++.,

       \details Minimizer of a real valued function.

       \tparam PointType Point type argument of the real value function.

       \tparam RealValueFunction Functor taking a Point type and returning a value.

       \tparam GradientFunction Gradient of the function represented by RealValueFunction.
       }
    */   
    template <class PointType, class RealValueFunction, class GradientFunction>
    class T_Real_value_function_minimizer_LBFGS
    {

    public:

      typedef T_Real_value_function_minimizer_LBFGS<PointType, RealValueFunction, GradientFunction> Self;

      typedef PointType                                                                       Point;
      
      typedef SBL::CSB::T_Conformation_traits<Point>                                      Conformation_traits;
      
      typedef typename Conformation_traits::FT                                               FT;

      class Function
      {

      public:
	FT operator()(const Eigen::VectorXd& x, Eigen::VectorXd& grad)
	{
	  std::vector<FT> coords;
	  for(std::size_t i = 0; i < x.size(); i++)
	    coords.push_back(x[i]);
	  Point p;
	  Conformation_traits::build(x.size(), coords.begin(), coords.end(), p);
	  Point q;
	  GradientFunction()(p, q);

	  for(std::size_t i = 0; i < x.size(); i++)
	    grad[i] = Conformation_traits::at(q, i);
	  
	  return RealValueFunction()(p);
	}
	
      };//end class Function


      //! \name Attributes
      //! @{

    private:

      LBFGSpp::LBFGSParam<FT> m_params;

      unsigned m_verbose_mode;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      
      inline T_Real_value_function_minimizer_LBFGS(void);
      

      //! @}
      //! \name Functors
      //! @{

    public:

      //! The quenched point, and whether the quench succeeded; a null point when LBFGSpp fails (line search)
      inline std::pair<bool, Point*> operator()(const Point* p)const;

      //! @}
      //! \name Tuning Minimization
      //! @{
      
    public:

      inline void set_tolerance(double tolerance);

      inline void set_maximum_number_of_iterations(unsigned max_iter);

      inline void set_verbose_mode(unsigned verbose_mode);
      
      //! @}


    };//end class T_Real_value_function_minimizer_LBFGS


    //Implementation

    template <class PointType, class RealValueFunction, class GradientFunction>
    T_Real_value_function_minimizer_LBFGS<PointType, RealValueFunction, GradientFunction>::T_Real_value_function_minimizer_LBFGS(void)
      : m_params(),
	m_verbose_mode(0)
    {
      this->m_params.epsilon=0.001;
      this->m_params.max_iterations=1000;
    }
    
    template <class PointType, class RealValueFunction, class GradientFunction>
    std::pair<bool, PointType*>
    T_Real_value_function_minimizer_LBFGS<PointType, RealValueFunction, GradientFunction>::operator()(const Point* p)const
    {
      LBFGSpp::LBFGSSolver<FT> solver(this->m_params);
      Function f;
      
      FT fx;
      Eigen::VectorXd q = Eigen::VectorXd::Zero(Conformation_traits::dimension(*p));
      for(std::size_t i = 0; i < Conformation_traits::dimension(*p); i++)
	q[i] = Conformation_traits::at(*p, i);
      // LBFGSpp throws when the line search cannot decrease the function: the quench failed, and
      // q is the last point tried, not a minimum
      int niter = 0;
      try
	{
	  niter = solver.minimize(f, q, fx);
	}
      catch(const std::exception& e)
	{
	  if(this->m_verbose_mode > 0)
	    std::cerr << "Warning: LBFGS failed: " << e.what() << std::endl;
	  return std::make_pair(false, (Point*)nullptr);
	}
      Point* qq = new Point();
      std::vector<FT> coords(Conformation_traits::dimension(*p), 0);
      for(std::size_t i = 0; i < Conformation_traits::dimension(*p); i++)
	coords[i] = q[i];
      Conformation_traits::build(coords.size(), coords.begin(), coords.end(),*qq);
      
      return std::make_pair(niter <= this->m_params.max_iterations, qq);
    }
    
    template <class PointType, class RealValueFunction, class GradientFunction>
    void
    T_Real_value_function_minimizer_LBFGS<PointType, RealValueFunction, GradientFunction>::set_tolerance(double tolerance)
    {
      this->m_params.epsilon = tolerance;
    }

    template <class PointType, class RealValueFunction, class GradientFunction>
    void
    T_Real_value_function_minimizer_LBFGS<PointType, RealValueFunction, GradientFunction>::set_maximum_number_of_iterations(unsigned max_iter)
    {
      this->m_params.max_iterations = max_iter;
    }

    template <class PointType, class RealValueFunction, class GradientFunction>
    void
    T_Real_value_function_minimizer_LBFGS<PointType, RealValueFunction, GradientFunction>::set_verbose_mode(unsigned verbose_mode)
    {
      this->m_verbose_mode = verbose_mode;
    }

  }//end namespace CSB

}//end namespace SBL


#endif
