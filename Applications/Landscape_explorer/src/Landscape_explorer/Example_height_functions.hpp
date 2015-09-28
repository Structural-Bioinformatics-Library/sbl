#ifndef _EXAMPLE_HEIGHT_FUNCTIONS_HPP_
#define _EXAMPLE_HEIGHT_FUNCTIONS_HPP_

#ifndef _CMATH_
#define _CMATH_
#include <cmath>
#endif

#ifndef _CGAL_NUMBER_TYPE_CONFIG_H_
#define _CGAL_NUMBER_TYPE_CONFIG_H_
#include <CGAL/number_type_config.h>
#endif

//List of classes
template <class NumberType> class T_Himmelblau_function_traits;
template <class NumberType> class T_Rastrigin_function_traits;
template <class NumberType> class T_Monkey_function_traits;
template <class NumberType> class T_Peaks_function_traits;
template <class NumberType> class T_PeaksE_function_traits;
template <class NumberType> class T_Gauss6A_function_traits;
template <class NumberType> class T_Gauss6B_function_traits;

template <class NumberType = double>
class T_Himmelblau_function_traits
{
public:
  
  static const unsigned dimension;

  class Get_height
  {
  public:
    typedef NumberType FT;
    double operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      double a = x*x + y - 11;
      double b = x + y*y - 7;
      return a*a + b*b;
    }
    template <class ELSampleType>
    FT operator()(ELSampleType& s)const
    {
      double* p = new double[2];
      p[0] = s[0];
      p[1] = s[1];
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      double* q = new double[2];
      q[0] = (4*(x*x+y-11))*x+2*y*y+2*x-14;
      q[1] = 2*x*x+2*y-22+(4*(y*y+x-7))*y;
      return q;
    }
    
  };

};//end class T_Himmelblau_function_traits

template <class NumberType>
const unsigned T_Himmelblau_function_traits<NumberType>::dimension = 2;

template <class NumberType = double>
class T_Rastrigin_function_traits
{
public:
  
  static const unsigned dimension;

  class Get_height
  {
  public:
    typedef NumberType FT;
    double operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      return 20*(x*x-10*std::cos(2*CGAL_PI*x)+y*y-10*std::cos(2*CGAL_PI*y));
    }
    template <class ELSampleType>
    FT operator()(ELSampleType& s)const
    {
      double* p = new double[2];
      p[0] = s[0];
      p[1] = s[1];
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      double* q = new double[2];
      q[0] = 40*x+400*CGAL_PI*std::sin(2*CGAL_PI*x);
      q[1] = 40*y+400*CGAL_PI*std::sin(2*CGAL_PI*y);
      return q;
    }
    
  };

};//end class T_Rastrigin_function_traits

template <class NumberType>
const unsigned T_Rastrigin_function_traits<NumberType>::dimension = 2;

template <class NumberType = double>
class T_Monkey_function_traits
{
public:
  
  static const unsigned dimension;

  class Get_height
  {
  public:
    typedef NumberType FT;
    double operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      return pow(x, 0.3e1) - 0.3e1 * x * y * y;
    }
    template <class ELSampleType>
    FT operator()(ELSampleType& s)const
    {
      double* p = new double[2];
      p[0] = s[0];
      p[1] = s[1];
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      double* q = new double[2];

      q[0] = 3 * x * x - 3 * y * y;
      q[1] = -6 * x * y;

      return q;
    }
    
  };

};//end class T_Monkey_function_traits

template <class NumberType>
const unsigned T_Monkey_function_traits<NumberType>::dimension = 2;

template <class NumberType = double>
class T_Peaks_function_traits
{
public:
  
  static const unsigned dimension;

  class Get_height
  {
  public:
    typedef NumberType FT;
    double operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      return 0.3e1 * (double) (int) std::pow((double) (1 - x), (double) 2) * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) - 0.10e2 * ((double) x / 0.5e1 - (double) (int) std::pow((double) x, (double) 3) - (double) (int) std::pow((double) y, (double) 5)) * std::exp((double) (-x * x - y * y)) - std::exp((double) (-(int) std::pow((double) (x + 1), (double) 2) - y * y)) / 0.3e1;
    }
    template <class ELSampleType>
    FT operator()(ELSampleType& s)const
    {
      double* p = new double[2];
      p[0] = s[0];
      p[1] = s[1];
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      double* q = new double[2];

      q[0] = -0.6e1 * (double) (1 - x) * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) - 0.6e1 * (double) (int) std::pow((double) (1 - x), (double) 2) * (double) x * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) - 0.10e2 * (0.1e1 / 0.5e1 - (double) (3 * x * x)) * std::exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) std::pow((double) x, (double) 3) - (double) (int) std::pow((double) y, (double) 5)) * (double) x * std::exp((double) (-x * x - y * y)) - (double) (-2 * x - 2) * std::exp((double) (-(int) std::pow((double) (x + 1), (double) 2) - y * y)) / 0.3e1;

      
      q[1] = 0.3e1 * (double) (int) std::pow((double) (1 - x), (double) 2) * (double) (-2 * y - 2) * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) + 0.50e2 * (double) (int) std::pow((double) y, (double) 4) * std::exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) std::pow((double) x, (double) 3) - (double) (int) std::pow((double) y, (double) 5)) * (double) y * std::exp((double) (-x * x - y * y)) + 0.2e1 / 0.3e1 * (double) y * std::exp((double) (-(int) std::pow((double) (x + 1), (double) 2) - y * y));

      return q;
    }
    
  };

};//end class T_Peaks_function_traits

template <class NumberType>
const unsigned T_Peaks_function_traits<NumberType>::dimension = 2;



template <class NumberType = double>
class T_PeaksE_function_traits
{
public:
  
  static const unsigned dimension;

  class Get_height
  {
  public:
    typedef NumberType FT;
    double operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      return 0.3e1 * (double) (int) pow((double) (1 - x), (double) 2) * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) - exp((double) (-(int) pow((double) (x + 1), (double) 2) - y * y)) / 0.3e1 - 0.10e2 * ((double) x / 0.5e1 - (double) (int) pow((double) x, (double) 3) - (double) (int) pow((double) y, (double) 5)) * exp((double) (-x * x - y * y)) - pow((double) x - 0.1e1 / 0.4e1, 0.3e1) * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y)) / 0.2e1;
    }
    template <class ELSampleType>
    FT operator()(ELSampleType& s)const
    {
      double* p = new double[2];
      p[0] = s[0];
      p[1] = s[1];
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      double* q = new double[2];

      q[0] = -0.6e1 * (double) (1 - x) * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) - 0.6e1 * (double) (int) pow((double) (1 - x), (double) 2) * (double) x * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) - (double) (-2 * x - 2) * exp((double) (-(int) pow((double) (x + 1), (double) 2) - y * y)) / 0.3e1 - 0.10e2 * (0.1e1 / 0.5e1 - (double) (3 * x * x)) * exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) pow((double) x, (double) 3) - (double) (int) pow((double) y, (double) 5)) * (double) x * exp((double) (-x * x - y * y)) - 0.3e1 / 0.2e1 * pow((double) x - 0.1e1 / 0.4e1, 0.2e1) * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y)) - pow((double) x - 0.1e1 / 0.4e1, 0.3e1) * (double) (-2 * x + 4) * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y)) / 0.2e1;

      
      q[1] = 0.3e1 * (double) (int) pow((double) (1 - x), (double) 2) * (double) (-2 * y - 2) * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) + 0.2e1 / 0.3e1 * (double) y * exp((double) (-(int) pow((double) (x + 1), (double) 2) - y * y)) + 0.50e2 * (double) (int) pow((double) y, (double) 4) * exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) pow((double) x, (double) 3) - (double) (int) pow((double) y, (double) 5)) * (double) y * exp((double) (-x * x - y * y)) + pow((double) x - 0.1e1 / 0.4e1, 0.3e1) * (double) y * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y));


      return q;
    }
    
  };

};//end class T_PeaksE_function_traits

template <class NumberType>
const unsigned T_PeaksE_function_traits<NumberType>::dimension = 2;

template <class NumberType = double>
class T_Gauss6A_function_traits
{
public:
  
  static const unsigned dimension;

  class Get_height
  {
  public:
    typedef NumberType FT;
    double operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      return 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + (double) (int) std::pow((double) (y - 10), (double) 2) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + (double) (int) std::pow((double) (y - 20), (double) 2) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 25), (double) 2) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + (double) (int) std::pow((double) (y - 19), (double) 2) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.10e2 + (double) (int) std::pow((double) (y - 22), (double) 2) / 0.4e1) / 0.20e2;
    }
    template <class ELSampleType>
    FT operator()(ELSampleType& s)const
    {
      double* p = new double[2];
      p[0] = s[0];
      p[1] = s[1];
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      double* q = new double[2];

      q[0] = 0.1e1 / 0.3141592654e1 * (double) (-x + 25) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.8e1 + 0.25e2 / 0.8e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + (double) (int) std::pow((double) (y - 10), (double) 2) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.10e2 + 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + (double) (int) std::pow((double) (y - 20), (double) 2) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (double) (-x + 20) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 25), (double) 2) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.3e1 + 0.10e2) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + (double) (int) std::pow((double) (y - 19), (double) 2) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.5e1 + 0.4e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.10e2 + (double) (int) std::pow((double) (y - 22), (double) 2) / 0.4e1) / 0.20e2;

      
      q[1] = 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.17e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + std::pow(y - 0.17e2, 0.2e1) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (y / 0.10e2 - 0.1e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + std::pow(y - 0.10e2, 0.2e1) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (y / 0.8e1 - 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + std::pow(y - 0.20e2, 0.2e1) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.25e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + std::pow(y - 0.25e2, 0.2e1) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (y / 0.2e1 - 0.19e2 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + std::pow(y - 0.19e2, 0.2e1) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (y / 0.2e1 - 0.11e2) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.10e2 + std::pow(y - 0.22e2, 0.2e1) / 0.4e1) / 0.20e2;

      return q;
    }
    
  };

};//end class T_Gauss6A_function_traits

template <class NumberType>
const unsigned T_Gauss6A_function_traits<NumberType>::dimension = 2;

template <class NumberType = double>
class T_Gauss6B_function_traits
{
public:
  
  static const unsigned dimension;

  class Get_height
  {
  public:
    typedef NumberType FT;
    double operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      return 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + (double) (int) std::pow((double) (y - 10), (double) 2) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + (double) (int) std::pow((double) (y - 20), (double) 2) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 25), (double) 2) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + (double) (int) std::pow((double) (y - 19), (double) 2) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.4e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.10e2) / 0.20e2;
    }
    template <class ELSampleType>
    FT operator()(ELSampleType& s)const
    {
      double* p = new double[2];
      p[0] = s[0];
      p[1] = s[1];
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      double* q = new double[2];

      q[0] = 0.1e1 / 0.3141592654e1 * (double) (-x + 25) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.8e1 + 0.25e2 / 0.8e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + (double) (int) std::pow((double) (y - 10), (double) 2) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.10e2 + 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + (double) (int) std::pow((double) (y - 20), (double) 2) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (double) (-x + 20) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 25), (double) 2) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.3e1 + 0.10e2) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + (double) (int) std::pow((double) (y - 19), (double) 2) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.2e1 + 0.10e2) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.4e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.10e2) / 0.20e2;

      
      q[1] = 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.17e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + std::pow(y - 0.17e2, 0.2e1) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (y / 0.10e2 - 0.1e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + std::pow(y - 0.10e2, 0.2e1) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (y / 0.8e1 - 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + std::pow(y - 0.20e2, 0.2e1) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.25e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + std::pow(y - 0.25e2, 0.2e1) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (y / 0.2e1 - 0.19e2 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + std::pow(y - 0.19e2, 0.2e1) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (y / 0.5e1 - 0.17e2 / 0.5e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.4e1 + std::pow(y - 0.17e2, 0.2e1) / 0.10e2) / 0.20e2;

      return q;
    }
    
  };

};//end class T_Gauss6B_function_traits

template <class NumberType>
const unsigned T_Gauss6B_function_traits<NumberType>::dimension = 2;


#endif
