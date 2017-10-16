// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _EXAMPLE_HEIGHT_FUNCTIONS_HPP_
#define _EXAMPLE_HEIGHT_FUNCTIONS_HPP_

/**
\file Example_height_functions.hpp

   \brief Example height and gradient functions for 2D and 3D uses of the landscape explorer.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _CMATH_
#define _CMATH_
#include <cmath>
#endif

#ifndef _CGAL_NUMBER_TYPE_CONFIG_H_
#define _CGAL_NUMBER_TYPE_CONFIG_H_
#include <CGAL/number_type_config.h>
#endif

#include <SBL/Models/Conformation_traits.hpp>

//List of classes
template <class NumberType> class T_Himmelblau_function_traits;
template <class NumberType> class T_Rastrigin_function_traits;
template <class NumberType> class T_Monkey_function_traits;
template <class NumberType> class T_Peaks_function_traits;
template <class NumberType> class T_PeaksE_function_traits;
template <class NumberType> class T_Gauss6A_function_traits;
template <class NumberType> class T_Gauss6B_function_traits;
template <class NumberType> class T_Trigo_terrain_function_traits;


/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Himmelbleau_function_traits

   \brief Traits class defining the Himmelbleau function and its gradient.

   \details Traits class defining the Himmelbleau function and its gradient (deduced from Mapple).

   \tparam NumberType Output number type of the distance.
   }
*/
template <class NumberType = double>
class T_Himmelblau_function_traits
{
public:
  
  static const unsigned dimension;

  class Get_height
  {
  public:
    typedef NumberType   FT;
    double operator()(double* p)const
    {
      double x = p[0];
      double y = p[1];
      double a = x*x + y - 11;
      double b = x + y*y - 7;
      return a*a + b*b;
    }
    template <class PointType>
    FT operator()(PointType& s)const
    {
      double* p = new double[2];
      p[0] = SBL::Models::T_Conformation_traits<PointType>::at(s, 0);
      p[1] = SBL::Models::T_Conformation_traits<PointType>::at(s, 1);
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p, double* q)const
    {
      double x = p[0];
      double y = p[1];
      q[0] = (4*(x*x+y-11))*x+2*y*y+2*x-14;
      q[1] = 2*x*x+2*y-22+(4*(y*y+x-7))*y;
      return q;
    }
    template <class Conformation>
    Conformation& operator()(const Conformation& p, Conformation& q)const
    {
      double x = SBL::Models::T_Conformation_traits<Conformation>::at(p, 0);
      double y = SBL::Models::T_Conformation_traits<Conformation>::at(p, 1);
      SBL::Models::T_Conformation_traits<Conformation>::build
	(2,
	 SBL::Models::T_Conformation_traits<Conformation>::begin(p),
	 SBL::Models::T_Conformation_traits<Conformation>::end(p), q);
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 0) = (4*(x*x+y-11))*x+2*y*y+2*x-14;
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 1) = 2*x*x+2*y-22+(4*(y*y+x-7))*y;
      return q;
    }
    
  };

};//end class T_Himmelblau_function_traits

template <class NumberType>
const unsigned T_Himmelblau_function_traits<NumberType>::dimension = 2;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Rastrigin_function_traits

   \brief Traits class defining the Rastrigin function and its gradient.

   \details Traits class defining the Rastrigin function and its gradient (deduced from Mapple).

   \tparam NumberType Output number type of the distance.
   }
*/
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
    template <class PointType>
    FT operator()(PointType& s)const
    {
      double* p = new double[2];
      p[0] = SBL::Models::T_Conformation_traits<PointType>::at(s, 0);
      p[1] = SBL::Models::T_Conformation_traits<PointType>::at(s, 1);
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p, double* q)const
    {
      double x = p[0];
      double y = p[1];
      q[0] = 40*x+400*CGAL_PI*std::sin(2*CGAL_PI*x);
      q[1] = 40*y+400*CGAL_PI*std::sin(2*CGAL_PI*y);
      return q;
    }
    template <class Conformation>
    Conformation& operator()(const Conformation& p, Conformation& q)const
    {
      double x = SBL::Models::T_Conformation_traits<Conformation>::at(p, 0);
      double y = SBL::Models::T_Conformation_traits<Conformation>::at(p, 1);
      SBL::Models::T_Conformation_traits<Conformation>::build
	(2,
	 SBL::Models::T_Conformation_traits<Conformation>::begin(p),
	 SBL::Models::T_Conformation_traits<Conformation>::end(p), q);
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 0) = 40*x+400*CGAL_PI*std::sin(2*CGAL_PI*x);
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 1) = 40*y+400*CGAL_PI*std::sin(2*CGAL_PI*y);
      return q;
    }
    
  };

};//end class T_Rastrigin_function_traits

template <class NumberType>
const unsigned T_Rastrigin_function_traits<NumberType>::dimension = 2;


/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Monkey_function_traits

   \brief Traits class defining the Monkey function (function with a monkey saddle) and its gradient.

   \details Traits class defining the Monkey function (function with a monkey saddle) and its gradient (deduced from Mapple).

   \tparam NumberType Output number type of the distance.
   }
*/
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

    template <class PointType>
    FT operator()(PointType& s)const
    {
      double* p = new double[2];
      p[0] = SBL::Models::T_Conformation_traits<PointType>::at(s, 0);
      p[1] = SBL::Models::T_Conformation_traits<PointType>::at(s, 1);
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p, double* q)const
    {
      double x = p[0];
      double y = p[1];
     
      q[0] = 3 * x * x - 3 * y * y;
      q[1] = -6 * x * y;

      return q;
    }
    template <class Conformation>
    Conformation& operator()(const Conformation& p, Conformation& q)const
    {
      double x = SBL::Models::T_Conformation_traits<Conformation>::at(p, 0);
      double y = SBL::Models::T_Conformation_traits<Conformation>::at(p, 1);
      SBL::Models::T_Conformation_traits<Conformation>::build
	(2,
	 SBL::Models::T_Conformation_traits<Conformation>::begin(p),
	 SBL::Models::T_Conformation_traits<Conformation>::end(p), q);
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 0) =  3 * x * x - 3 * y * y;
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 1) = -6 * x * y;
      return q;
    }
    
  };

};//end class T_Monkey_function_traits

template <class NumberType>
const unsigned T_Monkey_function_traits<NumberType>::dimension = 2;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Peaks_function_traits

   \brief Traits class defining the Peaks function and its gradient.

   \details Traits class defining the Peaks function and its gradient (deduced from Mapple).

   \tparam NumberType Output number type of the distance.
   }
*/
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
    template <class PointType>
    FT operator()(PointType& s)const
    {
      double* p = new double[2];
      p[0] = SBL::Models::T_Conformation_traits<PointType>::at(s, 0);
      p[1] = SBL::Models::T_Conformation_traits<PointType>::at(s, 1);
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p, double* q)const
    {
      double x = p[0];
      double y = p[1];

      q[0] = -0.6e1 * (double) (1 - x) * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) - 0.6e1 * (double) (int) std::pow((double) (1 - x), (double) 2) * (double) x * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) - 0.10e2 * (0.1e1 / 0.5e1 - (double) (3 * x * x)) * std::exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) std::pow((double) x, (double) 3) - (double) (int) std::pow((double) y, (double) 5)) * (double) x * std::exp((double) (-x * x - y * y)) - (double) (-2 * x - 2) * std::exp((double) (-(int) std::pow((double) (x + 1), (double) 2) - y * y)) / 0.3e1;

      
      q[1] = 0.3e1 * (double) (int) std::pow((double) (1 - x), (double) 2) * (double) (-2 * y - 2) * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) + 0.50e2 * (double) (int) std::pow((double) y, (double) 4) * std::exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) std::pow((double) x, (double) 3) - (double) (int) std::pow((double) y, (double) 5)) * (double) y * std::exp((double) (-x * x - y * y)) + 0.2e1 / 0.3e1 * (double) y * std::exp((double) (-(int) std::pow((double) (x + 1), (double) 2) - y * y));

      return q;
    }
    template <class Conformation>
    Conformation& operator()(const Conformation& p, Conformation& q)const
    {
      double x = SBL::Models::T_Conformation_traits<Conformation>::at(p, 0);
      double y = SBL::Models::T_Conformation_traits<Conformation>::at(p, 1);
      SBL::Models::T_Conformation_traits<Conformation>::build
	(2,
	 SBL::Models::T_Conformation_traits<Conformation>::begin(p),
	 SBL::Models::T_Conformation_traits<Conformation>::end(p), q);
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 0) =  -0.6e1 * (double) (1 - x) * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) - 0.6e1 * (double) (int) std::pow((double) (1 - x), (double) 2) * (double) x * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) - 0.10e2 * (0.1e1 / 0.5e1 - (double) (3 * x * x)) * std::exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) std::pow((double) x, (double) 3) - (double) (int) std::pow((double) y, (double) 5)) * (double) x * std::exp((double) (-x * x - y * y)) - (double) (-2 * x - 2) * std::exp((double) (-(int) std::pow((double) (x + 1), (double) 2) - y * y)) / 0.3e1;
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 1) =0.3e1 * (double) (int) std::pow((double) (1 - x), (double) 2) * (double) (-2 * y - 2) * std::exp((double) (-x * x - (int) std::pow((double) (y + 1), (double) 2))) + 0.50e2 * (double) (int) std::pow((double) y, (double) 4) * std::exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) std::pow((double) x, (double) 3) - (double) (int) std::pow((double) y, (double) 5)) * (double) y * std::exp((double) (-x * x - y * y)) + 0.2e1 / 0.3e1 * (double) y * std::exp((double) (-(int) std::pow((double) (x + 1), (double) 2) - y * y));
      return q;
    }
    
  };

};//end class T_Peaks_function_traits

template <class NumberType>
const unsigned T_Peaks_function_traits<NumberType>::dimension = 2;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_PeaksE_function_traits

   \brief Traits class defining the PeaksE function and its gradient.

   \details Traits class defining the PeaksE function and its gradient (deduced from Mapple).

   \tparam NumberType Output number type of the distance.
   }
*/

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
    template <class PointType>
    FT operator()(PointType& s)const
    {
      double* p = new double[2];
      p[0] = SBL::Models::T_Conformation_traits<PointType>::at(s, 0);
      p[1] = SBL::Models::T_Conformation_traits<PointType>::at(s, 1);
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p, double* q)const
    {
      double x = p[0];
      double y = p[1];
   
      q[0] = -0.6e1 * (double) (1 - x) * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) - 0.6e1 * (double) (int) pow((double) (1 - x), (double) 2) * (double) x * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) - (double) (-2 * x - 2) * exp((double) (-(int) pow((double) (x + 1), (double) 2) - y * y)) / 0.3e1 - 0.10e2 * (0.1e1 / 0.5e1 - (double) (3 * x * x)) * exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) pow((double) x, (double) 3) - (double) (int) pow((double) y, (double) 5)) * (double) x * exp((double) (-x * x - y * y)) - 0.3e1 / 0.2e1 * pow((double) x - 0.1e1 / 0.4e1, 0.2e1) * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y)) - pow((double) x - 0.1e1 / 0.4e1, 0.3e1) * (double) (-2 * x + 4) * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y)) / 0.2e1;

      
      q[1] = 0.3e1 * (double) (int) pow((double) (1 - x), (double) 2) * (double) (-2 * y - 2) * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) + 0.2e1 / 0.3e1 * (double) y * exp((double) (-(int) pow((double) (x + 1), (double) 2) - y * y)) + 0.50e2 * (double) (int) pow((double) y, (double) 4) * exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) pow((double) x, (double) 3) - (double) (int) pow((double) y, (double) 5)) * (double) y * exp((double) (-x * x - y * y)) + pow((double) x - 0.1e1 / 0.4e1, 0.3e1) * (double) y * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y));


      return q;
    }
    template <class Conformation>
    Conformation& operator()(const Conformation& p, Conformation& q)const
    {
      double x = SBL::Models::T_Conformation_traits<Conformation>::at(p, 0);
      double y = SBL::Models::T_Conformation_traits<Conformation>::at(p, 1);
      SBL::Models::T_Conformation_traits<Conformation>::build
	(2,
	 SBL::Models::T_Conformation_traits<Conformation>::begin(p),
	 SBL::Models::T_Conformation_traits<Conformation>::end(p), q);
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 0) = -0.6e1 * (double) (1 - x) * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) - 0.6e1 * (double) (int) pow((double) (1 - x), (double) 2) * (double) x * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) - (double) (-2 * x - 2) * exp((double) (-(int) pow((double) (x + 1), (double) 2) - y * y)) / 0.3e1 - 0.10e2 * (0.1e1 / 0.5e1 - (double) (3 * x * x)) * exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) pow((double) x, (double) 3) - (double) (int) pow((double) y, (double) 5)) * (double) x * exp((double) (-x * x - y * y)) - 0.3e1 / 0.2e1 * pow((double) x - 0.1e1 / 0.4e1, 0.2e1) * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y)) - pow((double) x - 0.1e1 / 0.4e1, 0.3e1) * (double) (-2 * x + 4) * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y)) / 0.2e1;
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 1) = 0.3e1 * (double) (int) pow((double) (1 - x), (double) 2) * (double) (-2 * y - 2) * exp((double) (-x * x - (int) pow((double) (y + 1), (double) 2))) + 0.2e1 / 0.3e1 * (double) y * exp((double) (-(int) pow((double) (x + 1), (double) 2) - y * y)) + 0.50e2 * (double) (int) pow((double) y, (double) 4) * exp((double) (-x * x - y * y)) + 0.20e2 * ((double) x / 0.5e1 - (double) (int) pow((double) x, (double) 3) - (double) (int) pow((double) y, (double) 5)) * (double) y * exp((double) (-x * x - y * y)) + pow((double) x - 0.1e1 / 0.4e1, 0.3e1) * (double) y * exp((double) (-(int) pow((double) (x - 2), (double) 2) - y * y));
      return q;
    }
    
  };

};//end class T_PeaksE_function_traits

template <class NumberType>
const unsigned T_PeaksE_function_traits<NumberType>::dimension = 2;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Gauss6A_function_traits

   \brief Traits class defining a mixture of gaussians and its gradient.

   \details Traits class defining a mixture of gaussians and its gradient (deduced from Mapple).

   \tparam NumberType Output number type of the distance.
   }
*/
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
    template <class PointType>
    FT operator()(PointType& s)const
    {
      double* p = new double[2];
      p[0] = SBL::Models::T_Conformation_traits<PointType>::at(s, 0);
      p[1] = SBL::Models::T_Conformation_traits<PointType>::at(s, 1);
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p, double* q)const
    {
      double x = p[0];
      double y = p[1];
   
      q[0] = 0.1e1 / 0.3141592654e1 * (double) (-x + 25) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.8e1 + 0.25e2 / 0.8e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + (double) (int) std::pow((double) (y - 10), (double) 2) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.10e2 + 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + (double) (int) std::pow((double) (y - 20), (double) 2) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (double) (-x + 20) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 25), (double) 2) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.3e1 + 0.10e2) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + (double) (int) std::pow((double) (y - 19), (double) 2) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.5e1 + 0.4e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.10e2 + (double) (int) std::pow((double) (y - 22), (double) 2) / 0.4e1) / 0.20e2;

      
      q[1] = 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.17e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + std::pow(y - 0.17e2, 0.2e1) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (y / 0.10e2 - 0.1e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + std::pow(y - 0.10e2, 0.2e1) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (y / 0.8e1 - 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + std::pow(y - 0.20e2, 0.2e1) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.25e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + std::pow(y - 0.25e2, 0.2e1) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (y / 0.2e1 - 0.19e2 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + std::pow(y - 0.19e2, 0.2e1) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (y / 0.2e1 - 0.11e2) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.10e2 + std::pow(y - 0.22e2, 0.2e1) / 0.4e1) / 0.20e2;

      return q;
    }
    template <class Conformation>
    Conformation& operator()(const Conformation& p, Conformation& q)const
    {
      double x = SBL::Models::T_Conformation_traits<Conformation>::at(p, 0);
      double y = SBL::Models::T_Conformation_traits<Conformation>::at(p, 1);
      SBL::Models::T_Conformation_traits<Conformation>::build
	(2,
	 SBL::Models::T_Conformation_traits<Conformation>::begin(p),
	 SBL::Models::T_Conformation_traits<Conformation>::end(p), q);
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 0) = 0.1e1 / 0.3141592654e1 * (double) (-x + 25) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.8e1 + 0.25e2 / 0.8e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + (double) (int) std::pow((double) (y - 10), (double) 2) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.10e2 + 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + (double) (int) std::pow((double) (y - 20), (double) 2) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (double) (-x + 20) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 25), (double) 2) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.3e1 + 0.10e2) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + (double) (int) std::pow((double) (y - 19), (double) 2) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.5e1 + 0.4e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.10e2 + (double) (int) std::pow((double) (y - 22), (double) 2) / 0.4e1) / 0.20e2;
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 1) =0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.17e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + std::pow(y - 0.17e2, 0.2e1) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (y / 0.10e2 - 0.1e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + std::pow(y - 0.10e2, 0.2e1) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (y / 0.8e1 - 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + std::pow(y - 0.20e2, 0.2e1) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.25e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + std::pow(y - 0.25e2, 0.2e1) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (y / 0.2e1 - 0.19e2 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + std::pow(y - 0.19e2, 0.2e1) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (y / 0.2e1 - 0.11e2) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.10e2 + std::pow(y - 0.22e2, 0.2e1) / 0.4e1) / 0.20e2;
      return q;
    }
    
  };

};//end class T_Gauss6A_function_traits

template <class NumberType>
const unsigned T_Gauss6A_function_traits<NumberType>::dimension = 2;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Gauss6B_function_traits

   \brief Traits class defining a mixture of gaussians and its gradient.

   \details Traits class defining a mixture of gaussians and its gradient (deduced from Mapple).

   \tparam NumberType Output number type of the distance.
   }
*/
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
    template <class PointType>
    FT operator()(PointType& s)const
    {
      double* p = new double[2];
      p[0] = SBL::Models::T_Conformation_traits<PointType>::at(s, 0);
      p[1] = SBL::Models::T_Conformation_traits<PointType>::at(s, 1);
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p, double* q)const
    {
      double x = p[0];
      double y = p[1];
    
      q[0] = 0.1e1 / 0.3141592654e1 * (double) (-x + 25) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.8e1 + 0.25e2 / 0.8e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + (double) (int) std::pow((double) (y - 10), (double) 2) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.10e2 + 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + (double) (int) std::pow((double) (y - 20), (double) 2) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (double) (-x + 20) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 25), (double) 2) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.3e1 + 0.10e2) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + (double) (int) std::pow((double) (y - 19), (double) 2) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.2e1 + 0.10e2) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.4e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.10e2) / 0.20e2;

      
      q[1] = 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.17e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + std::pow(y - 0.17e2, 0.2e1) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (y / 0.10e2 - 0.1e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + std::pow(y - 0.10e2, 0.2e1) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (y / 0.8e1 - 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + std::pow(y - 0.20e2, 0.2e1) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.25e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + std::pow(y - 0.25e2, 0.2e1) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (y / 0.2e1 - 0.19e2 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + std::pow(y - 0.19e2, 0.2e1) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (y / 0.5e1 - 0.17e2 / 0.5e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.4e1 + std::pow(y - 0.17e2, 0.2e1) / 0.10e2) / 0.20e2;

      return q;
    }
    template <class Conformation>
    Conformation& operator()(const Conformation& p, Conformation& q)const
    {
      double x = SBL::Models::T_Conformation_traits<Conformation>::at(p, 0);
      double y = SBL::Models::T_Conformation_traits<Conformation>::at(p, 1);
      SBL::Models::T_Conformation_traits<Conformation>::build
	(2,
	 SBL::Models::T_Conformation_traits<Conformation>::begin(p),
	 SBL::Models::T_Conformation_traits<Conformation>::end(p), q);
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 0) = 0.1e1 / 0.3141592654e1 * (double) (-x + 25) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.8e1 + 0.25e2 / 0.8e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + (double) (int) std::pow((double) (y - 10), (double) 2) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (-(double) x / 0.10e2 + 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + (double) (int) std::pow((double) (y - 20), (double) 2) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (double) (-x + 20) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + (double) (int) std::pow((double) (y - 25), (double) 2) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.3e1 + 0.10e2) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + (double) (int) std::pow((double) (y - 19), (double) 2) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (-(double) x / 0.2e1 + 0.10e2) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.4e1 + (double) (int) std::pow((double) (y - 17), (double) 2) / 0.10e2) / 0.20e2;
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 1) =0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.17e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.2e1 + std::pow(y - 0.17e2, 0.2e1) / 0.6e1) / 0.20e2 - 0.1e1 / 0.3141592654e1 * (y / 0.10e2 - 0.1e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.16e2 + std::pow(y - 0.10e2, 0.2e1) / 0.20e2) / 0.24e2 - 0.1e1 / 0.3141592654e1 * (y / 0.8e1 - 0.5e1 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 25), (double) 2) / 0.20e2 + std::pow(y - 0.20e2, 0.2e1) / 0.16e2) / 0.16e2 - 0.1e1 / 0.3141592654e1 * (y / 0.3e1 - 0.25e2 / 0.3e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.2e1 + std::pow(y - 0.25e2, 0.2e1) / 0.6e1) / 0.6e1 + 0.1e1 / 0.3141592654e1 * (y / 0.2e1 - 0.19e2 / 0.2e1) * std::exp(-(double) (int) std::pow((double) (x - 30), (double) 2) / 0.6e1 + std::pow(y - 0.19e2, 0.2e1) / 0.4e1) / 0.12e2 + 0.1e1 / 0.3141592654e1 * (y / 0.5e1 - 0.17e2 / 0.5e1) * std::exp(-(double) (int) std::pow((double) (x - 20), (double) 2) / 0.4e1 + std::pow(y - 0.17e2, 0.2e1) / 0.10e2) / 0.20e2;
      return q;
    }
    
  };

};//end class T_Gauss6B_function_traits

template <class NumberType>
const unsigned T_Gauss6B_function_traits<NumberType>::dimension = 2;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Trigo_terrain_function_traits

   \brief Traits class defining a complex function example and its gradient.

   \details Traits class defining a complex function example and its gradient (deduced from Mapple).

   \tparam NumberType Output number type of the distance.
   }
*/
template <class NumberType = double>
class T_Trigo_terrain_function_traits
{
public:
  
  static const unsigned dimension;

  class Get_height
  {
  private:
  public:
    typedef NumberType FT;
    double operator()(double* p)const
    {
      FT x = p[0];
      FT y = p[1];
      return std::pow((x*std::sin(20*y) + y*std::sin(20*x)), 2) * std::cosh(std::sin(10*x)*x) +
	std::pow((x*std::cos(10*y) - y*std::sin(10*x)), 2) * std::cosh(std::cos(20*y)*y);
    }
    template <class PointType>
    FT operator()(PointType& s)const
    {
      double* p = new double[2];
      p[0] = SBL::Models::T_Conformation_traits<PointType>::at(s, 0);
      p[1] = SBL::Models::T_Conformation_traits<PointType>::at(s, 1);
      return (*this)(p);
    }
  };

  class Get_gradient
  {
  public:
    typedef NumberType FT;
    double* operator()(double* p, double* q)const
    {
      double x = p[0];
      double y = p[1];

	 
      q[0] =
	std::pow((x*std::sin(20*y) + y*std::sin(20*x)), 2)*(10*x*std::cos(10*x) + std::sin(10*x))*std::sinh(x*std::sin(10*x)) +
	(x*std::sin(20*y) + y*std::sin(20*x))*(40*y*std::cos(20*x) + 2*std::sin(20*y))*std::cosh(x*std::sin(10*x)) +
	
	(x*std::cos(10*y) - y*std::sin(10*x))*(-20*y*std::cos(10*x) + 2*std::cos(10*y))*std::cosh(y*std::cos(20*y));
      
      
      q[1] =
	(-20*x*std::sin(10*y) - 2*std::sin(10*x))*(x*std::cos(10*y) - y*std::sin(10*x))*std::cosh(y*std::cos(20*y)) +

	(x*std::sin(20*y) + y*std::sin(20*x))*(40*x*std::cos(20*y) + 2*std::sin(20*x))*std::cosh(x*std::sin(10*x)) +
	std::pow((x*std::cos(10*y) - y*std::sin(10*x)), 2)*(-20*y*std::sin(20*y) + std::cos(20*y))*std::sinh(y*std::cos(20*y));

      return q;
    }
    
    template <class Conformation>
    Conformation& operator()(const Conformation& p, Conformation& q)const
    {
      double x = SBL::Models::T_Conformation_traits<Conformation>::at(p, 0);
      double y = SBL::Models::T_Conformation_traits<Conformation>::at(p, 1);
      SBL::Models::T_Conformation_traits<Conformation>::build
	(2,
	 SBL::Models::T_Conformation_traits<Conformation>::begin(p),
	 SBL::Models::T_Conformation_traits<Conformation>::end(p), q);
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 0) = std::pow((x*std::sin(20*y) + y*std::sin(20*x)), 2)*(10*x*std::cos(10*x) + std::sin(10*x))*std::sinh(x*std::sin(10*x)) +
	(x*std::sin(20*y) + y*std::sin(20*x))*(40*y*std::cos(20*x) + 2*std::sin(20*y))*std::cosh(x*std::sin(10*x)) +
	
	(x*std::cos(10*y) - y*std::sin(10*x))*(-20*y*std::cos(10*x) + 2*std::cos(10*y))*std::cosh(y*std::cos(20*y));
      SBL::Models::T_Conformation_traits<Conformation>::at(q, 1) = (-20*x*std::sin(10*y) - 2*std::sin(10*x))*(x*std::cos(10*y) - y*std::sin(10*x))*std::cosh(y*std::cos(20*y)) +

	(x*std::sin(20*y) + y*std::sin(20*x))*(40*x*std::cos(20*y) + 2*std::sin(20*x))*std::cosh(x*std::sin(10*x)) +
	std::pow((x*std::cos(10*y) - y*std::sin(10*x)), 2)*(-20*y*std::sin(20*y) + std::cos(20*y))*std::sinh(y*std::cos(20*y));
      return q;
    }
  };

};//end class T_Trigo_terrain_function_traits

template <class NumberType>
const unsigned T_Trigo_terrain_function_traits<NumberType>::dimension = 2;


#endif
