// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//
#ifndef _SBL_GT_CLUSTER_ENGINE_K_MEANS_COM_HPP_
#define _SBL_GT_CLUSTER_ENGINE_K_MEANS_COM_HPP_


/**
   \file Cluster_engine_k_means.hpp
   \brief K means algorithm with different initialization methods.
   \author Frederic Cazals, Tom Dreyfus, Guillaume Carriere

   \details 
   <b>Namespace</b>: Modules\n
   <b>Dependency level</b>: 0\n
   <b>Dependency list</b>: None\n
   <b>External Dependency list</b> :

 */

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

#ifndef _STL_CMATH_
#define _STL_CMATH_
#include <cmath> 
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits> 
#endif

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm> 
#endif

#ifndef _STL_RANDOM_
#define _STL_RANDOM_
#include <random> 
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream> 
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream> 
#endif

#ifndef _CGAL_ORIGIN_H_
#define _CGAL_ORIGIN_H_
#include <CGAL/Origin.h>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#include <CGAL/Cartesian_d.h>
#include <eigen3/Eigen/Dense>

namespace SBL
{

  namespace GT
  {
    // Euclidean case: points and vectors needed
    template <class PointType, class VectorType>     class T_Cluster_engine_k_means_com_euclidean;
    // S^d: vectors only needed
    template <class VectorType, class VectorTypeInitializer>                      class T_Cluster_engine_k_means_com_Sd;


    template <class PointType>                      class T_Cluster_engine_k_means_com_Td;

    /**
       \sbl_add_package_internal_class{Cluster_engines, 
       \class T_Cluster_engine_k_means_com_euclidean
       \brief Representation of a center of mass for k-means  in Euclidean spaces.
       \details The representation used for a center of mass in a Euclidean space. must provide a
       += operation since we accumulate points on a center.
       It makes use of Point and Vector initializers to handle various implementations for points and vectors
       
       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.

       }
    */
    template <>
    class T_Cluster_engine_k_means_com_euclidean<CGAL::Cartesian_d<double>::Point_d, CGAL::Cartesian_d<double>::Vector_d>
    {
      //Types
    public:

      typedef T_Cluster_engine_k_means_com_euclidean<CGAL::Cartesian_d<double>::Point_d, CGAL::Cartesian_d<double>::Vector_d> Self;
      typedef CGAL::Cartesian_d<double>::Point_d         Point;
      typedef CGAL::Cartesian_d<double>::Vector_d        Vector;
      typedef double            FT;
      
      //! \name Attributes
      //! @{
  
    private:
      
      Point       m_com;      // Initial points; incremented by addings pts in the cluster
      Vector      m_next_com; // Obtained by adding up points in the cluster
      std::size_t m_num_points;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      //! Initialize the center of mass at the origin in a D-dimensional space.
      inline T_Cluster_engine_k_means_com_euclidean(unsigned d)
        : m_com(Point(d, CGAL::ORIGIN)),
      m_next_com(Point(d, CGAL::ORIGIN) - Point(d, CGAL::ORIGIN)),
      m_num_points(0)
      {}

      //! Initialize the center of mass from a unique point.
      inline T_Cluster_engine_k_means_com_euclidean(const Point& p)
      : m_com(p),
      m_next_com(Point(p.dimension(), CGAL::ORIGIN) - Point(p.dimension(), CGAL::ORIGIN)),
      m_num_points(0)	
      {}

      //! Initialize the center of mass from another center of mass.
      inline T_Cluster_engine_k_means_com_euclidean(const Vector& v)
      : m_com(Point(v.dimension(), v.cartesian_begin(), v.cartesian_end())),
      m_next_com(Point(v.dimension(), CGAL::ORIGIN) - Point(v.dimension(), CGAL::ORIGIN)),
      m_num_points(0)	
      {} 


      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const Point& get(void)const     {return this->m_com;}
      
      // Increment the sum of centered points
      inline void add_next(const Point& p){  
        this->m_num_points++;
        this->m_next_com += (p - Point(p.dimension(), CGAL::ORIGIN)); // Substract origin to obtain a vector type
      }
     
      // Divide the sum by the num of points, and return: this is the center of mass
      inline Self get_next(void)const {return Self(this->m_next_com / FT(this->m_num_points));}

      inline size_t get_num_points() const {return m_num_points;}
      //! @}
    };//end class T_Cluster_engine_k_means_com_euclidean



    template <>
    class T_Cluster_engine_k_means_com_euclidean<Eigen::VectorXd, Eigen::VectorXd>
    {
      //Types
    public:

      typedef T_Cluster_engine_k_means_com_euclidean<Eigen::VectorXd, Eigen::VectorXd> Self;
      typedef Eigen::VectorXd Point;
      typedef double            FT;

      //! \name Attributes
      //! @{
  
    private:
      
      Point       m_com;      // Initial points; incremented by addings pts in the cluster
      Point       m_next_com; // Obtained by adding up points in the cluster
      std::size_t m_num_points;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      inline T_Cluster_engine_k_means_com_euclidean(unsigned d)
        : m_com(Point::Zero(d)),
      m_next_com(Point::Zero(d)),
      m_num_points(0)
      {}
     
      inline T_Cluster_engine_k_means_com_euclidean(const Point& p)
      : m_com(p),
      m_next_com(Point::Zero(p.size())),
      m_num_points(0)	
      {}
      
      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const Point& get(void)const     {return this->m_com;}
      
      // Increment the sum of centered points
      inline void add_next(const Point& p){  
        this->m_num_points++;
        this->m_next_com += p;
      }
      
      // Divide the sum by the num of points, and return: this is the center of mass
      inline Self get_next(void)const {return Self(this->m_next_com / FT(this->m_num_points));}

      inline size_t get_num_points() const {return m_num_points;}
      //! @}
    };//end class T_Cluster_engine_k_means_com_euclidean



    /**
       \sbl_add_package_internal_class{Cluster_engines, 
       \class T_Cluster_engine_k_means_com_Td
       \brief Representation of a center of mass in k-means algorithm.
       \brief Representation of a center of mass for k-means on the unit torus T^d.
       \details The representation used for a center on the unit torus T^d. must provide a
       += operation since we accumulate points on a center. Also expected is a functor
       to initialize the center of mass on the unit torus--an operation depending on 
       the type used.
       
       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.

       }
    */
 
    template <>
    class T_Cluster_engine_k_means_com_Td<Eigen::VectorXd>
    {
      //Types
    public:

      typedef T_Cluster_engine_k_means_com_Td<Eigen::VectorXd> Self;
      
      typedef Eigen::VectorXd Point;
      typedef std::pair<Point, Point>  Vector;
      typedef double            FT;
      
      //! \name Attributes
      //! @{
  
    private:
      
      Point       m_com;      // Initial points; incremented by addings pts in the cluster
      Vector      m_next_com; // Obtained by adding up points in the cluster
      std::size_t m_num_points;

      //! @}
      //! \name Constructors
      //! @{

    public:
      inline T_Cluster_engine_k_means_com_Td(unsigned d)
        : m_com(Point::Zero(d)),
      m_next_com({Point::Zero(d), Point::Zero(d)}),
      m_num_points(0)
      {}
     
      inline T_Cluster_engine_k_means_com_Td(const Point& p)
      : m_com(p),
      m_next_com({Point::Zero(p.size()), Point::Zero(p.size())}),
      m_num_points(0)
      {}
      
      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const Point& get(void)const     {return this->m_com;}
      
      // Increment the sum of centered points
      inline void add_next(const Point& p){
        this->m_num_points++;
        this->m_next_com.first.array() += p.array().cos();
        this->m_next_com.second.array() += p.array().sin();
      }
      
      // Divide the sum by the num of points, and return: this is the center of mass
      inline Self get_next(void)const {return Self(this->m_next_com.first.array().binaryExpr(this->m_next_com.second.array(), 
      [](double yi, double xi) {return std::atan2(yi, xi);}));}

      inline size_t get_num_points() const {return m_num_points;}
      //! @}
    };//end class T_Cluster_engine_k_means_com_Td
    





    /**
       \sbl_add_package_internal_class{Cluster_engines, 
       \class T_Cluster_engine_k_means_com_Sd
       \brief Representation of a center of mass in k-means algorithm.
       \brief Representation of a center of mass for k-means on the unit sphere S^d.
       \details The representation used for a center on the unit sphere S^d. must provide a
       += operation since we accumulate points on a center. Also expected is a functor
       to initialize the center of mass on the unit sphere--an operation depending on 
       the type used.
       
       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.

       }
    */
    template <class VectorType, class CenterOfMassInitializer>
    class T_Cluster_engine_k_means_com_Sd
    {
      //Types
    public:

      typedef T_Cluster_engine_k_means_com_Sd<VectorType,CenterOfMassInitializer> Self;
      // typedef PointType         Point;
      typedef VectorType        Point;
      typedef VectorType        Vector;
      typedef CenterOfMassInitializer Center_of_mass_initializer;
      typedef double            FT;
      
      //! \name Attributes
      //! @{
  
    private:
      
      Point       m_com;      // Initial points; incremented by addings pts in the cluster
      Vector      m_next_com; // Obtained by adding up points in the cluster
      std::size_t m_num_points;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      //! Initialize the center of mass at the origin in a D-dimensional space.
    inline T_Cluster_engine_k_means_com_Sd(unsigned d) :
      m_com(Center_of_mass_initializer()(d)), m_next_com(Center_of_mass_initializer()(d)), m_num_points(0)
    {}

      //! Initialize the center of mass from a unique point.
    inline T_Cluster_engine_k_means_com_Sd(const Point& p) :
	m_com(p),   m_next_com(Center_of_mass_initializer()(p.rows())), m_num_points(0)
    {}
    
      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const Point& get(void)const     {return this->m_com;}
      
      // Increment the sum of centered points: when points=vectors, just add up
      inline void add_next(const Point& p){  
	this->m_num_points++;
	this->m_next_com += p;
      }
      
      // Normalise the vector: center of mass on Sd
      inline Self get_next(void)const {
	Point tmp = this->m_next_com; return tmp.normalized();
	// return this->m_next_com.normalize();// conflict with const
      }
      
      inline size_t get_num_points() const {return m_num_points;}
      //! @}
    };//end class T_Cluster_engine_k_means_com_Sd
    

  }//end namespace GT
}//end namespace SBL

#endif
