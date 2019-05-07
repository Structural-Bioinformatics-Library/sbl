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
// Author(s)     : Timothée O'Donnell and Fréderic Cazals
// Contact       : sbl-contact@inria.fr
//
//

#ifndef _SBL_CSB_DIMENTION_DETECTION_HPP_
#define _SBL_CSB_DIMENTION_DETECTION_HPP_
/**
   \file Dimention_detection.hpp
   \brief Computes given a radius a point cloud all local principal component analysies .
   \author Timothee O'Donnell and Fréderic Cazals
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b> :

   \li  SBL/GT/Trigonometric_interval_kernel.hpp

   <b>External Dependency list</b> :

   \li CGAL
*/
#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _ANN_METRIC_SPACE_LAESA_HPP_
#define _ANN_METRIC_SPACE_LAESA_HPP_
#include <SBL/GT/ANN_metric_space_LAESA.hpp>
#endif

#ifndef _CGAL_NUMBER_UTILS_H_
#define _CGAL_NUMBER_UTILS_H_
#include <CGAL/number_utils.h>
#endif

#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

  //List of classes
      template <class Point_cloud, class Metric> class T_Dimention_detection;
  /**
     \sbl_add_package_main_class{Molecular_coordinates, T_Dimention_detection,
     Computes local principal componnent analysis on local points closer than a given radius for all points in the global point cloud.,

     \details Computes local principal componnent analysis on local points closer than a given radius for all points in the global point cloud.

     \tparam Point_cloud coordinates of all points.

     \tparam Metric for conversion of point cloud to euclidian space if necessary.
     }
  */
      template <class Point_cloud, class Metric> class T_Local_dimention_detection;
  /**
     \sbl_add_package_main_class{Molecular_coordinates, T_Local_dimention_detection,
     Computes local principal componnent analysis on local set of points.,

     \details Computes local principal componnent analysis on given set of points in euclidian space.

     \tparam Point_cloud coordinates.
     }
  */
  template<Point_type>
  class T_angular_distance_metric;
    /**
     \sbl_add_package_main_class{Molecular_coordinates, T_angular_distance_metric,
     Computes distance in angular space.,

     \details Computes distance in angular space.

     \tparam Point_cloud coordinates.
     }
    */
  template<Point_type>
  class T_angular_distance_metric
  {
      typedef double     FT;
      typedef Point_type Point;
      FT operator()(const Point& p, const Point& q)const
      {
        FT dist=0;
        FT cnt;
        for(unsigned i=0;i<Point.size();i++)
        {
            dist+=(p[i]-q[i])(p[i]-q[i]);
            cnt+=1;
        }
        return dist/cnt;
      }
  };
  /*
  class Point_type;
  class Distance;
  class Point_type
  {
  public:
    std::vector<double> coord;
    Point_type(int i = 0, int j = 0) : x(i), y(j){}
    friend std::ostream& operator<<(std::ostream& out, const Point_type& p)
    {
      out << "[";
      for(unsigned k=0;k<coord.size()-1;k++)
      {
         out << coord[k] << " ";
      }
      out << coord[coord.size()-1];
      out << "]";
      return out;
    }
  };
  class Distance
  {
  public:
    typedef double     FT;
    typedef Point_type Point;
    FT operator()(const Point& p, const Point& q)const
    {
      FT dist=0;
      FT cnt;
      for(unsigned i=0;i<Point.size();i++)
      {
          dist+=(p[i]-q[i])(p[i]-q[i]);
          cnt+=1;
      }
      return dist/cnt;
    }
  };
  */
      template <class Point_cloud, class Metric> class T_Dimention_detection
      {
      //Types

        public:

          typedef T_Dimention_detection<class Point_cloud, class Metric>                       Self;
          typedef typename Point_cloud::value_type Point;
          typedef typename SBL::GT::T_ANN_metric_space_LAESA<class Metric> ANN;
          typedef typename std::vector<Point> Centers_of_Mass;
          typedef typename std::vector<std::vector<std::vector<double>>> reference_frames;
          typedef typename std::vector<std::vector<std::vector<double>>> eigen_vectors;

      //methods and constructors
          Centers_of_Mass get_centers_of_mass();
          reference_frames get_reference_frames();
          eigen_vectors get_main_eigen_vectors();
          void operator()(const double& Covariance_percentage, const Point_cloud& Points, const double& radius);
       private:
          template<Point_iterator>
          Point_cloud get_local_point_cloud(const Point& center_point,Point_iterator& Begin,Point_iterator& end, const double& radius);

          template<Point_iterator>
          Point get_center_of_mass(Point_iterator& begin,Point_iterator& end);

      //data members
          Centers_of_Mass m_centers_of_Mass_list;
          reference_frames m_pca_reference_frame_list;
          eigen_vectors m_eigen_vectors_list;
      };// end class dimension detection

      template <class Point_cloud> class T_Local_dimention_detection
      {
    //Types
      public:

        typedef T_Local_dimention_detection<class Point_cloud>                       Self;
        typedef typename Point_cloud::value_type Point;
        typedef typename std::vector<std::vector<double>> reference_frame;
        typedef typename std::vector<std::vector<double>> eigen_vectors;

        //methods and constructors
        reference_frame get_reference_frame();
        eigen_vector get_main_eigen_vectors();
        void operator()(const double& Covariance_percentage, const Point_cloud& Local_points, const Point& COM);

        //data members
      private:
        reference_frames m_local_pca_reference_frame;
        eigen_vectors m_local_eigen_vectors;

      }; // end class local dimension detection
  template <class Point_cloud> class T_angular_distance_metric
  {
      //Types
        public:

      //methods and constructors
      Point_cloud operator()(const Point_cloud& Angular_point_cloud);

      //data members
  };
  template<class Point_cloud, class Metric>
  void
  T_Dimention_detection<Point_cloud,Metric>::
  operator()(const double& Covariance_percentage, const Point_cloud& Points, const double& radius)
  {
    Point_cloud local_cloud;
    T_Local_dimention_detection<Point_cloud> Local_pca;
    std::vector<double> COM;
    for(P i=0;i<Euclidian_point_cloud.size();i++)
    {
        local_cloud=get_local_point_cloud(i,Euclidian_point_cloud,radius);
        COM=get_center_of_mass(local_cloud);
        Local_pca(Covariance_percentage,local_cloud,COM);
        this->m_centers_of_Mass_list.pushback(COM);
        this->m_pca_reference_frame_list.pushback(Local_pca.get_reference_frame());
        this->m_eigen_vectors_list.pushback(Local_pca.get_main_eigen_vectors());
    }

  }
  template<class Point_cloud, class Metric>
  std::vector<std::vector<double>>
  T_Dimention_detection<Point_cloud,Metric>::get_centers_of_mass()
  {
    return this->m_centers_of_Mass_list;
  }

  template<class Point_cloud, class Metric>
  std::vector<std::vector<std::vector<double>>>
  T_Dimention_detection<Point_cloud,Metric>::get_main_eigen_vectors()
  {
    return this->m_eigen_vectors_list;
  }

  template<class Point_cloud, class Metric>
  std::vector<std::vector<std::vector<double>>>
  T_Dimention_detection<Point_cloud,Metric>::get_reference_frames()
  {
    return this->m_pca_reference_frame_list;
  }
  template<class Point_cloud, class Metric>
  template<class Point_iterator>
  T_Dimention_detection<Point_cloud,Metric>::Point
  T_Dimention_detection<Point_cloud,Metric>::get_center_of_mass(Point_iterator& begin,Point_iterator& end)
  {
      while(begin!=end)
      {
      }
  }
  template<class Point_cloud, class Metric>
  template<class Point_iterator>
  Point_cloud
  T_Dimention_detection<Point_cloud,Metric>::get_local_point_cloud(const T_Dimention_detection<Point_cloud,Metric>::Point& center_point,Point_iterator& begin,Point_iterator& end, const double& radius)
  {
      Metric dist;
      ANN query(dist);
      while(begin!=end)
      {
          query.add_new_point;
          begin++;
      }
      Point_cloud local_cloud;
      query.set_query_type(ANN::ANN_BY_RANGE);
      query.set_range(radius);
      query(center_point,true,std::back_inserter(local_cloud));
      return local_cloud;
  }
  /*
  template<class Point_cloud>
  Point_cloud
  T_angular_to_euclidian_point_cloud_converter<Point_cloud>::
  operator()(const Point_cloud& Angular_point_cloud)
  {

  }
  template<class Point_cloud>
  void
  T_angular_to_euclidian_point_cloud_converter<Point_cloud>::
  operator()(Point_cloud& Angular_point_cloud)
  {

  }
  */
  template<class Point_cloud>
  void
  T_Local_dimention_detection<Point_cloud>::
  operator()(const double& Covariance_percentage, const Point_cloud& Points, const std::vector<double&> COM)
  {

  }


  }
}
