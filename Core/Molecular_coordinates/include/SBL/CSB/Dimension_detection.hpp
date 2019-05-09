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
   \file Dimension_detection.hpp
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

template <class K> class T_PCA_output{
public:
  typedef K::NT    NT;
  typedef K::Point_type Point;
  typedef K::Vector_type Vector;
  

//output of the PCA
protected:
  //center of mass
  Point m_com;
  std::vector<Vector> m_eigenvectors;
  std::vector<NT> m_eigenvalues;

public:
  Point get_com();
  std::vector<Vector> get_eigenvectors();
  std::vector<NT> get_eigenvalues();
  void set_com(const Point& com);
  void set_eigenvectors(const std::vector<Vector>& eigenvectors);
  void set_eigenvalues(const std::vector<NT>& eigenvalues);

};

    

    template <class PointIterator, class K> class T_Principal_components_analysis;
    template  <class PointIterator, class K> class T_Point_cloud_dimensionality_analysis;
    

// One PCA
//i===============================================================================
  template <class PointIterator, class K> 
class T_Principal_components_analysis{
public:
    typedef K::NT    NT;
    //typedef K::Point_type Point;
    typedef K::Vector_type Vector;
    typedef PointIterator Point_iterator;
    typedef typename Point_iterator::value_type Point;

    typedef  T_PCA_output<K> PCA_output;
protected:
     PCA_output m_pca_output;

public:
    PCA_output get_pca_output();
    void operator()(const NT& threshold,Point_iterator& begin,const Point_iterator& end);


};
  
// One PCA for each point in a PC
//i===============================================================================
template  <class PointIterator, class K> 
class T_Point_cloud_dimensionality_analysis{
public:
    typedef K::NT    NT;
    //typedef K::Point_type Point;
    typedef K::Vector_type Vector;
    typedef PointIterator Point_iterator;
    typedef typename Point_iterator::value_type Point;
    typedef T_Principal_components_analysis<PointIterator, K> Principal_components_analysis;
    typedef typename Principal_components_analysis::PCA_output PCA_output;
    typedef typename T_angular_to_euclidian_converter<Point> Angular_to_euclidan;
    typedef typename SBL::GT::T_ANN_metric_space_LAESA<distance<Point>> ANN;
  
protected:
  
    std::list<PCA_output> m_pca_outputs;

public:
    std::list<PCA_output> get_pca_outputs();
    void operator()(const NT& treshold,const NT& radius,Point_iterator& pn,const Point_iterator& end);
    void operator()(const NT& treshold, const NT& radius,Point_iterator& pn,const Point_iterator& end,const Euclidianconverter& Pointcloud_converter);
private:
    std::vector<Point> get_local_point_cloud(const ANN& query,const Point& center_point, const double& radius);



};



template <class Point_type> class Distance;
template <class Point_type> class Distance
{
public:
    typedef Pointiterator Point_iterator;
    typedef Point_type Point;
    template<coorditerator>
    coorditerator::Value_type operator()(const Point& p, const Point& q)const
    {
      typedef coorditerator coord_iterator;
      coord_iterator coordp=p.begin();
      coord_iterator coordq=q.begin();
      coorditerator::Value_type dist=0;
      while(coordp!=coordp.end())
      {
        dist+=((*coordp)-(*coordp))((*coordp)-(*coordp));
        coordp++;
        coordq++;
      }
      return sqrt(dist);
    }
};



  template<class PointIterator, class K>
  void
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::
  operator()(const NT& treshold, const NT& radius,Point_iterator& pn,const Point_iterator& end)
  {
    Distance dist;
    ANN query(dist);
    Point_cloud local_cloud;
    Principal_components_analysis Local_pca;
    Point_iterator starting_point_iterator=pn;
    while(pn!=end)
    {
      Local_cloud=get_local_point_cloud(query,*pn,radius);
      Local_pca(treshold,Local_cloud.begin(),Local_cloud.end()());
      pn++;
    }

  }
  template<class PointIterator, class K>
  template <class Euclidianconverter>
  void
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::
  operator()(const NT& treshold, const NT& radius,Point_iterator& pn,const Point_iterator& end,const Euclidianconverter& Pointcloud_converter)
  {
    Distance dist;
    ANN query(dist);
    Principal_components_analysis Local_pca;
    std::vector<Point> Euclidian_cloud=Pointcloud_converter(pn,end);
    std::vector<Point> Local_cloud;
    for(PointIterator pi=Euclidian_cloud.begin();pi!=Euclidian_cloud.end();pi++)
    {
      Local_cloud=get_local_point_cloud(dist,*pi,radius);
      Local_pca(treshold,Local_cloud.begin(),Local_cloud.end()());
    }

  }

  template<class PointIterator,class K>
  template<class Point_iterator>
  std::vector<T_Point_cloud_dimensionality_analysis<PointIterator,K>::Point>
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::get_local_point_cloud(const ANN& query,const T_Point_cloud_dimensionality_analysis<PointIterator,K>::Point& center_point, const double& radius)
  {
      std::vector<Point> local_cloud;
      query.set_query_type(ANN::ANN_BY_RANGE);
      query.set_range(radius);
      query(center_point,true,std::back_inserter(local_cloud));
      return local_cloud;
  }

  template<class PointIterator,class K>
  void
  T_Principal_components_analysis<PointIterator,K>::
  operator()(const NT& threshold,Point_iterator& begin,const Point_iterator& end)
  {

  }
  template<class PointIterator,class K>
  T_Principal_components_analysis<PointIterator,K>::PCA_output
  T_Principal_components_analysis<PointIterator,K>::
  get_pca_output()
  {
    return this->PCA_output;
  }


  }
}
