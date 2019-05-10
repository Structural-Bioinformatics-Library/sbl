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

#ifndef _SBL_CSB_DIMEFTION_DETECTION_HPP_
#define _SBL_CSB_DIMEFTION_DETECTION_HPP_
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

#ifndef _CGAL_CENTROID_H_
#define _CGAL_CENTROID_H_
#include <CGAL/centroid.h>
#endif

#ifndef _ANN_METRIC_SPACE_LAESA_HPP_
#define _ANN_METRIC_SPACE_LAESA_HPP_
#include <SBL/GT/ANN_metric_space_LAESA.hpp>
#endif

#ifndef _CGAL_NT_CONVERTER_H_
#define _CGAL_NT_CONVERTER_H_
#include <CGAL/NT_converter.h>
#endif

#ifndef _EIGEN3_EIGEN_CORE_H_
#define _EIGEN3_EIGEN_CORE_H_
#include <eigen3/Eigen/Core>
#endif

#ifndef _EIGEN3_EIGENVALUES_
#define _EIGEN3_EIGENVALUES_
#include <Eigen/Eigenvalues>
#endif

#ifndef _CGAL_NUMBER_UTILS_H_
#define _CGAL_NUMBER_UTILS_H_
#include <CGAL/number_utils.h>
#endif

#ifndef _SBL_GT_TRIGONOMETRIC_IFTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

  //List of classes

template <class K> class T_PCA_output{
public:
  //typedef typename T_PCA_output<K> self;
  typedef typename K::FT    FT;
  typedef typename K::Point_d Point;
  typedef typename K::Vector_d Vector;
  

//output of the PCA
protected:
  //center of mass
  Point m_com;
  std::vector<Vector> m_eigenvectors;
  std::vector<FT> m_eigenvalues;

public:
  //todo: return const&
  const& Point get_com() {return m_com;} 
  const std::vector<Vector>& get_eigenvectors() const;
  std::vector<FT> get_eigenvalues();
  void set_com(const Point& mass_center);
  void set_eigenvectors(const std::vector<Vector>& eigenvectors);
  void set_eigenvalues(const std::vector<FT>& eigenvalues);

// todo implement a serialized output into an archive
};

    
// Distance used to perform ANN queries
template <class K> Distance_functor{
public:

typedef typename K::NT NT;
typedef typename K::Point_d Point_d;

 NT operator()(const& Point_d p, const& Point_d q)  {return sqrt( Vector_d(p, q) * Vector_d(p, q)) ;}
};

// defined and then implemented
    template <class PointIterator, class K> class T_Principal_components_analysis;
    template  <class PointIterator, class K> class T_Point_cloud_dimensionality_analysis;
    

// One PCA
//i===============================================================================
  template <class PointIterator, class K> 
class T_Principal_components_analysis{
public:
    typedef typename K::FT    FT;
    typedef typename K::Point_d Point;
    typedef typename K::Vector_d Vector;
    typedef PointIterator Point_iterator;
    typedef Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>     Matrix;
    typedef  T_PCA_output<K> PCA_output;
protected:
     PCA_output m_pca_output;

public:
    // todo return const&
    PCA_output get_pca_output();
    void operator()(const FT& threshold,Point_iterator& begin,const Point_iterator& end);
private:
    Matrix compute_centered_matrix(Point_iterator& begin, const Point_iterator& end, const Point_3& centroid);


};
  
// One PCA for each point in a PC
//i===============================================================================
template  <class PointIterator, class K> 
class T_Point_cloud_dimensionality_analysis{
public:
    typedef typename K::FT    FT;
    typedef typename K::Point_d Point;
    typedef typename K::Vector_d Vector;
    typedef PointIterator Point_iterator;
    typedef T_Principal_components_analysis<PointIterator, K> Principal_components_analysis;
    typedef typename Principal_components_analysis::PCA_output PCA_output;
    typedef typename SBL::GT::T_ANN_metric_space_LAESA<Distance<K>> ANN;
  
protected:
  FT m_dist_threshold;
   ANN m_query; // DS used for NN queries
  
  std::vector<PCA_output> m_pca_outputs; // output

public:
    const std::vector<PCA_output>& get_pca_outputs() const {return m_pca_outputs;}

//todo pick meaningful names

T_Point_cloud_dimensionality_analysis(const FT& treshold,const FT& radius, Point_iterator& pn, const Point_iterator& end){
  m_dist_threshold = ;
  m_eigen_threshold = ;
  
  m_pca_outputs.reserve( distance(begin, end) ); // allocate memory once for all. todo check
  
  // to build the N NDS
}
    template<class Euclidianconverter>
    void operator()(const FT& treshold, const FT& radius,Point_iterator& pn,const Point_iterator& end,const Euclidianconverter& Pointcloud_converter);

private:
    std::vector<Point> get_local_point_cloud(const Point& center_point, const double& radius);

// todo implement a serialized output into an archive: the serialization of the vector output will call the output of the PCA_output

};



  template<class PointIterator, class K>
  void
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::
  operator()(const FT& treshold, const FT& radius,Point_iterator& pn,const Point_iterator& end)
  {
    Distance<K> dist;
    ANN query(dist);
    std::vector<Point> local_cloud;
    Principal_components_analysis Local_pca;
    Point_iterator starting_point_iterator=pn;
    std::vector<Point> Local_cloud;
    while(pn!=end){
      // todo store the result
      Local_cloud=get_local_point_cloud(query,*pn,radius);
      Local_pca(treshold, Local_cloud.begin(), Local_cloud.end());
      pn++;
    }
  }

  template<class PointIterator, class K>
  template <class Euclidianconverter>
  void
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::
  operator()(const FT& treshold, const FT& radius,Point_iterator& pn,const Point_iterator& end,const Euclidianconverter& Pointcloud_converter)
  {
    Distance<K> dist;
    ANN query(dist);
    Principal_components_analysis Local_pca;
    std::vector<Point> Euclidian_cloud=Pointcloud_converter(pn,end);
    std::vector<Point> Local_cloud;
    for(int i=0, PointIterator pi=Euclidian_cloud.begin();pi!=Euclidian_cloud.end();pi++, i++)
    {
      Local_cloud=get_local_point_cloud(dist,*pi,radius);
      Local_pca(treshold,Local_cloud.begin(),Local_cloud.end()());

      //todo pick the right solution
      this->m_pca_outputs.push_back(Local_pca.get_pca_output());
      this->m_pca_outputs[i] = Local_pca.get_pca_output();
    }

  }

  template<class PointIterator,class K>
  std::vector<typename K::Point_d>
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::get_local_point_cloud(const Point& center_point, const double& radius)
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
  operator()(const FT& threshold,Point_iterator& begin,const Point_iterator& end)
  {
    this->m_pca_output.set_com(CGAL::centroid(begin,end,CGAL::Dimension_tag<(*begin).dimension()>()));
    Matrix X = this->compute_centered_matrix((*begin).dimension(),begin,end, this->m_pca_output.get_com());
    Matrix C(dimension, dimension);
    C = X * X.transpose();
    EigenSolver<Matrix> es(C);
    std::cout << "The eigenvalues of A are:" << std::endl << es.eigenvalues() << std::endl;
    std::cout << "The matrix of eigenvectors, V, is:" << std::endl << es.eigenvectors() << std::endl << std::endl;
  }


  template<class PointIterator,class K>
  typename T_Principal_components_analysis<PointIterator,K>::Matrix
  T_Principal_components_analysis<PointIterator,K>::compute_centered_matrix(Point_iterator& begin,const Point_iterator& end,unsigned& Point_number, const Point_3& centroid)
  {
    CGAL::NT_converter<typename PointContainer::value_type::R::FT, FT> converter;
    unsigned dimension = (*begin).dimension();
    Matrix X(dimension, Point_number);
    typename PointContainer::const_iterator it_x = x.begin();
    unsigned i=0;
    while(begin!=end)
    {
        for(unsigned j = 0; j < dimension; j++)
            X(j, i) = converter((*begin)[j]-centroid[j]);
        begin++;
        i++;
    }

    return X;
  }
  template<class PointIterator,class K>
  typename T_Principal_components_analysis<PointIterator,K>::PCA_output
  T_Principal_components_analysis<PointIterator,K>::
  get_pca_output()
  {
    return this->m_pca_output;
  }
  template <class K>
  void
  T_PCA_output<K>::set_com(const Point& center)
  {
      this->m_com=center;
  }
  template <class K>
  void
  T_PCA_output<K>::set_eigenvalues(const std::vector<FT>& eigenvalues)
  {
      this->m_eigenvalues=eigenvalues;
  }
  template <class K>
  void
  T_PCA_output<K>::set_eigenvectors(const std::vector<Vector>& eigenvectors)
  {
      this->m_eigenvectors=eigenvectors;
  }
  template <class K>
  typename T_PCA_output<K>::Point
  T_PCA_output<K>::get_com()
  {
      return this->m_com;
  }
  template <class K>
  std::vector<typename K::FT>
  T_PCA_output<K>::get_eigenvalues()
  {
      return this ->m_eigenvalues;
  }
  template <class K>
  std::vector<typename T_PCA_output<K>::Vector>
  T_PCA_output<K>::get_eigenvectors()
  {
      return this->m_eigenvectors;
  }
  }
}
#endif
