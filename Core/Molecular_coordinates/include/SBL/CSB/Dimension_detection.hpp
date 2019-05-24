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

#ifndef _FSTREAM_
#define _FSTREAM_
#include <fstream>
#endif

#ifndef _CGAL_CENTROID_H_
#define _CGAL_CENTROID_H_
#include <CGAL/centroid.h>
#endif

#ifndef _ANN_METRIC_SPACE_LAESA_HPP_
#define _ANN_METRIC_SPACE_LAESA_HPP_
#include <SBL/GT/ANN_metric_space_LAESA.hpp>
#endif

#ifndef _EIGEN3_EIGEN_CORE_H_
#define _EIGEN3_EIGEN_CORE_H_
#include <eigen3/Eigen/Core>
#endif

#ifndef _EIGEN3_EIGENVALUES_
#define _EIGEN3_EIGENVALUES_
#include <eigen3/Eigen/Eigenvalues>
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
//todo: to handle both CGAL and Eigen types

//template <class K> class T_PCA_output{
template <class FT, Vector_type, Point_type> class T_PCA_output{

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
  T_PCA_output(unsigned dim) {
    // todo resa vectors
  }

  const Point& get_com() const {return m_com;}
  const std::vector<Vector>& get_eigenvectors() const {return m_eigenvectors;}
  const std::vector<FT>& get_eigenvalues() const {return m_eigenvalues;}

  // todo fill these
  std::vector<Vector>& get_eigenvectors()  {return m_eigenvectors;}
  std::vector<FT>& get_eigenvalues()  {return m_eigenvalues;}

  void set_com(const Point& mass_center);
  //todo
 // https://www.boost.org/doc/libs/1_70_0/libs/serialization/doc/tutorial.html  
  void produce_file(std::ofstream &outputfile);

  unsigned get_dimension() const {return m_eigenvectors.size();}
  
  // direction such that the eigvenvalue is >= threshold
  unsigned get_effective_dimension(const FT& eigen_threshold);
  std::vector<Vector> get_effective_reference_frame(const FT& eigen_threshold);
};

    
// Distance used to perform ANN queries
template <class K> class Distance_functor{
public:

typedef typename K::FT FT;
typedef typename K::Point_d Point;
typedef typename K::Squared_distance_d Squared_distance_d;
Squared_distance_d square_dist;

 FT operator()(const Point& p, const Point& q)const  {return sqrt( square_dist(p,q)) ;}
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
    typedef Eigen::EigenSolver<Matrix> EigenSolver;
    typedef  T_PCA_output<K> PCA_output;
protected:
     PCA_output m_pca_output;

public:

    T_Principal_components_analysis()(Point_iterator& begin,Point_iterator& end, const FT& eigen_threshold,);
    
    const PCA_output& get_pca_output() const {return m_pca_output;}
private:
    

    void compute_centered_matrix(Point_iterator& begin, Point_iterator& end, const Point& centroid, Matrix& matrix);
    
    //todo : remove???
    const std::vector<FT>& Eigenvalue_data_converter(const typename EigenSolver::EigenvalueType& eigenvalues);
    const std::vector<Vector>& Eigenvector_data_converter(const typename EigenSolver::EigenvectorsType& eigenvectors);
    
    void set_com(Point_iterator begin,Point_iterator end);

};
  
// One PCA for each point in a Point Cloud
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
    typedef typename SBL::GT::T_ANN_metric_space_LAESA<Distance_functor<K>> ANN;
  
protected:
  FT m_radius_threshold;
  FT m_eigen_threshold;
  ANN m_query; // DS used for NN queries
  
  std::vector<PCA_output> m_pca_outputs; // output

public:
    std::vector<unsigned> get_local_dimensions();
    const std::vector<PCA_output>& get_pca_outputs() const {return m_pca_outputs;}
    void output_archive(std::string output_folder);

    T_Point_cloud_dimensionality_analysis(FT radius, Point_iterator& pn,Point_iterator& end, FT eigen_treshold);
    template<class Euclidianconverter>
    T_Point_cloud_dimensionality_analysis( FT radius,Point_iterator& pn,Point_iterator& end,  Euclidianconverter Pointcloud_converter, FT eigen_treshold=0);
  
    void produce_archives(const std::string& output_folder,const std::string& Base_name);
private:
    std::vector<Point> get_local_point_cloud(const Point& center_point, const double& radius);


};



  template<class PointIterator, class K>
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::
  T_Point_cloud_dimensionality_analysis(const FT& radius,Point_iterator& pn,Point_iterator& end,const FT& eigen_treshold)
  {
    m_eigen_threshold = eigen_treshold;
    m_radius_threshold = radius;
    m_pca_outputs.reserve( std::distance(pn, end) );
    Distance_functor<K> dist;
    m_query(dist);
    for(Point_iterator begin=pn;begin!=end;begin++)
    {
        m_query.add_new_point(*begin);
    }
    Principal_components_analysis Local_pca;
    std::vector<Point> Local_cloud;
    PointIterator Local_pca_begin;
    PointIterator Local_pca_end;
    unsigned i=0;
    while(pn!=end){
      Local_cloud=get_local_point_cloud(*pn,radius);
      Local_pca_begin=Local_cloud.begin();
      Local_pca_end=Local_cloud.end();
      Local_pca(eigen_treshold, Local_pca_begin, Local_pca_end);
      m_pca_outputs[i]=Local_pca.get_pca_output();
      pn++;
    }
  }

  template<class PointIterator, class K>
  template <class Euclidianconverter>
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::
  T_Point_cloud_dimensionality_analysis(const FT& radius,Point_iterator& pn,Point_iterator& end,const Euclidianconverter& Pointcloud_converter,const FT& eigen_treshold)
  {
    m_eigen_threshold = eigen_treshold;
    m_radius_threshold = radius;
    m_pca_outputs.reserve( std::distance(pn, end) );
    Distance_functor<K> dist;
    ANN query(dist);
    m_query=query;
    for(Point_iterator begin=pn;begin!=end;begin++)
    {
        m_query.add_new_point(*begin);
    }
    Principal_components_analysis Local_pca;
    std::vector<Point> Euclidian_cloud=Pointcloud_converter(pn,end);
    std::vector<Point> Local_cloud;
    PointIterator Local_pca_begin;
    PointIterator Local_pca_end;
    unsigned i=0;
    for(PointIterator pi=Euclidian_cloud.begin();pi!=Euclidian_cloud.end();pi++)
    {
      Local_cloud=get_local_point_cloud(*pi,radius);
      Local_pca_begin=Local_cloud.begin();
      Local_pca_end=Local_cloud.end();
      Local_pca(eigen_treshold,Local_pca_begin,Local_pca_end);
      m_pca_outputs[i] = Local_pca.get_pca_output();
      i++;
    }

  }

  template<class PointIterator,class K>
  std::vector<typename K::Point_d>
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::get_local_point_cloud(const Point& center_point, const double& radius)
  {
      std::vector<Point> local_cloud;
      m_query.set_query_type(ANN::ANN_BY_RANGE);
      m_query.set_range(m_radius_threshold);
      m_query(center_point,true,std::back_inserter(local_cloud));
      return local_cloud;
  }

  template<class PointIterator,class K>
  void
  T_Principal_components_analysis<PointIterator,K>::
  operator()(const FT& threshold,Point_iterator& begin,Point_iterator& end)
  {
    unsigned dimension=std::distance(begin,end);
    set_com(begin,end);
    Matrix X = this->compute_centered_matrix(begin,end, this->m_pca_output.get_com());
    Matrix C(dimension, dimension);
    C = X * X.transpose();
    EigenSolver es(C);
    m_pca_output.set_eigenvalues(Eigenvalue_data_converter(es.eigenvalues()));
    m_pca_output.set_eigenvectors(Eigenvector_data_converter(es.eigenvectors()));
  }
  template<class PointIterator,class K>
  void
  T_Principal_components_analysis<PointIterator,K>::set_com(Point_iterator begin,Point_iterator end)
  {
    //CGAL::Dispatch_centroid<begin,(*begin).dimension()> test;
    Point com=CGAL::centroid(begin,end);
    m_pca_output.set_com(com);
  }
  template<class PointIterator,class K>
  const
  std::vector<typename K::FT>&
  T_Principal_components_analysis<PointIterator,K>::
  Eigenvalue_data_converter(const typename EigenSolver::EigenvalueType& eigenvalues)
  {

    std::vector<FT> eigenvalues_vector;
    eigenvalues_vector.reserve(eigenvalues.rows());
    for(unsigned i=0;i<eigenvalues.rows();i++)
    {
        eigenvalues_vector[i]=eigenvalues[i].real();
    }
    return eigenvalues_vector;

  }
  template<class PointIterator,class K>
  const
  std::vector<typename K::Vector_d>&
  T_Principal_components_analysis<PointIterator,K>::
  Eigenvector_data_converter(const typename EigenSolver::EigenvectorsType& eigenvectors)
  {

    std::vector<Vector> eigenvectors_vector;
    //eigenvectors_vector.reserve(eigenvectors.cols());
    for(unsigned i=0;i<eigenvectors.cols();i++)
    {
        Vector test(eigenvectors.rows());
        eigenvectors_vector.push_back(test);
        for(unsigned j=0;j<eigenvectors.rows();j++)
        {
            eigenvectors_vector[i][j]=eigenvectors[i,j].real();
        }
    }
    return eigenvectors_vector;
  }

  template<class PointIterator,class K>
  typename T_Principal_components_analysis<PointIterator,K>::Matrix
  T_Principal_components_analysis<PointIterator,K>::compute_centered_matrix(Point_iterator& begin,Point_iterator& end, const Point& centroid)
  {
    //CGAL::NT_converter<K::FT, FT> converter;
    unsigned dimension = (*begin).dimension();
    Matrix X(dimension, std::distance(begin, end));
    //typename PointContainer::const_iterator it_x = x.begin();
    unsigned i=0;
    while(begin!=end)
    {
        for(unsigned j = 0; j < dimension; j++)
            X(j, i) = (*begin)[j]-centroid[j];
        begin++;
        i++;
    }

    return X;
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
  template<class PointIterator, class K>
  void
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::produce_archives(const std::string& output_folder, const std::string& Base_name)
  {
    std::ofstream single_pca_output_file;
    for(unsigned i=0;i<m_pca_outputs.size();i++)
    {
        std::string filename=output_folder+Base_name+"_"+std::to_string(i)+".txt";
        single_pca_output_file.open(filename);
        m_pca_outputs[i].produce_file(single_pca_output_file);
        single_pca_output_file.close();
        single_pca_output_file.clear();
    }

  }

  template<class PointIterator,class K>
  std::vector<unsigned>
  T_Point_cloud_dimensionality_analysis<PointIterator,K>::get_local_dimensions()
  {
      std::vector<unsigned> local_dimensions;
      for(typename std::vector<PCA_output>::iterator begin=m_pca_outputs.begin();begin!=m_pca_outputs.end();begin++)
      {
          local_dimensions.push_back((*begin).get_dimension(m_eigen_threshold));
      }
      return local_dimensions;
  }
  template <class K>
  void
  T_PCA_output<K>::produce_file(std::ofstream& outputfile)
  {
    outputfile << "#Center of Mass" <<std::endl;
    for(unsigned i=0;i<m_com.dimension()-1;i++)
    outputfile << m_com[i];
    outputfile << m_com[m_com.dimension()-1] << std::endl;
    outputfile << "#Eigenvectors" <<std::endl;
    for(unsigned i=0;i<m_eigenvectors.size();i++)
    {
        for(unsigned j=0;j<m_eigenvectors[i].dimension()-1;j++)
        {
            outputfile << m_eigenvectors[i][j];
        }
        outputfile << m_eigenvectors[i][m_eigenvectors[i].dimension()-1] << std::endl;
    }
    outputfile << "#Eigenvalues" <<std::endl;
    for(unsigned i=0;i<m_eigenvalues.size()-1;i++)
    outputfile << m_eigenvalues[i];
    outputfile << m_eigenvalues[m_eigenvalues.size()-1] << std::endl;
  }
  template <class K>
  unsigned
  T_PCA_output<K>::get_dimension(const FT& eigen_threshold)
  {
    unsigned d=0;
    for(unsigned i=0;i<m_eigenvectors.size();i++)
    {
        if(m_eigenvalues[i]>eigen_threshold)
        {
            d+=1;
        }
    }
    return d;
  }
  template <class K>
  std::vector<typename K::Vector_d>
  T_PCA_output<K>::get_reference_frame(const FT& eigen_threshold)
  {
    std::vector<Vector> Reference_frame;
    for(unsigned i=0;i<m_eigenvectors.size();i++)
    {
        if(m_eigenvalues[i]>eigen_threshold)
        {
            Reference_frame.push_back(m_eigenvectors[i]);
        }
    }
    return Reference_frame;
  }
  }
}
#endif
