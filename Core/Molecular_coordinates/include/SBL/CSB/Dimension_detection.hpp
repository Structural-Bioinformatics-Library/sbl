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
#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif
#ifndef _BOOST_ARCHIVE_XML_iARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_iARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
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

//template <class Eigen_coordinates_Matrix_type> class T_PCA_output{
template <class Eigen_coordinates_Matrix_type> class T_PCA_output{

public:
  typedef T_PCA_output<Eigen_coordinates_Matrix_type> self;
  typedef typename Eigen_coordinates_Matrix_type::Scalar     FT;
  typedef Eigen_coordinates_Matrix_type             Point;
  typedef Eigen_coordinates_Matrix_type             Vectors;
  typedef Eigen_coordinates_Matrix_type             Values;
  typedef Eigen_coordinates_Matrix_type             Matrix;
  

//output of the PCA
protected:
  //center of mass
  Point m_com;
  Vectors m_eigenvectors;
  Values m_eigenvalues;
  
public:

  T_PCA_output(unsigned points_number,unsigned dim) {
    m_com(1,dim);
    m_eigenvectors(points_number,dim);
    m_eigenvalues(points_number,1);
  }
  const Point& get_com() const {return m_com;}
  const Vectors& get_eigenvectors() const {return m_eigenvectors;}
  const Values& get_eigenvalues() const {return m_eigenvalues;}

  void set_com(const Point& mass_center);
  void set_eigenvalues(const Matrix& eigenvalues);
  void set_eigenvectors(const Matrix& eigenvectors);
  void produce_txt_file(std::ofstream &outputfile);

  unsigned get_dimension() const {return m_eigenvectors.size();}
  
  // direction such that the eigvenvalue is >= threshold
  unsigned get_effective_dimension(const FT& eigen_threshold);
  std::vector<Matrix> get_effective_reference_frame(const FT& eigen_threshold);
  private:
      friend class boost::serialization::access;
      template<class Archive>
      void serialize(Archive & ar, const unsigned int version)
      {
          for(unsigned i=0;i<m_com.size();i++)
          ar & m_com;
          for(unsigned i=0;i<m_eigenvalues.size();i++)
          {
              ar & m_eigenvalues[i];
              for(unsigned j=0;j<m_eigenvectors.cols();j++)
              ar & m_eigenvectors[i,j];
          }
      }
};

    
// Distance used to perform ANN queries
template <class Eigen_coordinates_Matrix_type> class Distance_functor{
public:

      typedef typename Eigen_coordinates_Matrix_type::Scalar    FT;
      typedef Eigen_coordinates_Matrix_type Point;


 FT operator()(const Point& p, const Point& q)const  {return (p-q).norm(); ;}
};

// defined and then implemented
    template <class Eigen_coordinates_Matrix_type> class T_Principal_components_analysis;
    template <class Eigen_coordinates_Matrix_type> class T_Point_cloud_dimensionality_analysis;
    

// One PCA
//i===============================================================================
  //template <class Eigen_coordinates_Matrix_type>
template <class Eigen_coordinates_Matrix_type> class T_Principal_components_analysis{
public:
    typedef T_Principal_components_analysis<Eigen_coordinates_Matrix_type> self;
    typedef Eigen_coordinates_Matrix_type                                           Matrix;
    typedef typename T_PCA_output<Matrix>::FT                 FT;
    typedef typename T_PCA_output<Matrix>::Point              Point;
    typedef typename T_PCA_output<Matrix>::Vectors            Vectors;
    typedef typename T_PCA_output<Matrix>::Values             Values;
    typedef Eigen::EigenSolver<Matrix> EigenSolver;
    typedef  T_PCA_output<Matrix> PCA_output;
public:

    const PCA_output& operator()(const Matrix& Point_cloud_Coordinates)const;

private:
    

    const Matrix& compute_centered_matrix(const Matrix& Point_cloud_Coordinates, const Point& centroid)const;
    
    void set_com(const Matrix& Coordinates, PCA_output &pca_output) const;

};
  
// One PCA for each point in a Point Cloud
//i===============================================================================
//template  <class Eigen_coordinates_Matrix_type>
  template <class Eigen_coordinates_Matrix_type>
class T_Point_cloud_dimensionality_analysis{
public:
    typedef T_Point_cloud_dimensionality_analysis<Eigen_coordinates_Matrix_type> self;
    typedef Eigen_coordinates_Matrix_type                                           Matrix;
    typedef typename T_PCA_output<Matrix>::FT                 FT;
    typedef typename T_PCA_output<Matrix>::Point              Point;
    typedef typename T_PCA_output<Matrix>::Vectors            Vectors;
    typedef typename T_PCA_output<Matrix>::Values             Values;
    typedef T_Principal_components_analysis<Matrix>           Principal_components_analysis;
    typedef typename Principal_components_analysis::PCA_output PCA_output;
    typedef typename SBL::GT::T_ANN_metric_space_LAESA<Distance_functor<Matrix>> ANN;
    typedef typename std::vector<std::pair<FT,FT>> Distance_dimention_pairs;
  
protected:
  Distance_dimention_pairs m_dists_dims;
  Principal_components_analysis m_pca;
  FT m_radius_threshold;
  FT m_eigen_threshold;
  ANN m_query; // DS used for NN queries
  
  std::vector<PCA_output> m_pca_outputs; // output

public:
    //
    const Distance_dimention_pairs& get_distance_dimention_pairs()const{return m_dists_dims;}
    const std::vector<PCA_output>& get_pca_outputs() const {return m_pca_outputs;}
    void output_archive(std::string output_folder);

    T_Point_cloud_dimensionality_analysis(FT radius, const Matrix& General_point_cloud_coordinates, FT eigen_threshold=0);
    template<class Euclidianconverter>
    T_Point_cloud_dimensionality_analysis( FT radius, const Matrix& General_point_cloud_coordinates ,  Euclidianconverter Pointcloud_converter, FT eigen_threshold=0);
  
    void produce_txt_archives(const std::string& output_folder,const std::string& Base_name);
    template<class Euclidianconverter>
    T_Point_cloud_dimensionality_analysis(const Matrix& General_point_cloud_coordinates, Euclidianconverter Pointcloud_converter, FT eigen_threshold, FT radius_step,FT dmax);

private:
    //get local points inside a sphere of given radius around a point
    const Matrix& get_local_point_cloud(const Point& center_point, const double& radius);
    void update_local_point_cloud(const double& radius,const std::vector<std::pair<unsigned,FT>>& Distance_index_pairs,Matrix& Local_cloud,const Matrix& General_point_cloud);
    friend class boost::serialization::access;
    //output boost xml serialisation
    template<class Archive>
    void serialize(Archive & ar, const unsigned int version)
    {
        for(unsigned i=0;i<m_pca_outputs.size();i++)
            ar & m_pca_outputs[i];
    }
    // sort a vector of pairs index distance according to distance
    bool compare(const std::pair<unsigned,FT> &a,const std::pair<unsigned,FT> &b){
        return a.second<b.second;
    }

};

  template<class Eigen_coordinates_Matrix_type>
  template <class Euclidianconverter>
  T_Point_cloud_dimensionality_analysis<Eigen_coordinates_Matrix_type>::
  T_Point_cloud_dimensionality_analysis(const Matrix& General_point_cloud_coordinates, Euclidianconverter Pointcloud_converter, FT eigen_threshold, FT radius_step,FT dmax)
  {

    unsigned Points_number=General_point_cloud_coordinates.rows();
    m_dists_dims.reserve(trunc(dmax/radius_step));
    m_pca_outputs.reserve(1);
    m_eigen_threshold = eigen_threshold;
    Matrix Euclidian_cloud=Pointcloud_converter(General_point_cloud_coordinates);
    Distance_functor<Eigen_coordinates_Matrix_type> dist;
    Matrix Local_cloud;
    std::vector<std::pair<unsigned,FT>> Point_index_distance_pairs;
    Point_index_distance_pairs.reserve(Points_number-1);
    //for all points
    for(unsigned i=0;i<Euclidian_cloud.rows();i++)
    {
        // for all pair of points
        for(unsigned j=0;j<Euclidian_cloud.rows();j++)
        {
            //store j and distance ij in vector
            if(i<j)
            {
                Point_index_distance_pairs[j]=make_pair(j,dist(Euclidian_cloud.row(i),Euclidian_cloud.row(j)));
            }
            else
            {
                if(i>j)
                {
                    Point_index_distance_pairs[j-1]=make_pair(j,dist(Euclidian_cloud.row(i),Euclidian_cloud.row(j)));
                }
            }
        }
        //sort indices distances vector according to distance
        std::sort(Point_index_distance_pairs.begin(),Point_index_distance_pairs.end(),compare);
        //for all radius step
        for(unsigned j=0;j<m_dists_dims.size();j++)
        {
            //perform pca on local point cloud
            update_local_point_cloud(radius_step*(j+1),Point_index_distance_pairs,Local_cloud,Euclidian_cloud);
            m_pca_outputs[0]=m_pca(Local_cloud);
            m_dists_dims[j].second+=m_pca_outputs[0].get_effective_dimension(m_eigen_threshold);
        }
        //clear vectors for next point
        m_pca_outputs.clear();
        Point_index_distance_pairs.clear();
    }
    for(unsigned i=0;i<m_dists_dims.size();i++)
    {
        m_dists_dims[i].first=radius_step*(i+1);
        m_dists_dims[i].second/=m_dists_dims.size();
    }
  }

  template<class Eigen_coordinates_Matrix_type>
  T_Point_cloud_dimensionality_analysis<Eigen_coordinates_Matrix_type>::
  T_Point_cloud_dimensionality_analysis(FT radius, const Matrix& General_point_cloud_coordinates, FT eigen_threshold)
  {
    unsigned Points_number=General_point_cloud_coordinates.rows();
    m_pca_outputs.reserve(Points_number);
    m_eigen_threshold = eigen_threshold;
    m_radius_threshold = radius;
    Distance_functor<Eigen_coordinates_Matrix_type> dist;
    m_query(dist);
    for(unsigned i=0;i<General_point_cloud_coordinates.rows();i++)
    {
        m_query.add_new_point(General_point_cloud_coordinates.row(i));
    }
    Matrix Local_cloud;
    for(unsigned i=0;i<General_point_cloud_coordinates.rows();i++)
    {
        Local_cloud=get_local_point_cloud(General_point_cloud_coordinates.col(i),radius);
        m_pca_outputs[i]=m_pca(Local_cloud);
    }
  }

  template<class Eigen_coordinates_Matrix_type>
  template <class Euclidianconverter>
  T_Point_cloud_dimensionality_analysis<Eigen_coordinates_Matrix_type>::
  T_Point_cloud_dimensionality_analysis( FT radius, const Matrix& General_point_cloud_coordinates ,  Euclidianconverter Pointcloud_converter, FT eigen_threshold)
  {
    unsigned Points_number=General_point_cloud_coordinates.rows();
    m_pca_outputs.reserve(Points_number);
    m_eigen_threshold = eigen_threshold;
    m_radius_threshold = radius;
    Distance_functor<Matrix> dist;
    ANN query(dist);
    m_query=query;
    for(unsigned i=0;i<General_point_cloud_coordinates.rows();i++)
    {
        m_query.add_new_point(General_point_cloud_coordinates.row(i));
    }
    Matrix Euclidian_cloud=Pointcloud_converter(General_point_cloud_coordinates);
    Matrix Local_cloud;
    for(unsigned i=0;i<Euclidian_cloud.rows();i++)
    {
      Local_cloud=get_local_point_cloud(Euclidian_cloud.row(i),radius);
      m_pca_outputs[i] = m_pca(Local_cloud);
    }

  }

  template<class Eigen_coordinates_Matrix_type>
  const
  typename T_Point_cloud_dimensionality_analysis<Eigen_coordinates_Matrix_type>::Matrix&
  T_Point_cloud_dimensionality_analysis<Eigen_coordinates_Matrix_type>::get_local_point_cloud(const Point& center_point, const double& radius)
  {
      unsigned Point_dimension=center_point.size();
      std::vector<Point> local_cloud;
      m_query.set_query_type(ANN::ANN_BY_RANGE);
      m_query.set_range(m_radius_threshold);
      m_query(center_point,true,std::back_inserter(local_cloud));
      unsigned Number_of_points=local_cloud.size();
      Matrix local_matrix_coordinates(Number_of_points,Point_dimension);
      for(unsigned i=0; i<local_cloud.size();i++)
          local_matrix_coordinates.row(i)=local_cloud[i];
      return local_matrix_coordinates;
  }
  template<class Eigen_coordinates_Matrix_type>
  void
  T_Point_cloud_dimensionality_analysis<Eigen_coordinates_Matrix_type>::update_local_point_cloud(const double& radius,const std::vector<std::pair<unsigned,FT>>& Distance_index_pairs,Matrix& Local_cloud,const Matrix& General_point_cloud)
  {

  }

  template<class Eigen_coordinates_Matrix_type>
  const
  typename T_Principal_components_analysis<Eigen_coordinates_Matrix_type>::PCA_output&
  T_Principal_components_analysis<Eigen_coordinates_Matrix_type>::  operator()(const Matrix& Point_cloud_Coordinates)const
  {
    unsigned dimension=Point_cloud_Coordinates.rows();
    PCA_output pca_output(dimension,Point_cloud_Coordinates.cols());
    set_com(Point_cloud_Coordinates,pca_output);
    Matrix X = this->compute_centered_matrix(Point_cloud_Coordinates, pca_output.get_com());
    Matrix C(dimension, dimension);
    C = X * X.transpose();
    EigenSolver es(C);
    pca_output.set_eigenvalues(es.eigenvalues().real());
    pca_output.set_eigenvectors(es.eigenvectors().real());
    return pca_output;
  }
  template<class Eigen_coordinates_Matrix_type>
  void
  T_Principal_components_analysis<Eigen_coordinates_Matrix_type>::set_com(const Matrix& Point_cloud_Coordinates,PCA_output& pca_output)const
  {
    Point com(1,Point_cloud_Coordinates.cols());
    for(unsigned i=0;i<com.size();i++)
    com(0,i)=Point_cloud_Coordinates.col(i).sum();
    pca_output.set_com(com);
  }

  template<class Eigen_coordinates_Matrix_type>
  const typename T_Principal_components_analysis<Eigen_coordinates_Matrix_type>::Matrix &T_Principal_components_analysis<Eigen_coordinates_Matrix_type>::compute_centered_matrix(const Matrix& Point_cloud_Coordinates, const Point& centroid) const
  {
    //CGAL::NT_converter<K::FT, FT> converter;
    Matrix X(Point_cloud_Coordinates.rows(), Point_cloud_Coordinates.cols());
    //typename PointContainer::const_iterator it_x = x.begin();
    for(unsigned i=0;i<Point_cloud_Coordinates.rows();i++)
    X.row(i)=Point_cloud_Coordinates.row(i)- centroid;
    return X;
  }
  template <class Eigen_coordinates_Matrix_type>
  void
  T_PCA_output<Eigen_coordinates_Matrix_type>::set_com(const Point& center)
  {
      this->m_com=center;
  }
  template <class Eigen_coordinates_Matrix_type>
  void
  T_PCA_output<Eigen_coordinates_Matrix_type>::set_eigenvalues(const Matrix& eigenvalues)
  {
      this->m_eigenvalues=eigenvalues;
  }
  template <class Eigen_coordinates_Matrix_type>
  void
  T_PCA_output<Eigen_coordinates_Matrix_type>::set_eigenvectors(const Matrix& eigenvectors)
  {
      this->m_eigenvectors=eigenvectors;
  }
  template<class Eigen_coordinates_Matrix_type>
  void
  T_Point_cloud_dimensionality_analysis<Eigen_coordinates_Matrix_type>::produce_txt_archives(const std::string& output_folder, const std::string& Base_name)
  {
    std::ofstream single_pca_output_file;
    for(unsigned i=0;i<m_pca_outputs.size();i++)
    {
        std::string filename=output_folder+Base_name+"_"+std::to_string(i)+".txt";
        single_pca_output_file.open(filename);
        m_pca_outputs[i].produce_txt_file(single_pca_output_file);
        single_pca_output_file.close();
        single_pca_output_file.clear();
    }

  }
/*
  template<class Eigen_coordinates_Matrix_type>
  std::vector<unsigned>
  T_Point_cloud_dimensionality_analysis<Eigen_coordinates_Matrix_type>::get_effective_local_dimensions()
  {
      std::vector<unsigned> local_dimensions;
      for(typename std::vector<PCA_output>::iterator begin=m_pca_outputs.begin();begin!=m_pca_outputs.end();begin++)
      {
          local_dimensions.push_back((*begin).get_effective_dimension(m_eigen_threshold);
      }
      return local_dimensions;
  }
  */
  template <class Eigen_coordinates_Matrix_type>
  void
  T_PCA_output<Eigen_coordinates_Matrix_type>::produce_txt_file(std::ofstream& outputfile)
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
  template <class Eigen_coordinates_Matrix_type>
  unsigned
  T_PCA_output<Eigen_coordinates_Matrix_type>::get_effective_dimension(const FT& eigen_threshold)
  {
    unsigned d=0;
    for(unsigned i=0;i<m_eigenvalues.size();i++)
    {
        if(m_eigenvalues[i]>eigen_threshold)
        {
            d+=1;
        }
    }
    return d;
  }
  template <class Eigen_coordinates_Matrix_type>
  std::vector<Eigen_coordinates_Matrix_type>
  T_PCA_output<Eigen_coordinates_Matrix_type>::get_effective_reference_frame(const FT& eigen_threshold)
  {
    std::vector<Matrix> Reference_frame;
    for(unsigned i=0;i<m_eigenvectors.rows();i++)
    {
        if(m_eigenvalues[i]>eigen_threshold)
        {
            Reference_frame.push_back(m_eigenvectors.row(i));
        }
    }
    return Reference_frame;
  }
  }
}
#endif
