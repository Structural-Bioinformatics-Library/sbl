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
   \file Local_Dimensionality_analysis.hpp
   \brief Computes Dimensionnality analysis of point cloud.
   \author Timothee O'Donnell and Fréderic Cazals
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b> :

   \li  SBL/GT/Trigonometric_interval_kernel.hpp

   <b>External Dependency list</b> :

   \li EIGEN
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
#ifndef _MATH_H_
#define _MATH_H_
#include<math.h>
#endif
#ifndef _SBL_GT_ANN_METRIC_SPACE_PROXIMITY_TREE_HPP_
#define _SBL_GT_ANN_METRIC_SPACE_PROXIMITY_TREE_HPP_
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#endif
#ifndef _SBL_GT_ANN_META_HPP_
#define _SBL_GT_ANN_META_HPP_
#include <SBL/GT/ANN_meta.hpp>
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

#ifndef _ANN_METRIC_SPACE_LAESA_HPP_
#define _ANN_METRIC_SPACE_LAESA_HPP_
#include <SBL/GT/ANN_metric_space_LAESA.hpp>
#endif



namespace SBL
{

  namespace CSB
  {

  //List of classes


// PCA output, bound the Eigen types for efficiency purposes
template <class Eigen_matrix_type> class T_PCA_output{

  //friend class Eigen_matrix_type<Eigen_matrix_type>;
public:
  typedef T_PCA_output<Eigen_matrix_type> self;
  typedef typename Eigen_matrix_type::Scalar     FT;
  
  typedef Eigen_matrix_type             Point;
  typedef Eigen_matrix_type             Vectors;
  typedef Eigen_matrix_type             Values;
  typedef Eigen_matrix_type             Matrix;
  

//output of the PCA
protected:
  //center of mass
  Point m_com;
  Vectors m_eigenvectors;
  Values m_eigenvalues;
  
public:
  //T_PCA_output() {}
  T_PCA_output(unsigned points_number,unsigned dim) {
    m_com.resize(1,dim);
    m_eigenvectors.resize(points_number,dim);
    m_eigenvalues.resize(points_number,1);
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
template <class Eigen_matrix_type> class Distance_functor{
public:

      typedef typename Eigen_matrix_type::Scalar    FT;
      typedef Eigen_matrix_type Point;


 FT operator()(const Point& p, const Point& q)const  {return (p-q).norm(); ;}
};

// defined and then implemented
    template <class Eigen_matrix_type> class T_Principal_components_analysis;
  /**
     \sbl_add_package_main_class{Molecular_coordinates, T_Principal_components_analysis,
     Computes the Principal component analysis of given point cloud.,

     \details Computes the principal componnent annalysis of a given point cloud.

     \tparam Eigen_matrix_type for efficient PCA and to store point cloud coordinates.
     }
  */
    template <class Eigen_matrix_type,class Dimensonal_reduction_method> class T_Point_cloud_dimensionality_analysis;
  /**
     \sbl_add_package_main_class{Molecular_coordinates, T_Point_cloud_dimensionality_analysis,
     Computes the Principal component analysis for all local clouds defined by a radius around all points in a general cloud.,

     \details Computes the Principal component analysis for all local clouds defined by a radius around all points in a general.

     \tparam Eigen_matrix_type for efficient Dimensionnal reduction and to store point cloud coordinates.

     \tparam Dimensionnal reduction method.
     }
  */
    template <class Eigen_matrix_type,class Dimensonal_reduction_method> class T_Point_cloud_iterative_dimensionality_analysis;
  /**
     \sbl_add_package_main_class{Molecular_coordinates, T_Point_cloud_iterative_dimensionality_analysis,
     Computes the Average dimension as a function of radius defining local clouds around all points in a general point cloud.,

     \details Computes the Average dimension as a function of radius defining local clouds around all points in a general point cloud.

     \tparam Eigen_matrix_type for efficient Dimensionnal reduction and to store point cloud coordinates.

     \tparam Dimensionnal reduction method.
     }
  */

// One PCA
//i===============================================================================
  //template <class Eigen_matrix_type>
template <class Eigen_matrix_type> class T_Principal_components_analysis{
public:
    typedef T_Principal_components_analysis<Eigen_matrix_type> self;
    typedef Eigen_matrix_type                                           Matrix;
    typedef typename T_PCA_output<Matrix>::FT                 FT;
    typedef typename T_PCA_output<Matrix>::Point              Point;
    typedef typename T_PCA_output<Matrix>::Vectors            Vectors;
    typedef typename T_PCA_output<Matrix>::Values             Values;
    typedef Eigen::EigenSolver<Matrix> EigenSolver;
    typedef  T_PCA_output<Matrix> PCA_output;
    typedef  T_PCA_output<Matrix> output;
public:

    void operator()(const Matrix& Point_cloud_Coordinates,PCA_output& output)const;

private:
    

    void compute_centered_matrix(const Matrix& Point_cloud_Coordinates, const Point& centroid, Matrix& centered_matrix)const;
    
    void set_com(const Matrix& Coordinates, PCA_output &pca_output) const;

};
// One PCA for each point in a Point Cloud for n steps between maximum and minimum radius
template <class Eigen_matrix_type,class Dimensonal_reduction_method>
class T_Point_cloud_iterative_dimensionality_analysis{
public:
    typedef T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method> self;
    typedef Eigen_matrix_type                                           Matrix;
    typedef typename Dimensonal_reduction_method::FT                 FT;
    typedef typename Dimensonal_reduction_method::Point              Point;
    typedef typename Dimensonal_reduction_method::Vectors            Vectors;
    typedef typename Dimensonal_reduction_method::Values             Values;
    typedef T_Principal_components_analysis<Matrix>           Principal_components_analysis;
    typedef typename Principal_components_analysis::PCA_output PCA_output;
    typedef typename std::vector<std::pair<FT,FT>> Distance_dimention_pairs;

protected:
    Distance_dimention_pairs m_radius_dimenstions_pairs;//output for the average number of dimensions depending on the radius for given eigenthreshold
    Principal_components_analysis m_Dim_reduction; //pca functor
    FT m_max_radius;
    FT m_min_radius;
    FT m_number_of_steps;
    FT m_eigen_threshold;
    std::vector<std::pair<unsigned,FT>> m_Distance_index_pairs; // used to sort distances between points

public:
    // this constructor will compute the average dimension of pcas performed on subpointclouds around points depending on radius
    template<class Euclidianconverter>
    T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates, Euclidianconverter Pointcloud_converter,FT eigen_threshold ,FT dmin, FT number_of_steps, FT dmax);
    // Returns the output data member storing the average effective dimension depending on radius as a vector of pairs
    const Distance_dimention_pairs& get_distance_dimention_pairs()const{return m_radius_dimenstions_pairs;}

private:
    void update_local_point_cloud(Matrix& Local_cloud,const Matrix& General_point_cloud);
    friend class boost::serialization::access;
    //output boost xml serialisation
    template<class Archive>
    void serialize(Archive & ar, const unsigned int version)
    {
        for(unsigned i=0;i<m_radius_dimenstions_pairs.size();i++)
            ar & m_radius_dimenstions_pairs[i];
    }
};

// One PCA for each point in a Point Cloud
//i===============================================================================
template <class Eigen_matrix_type,class Dimensonal_reduction_method>
class T_Point_cloud_dimensionality_analysis{
public:
    typedef T_Point_cloud_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method> self;
    typedef Eigen_matrix_type                                           Matrix;
    typedef typename Dimensonal_reduction_method::FT                 FT;
    typedef typename Dimensonal_reduction_method::Point              Point;
    typedef typename Dimensonal_reduction_method::Vectors            Vectors;
    typedef typename Dimensonal_reduction_method::Values             Values;
    typedef Dimensonal_reduction_method          Dim_reduction;
    typedef typename Dim_reduction::Dim_reduction_output Dim_reduction_output;
    typedef typename SBL::GT::T_ANN_metric_space_LAESA<Distance_functor<Matrix>> ANN;
    //typedef typename SBL::GT::T_ANN_metric_space_proximity_tree<Distance_functor<Matrix>> ANN_proximity_tree;
    //typedef typename SBL::GT::T_ANN_meta<ANN_proximity_tree>              ANN;
    typedef typename std::vector<std::pair<FT,FT>> Distance_dimention_pairs;
  
protected:
  Dim_reduction m_Dim_reduction; //Dimentionnal reduction functor
  FT m_radius_threshold;
  FT m_eigen_threshold;
  ANN m_nn_query_algo; // DS used for NN queries
  
  std::vector<Dim_reduction_output> m_Dim_reduction_outputs; // output

public:
    //
    const std::vector<Dim_reduction_output>& get_outputs() const {return m_Dim_reduction_outputs;}
    void output_archive(std::string output_folder);
    //This constructor will store the pca outputs from pcas performed on all subpointclouds defined by given radius around each point
    T_Point_cloud_dimensionality_analysis(FT radius, const Matrix& General_point_cloud_coordinates, FT eigen_threshold=0);

    //This constructor will convert the point cloud to angular space and store the pca outputs from pcas performed on all subpointclouds defined by given radius around each point
    template<class Euclidianconverter>
    T_Point_cloud_dimensionality_analysis( FT radius, const Matrix& General_point_cloud_coordinates ,  Euclidianconverter Pointcloud_converter, FT eigen_threshold=0);

  



    void produce_txt_archives(const std::string& output_folder,const std::string& Base_name);

private:
    //get local points inside a sphere of given radius around a point
    const Matrix& get_local_point_cloud(const Point& center_point);
    friend class boost::serialization::access;
    //output boost xml serialisation
    template<class Archive>
    void serialize(Archive & ar, const unsigned int version)
    {
        for(unsigned i=0;i<m_Dim_reduction_outputs.size();i++)
            ar & m_Dim_reduction_outputs[i];
    }
    // sort a vector of pairs index distance according to distance

}; // T_Point_cloud_dimensionality_analysis

template<class FT>
bool compare(const std::pair<unsigned,FT> &a,const std::pair<unsigned,FT> &b){
    return a.second<b.second;
}

// The algo runs through 4 steps,
//step 1: Convert to Euclidian space
//for each point:
    // Step 3: sort distances to the reference/processed point by increasing value
    // Step 4: for the specified distance thresholds, perform local pca and store the estimated dimensions
// Step 3: compute the average over all points estimated dimension for each  radius value
  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  template <class Euclidianconverter>
  T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
  T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates, Euclidianconverter Pointcloud_converter,FT eigen_threshold ,FT dmin, FT number_of_steps, FT dmax)
  {

    unsigned Points_number = General_point_cloud_coordinates.rows();
    unsigned dimension = General_point_cloud_coordinates.cols()*2;
    m_radius_dimenstions_pairs.resize(number_of_steps);
    m_eigen_threshold = eigen_threshold;
    m_max_radius=dmax;
    m_min_radius=dmin;
    m_number_of_steps=number_of_steps;
    m_Distance_index_pairs.resize(Points_number);
    Matrix Local_cloud(Points_number,dimension);
    FT stepsize = (m_max_radius-m_min_radius)/m_number_of_steps;
    Matrix Euclidian_cloud(Points_number,dimension);
    Pointcloud_converter(General_point_cloud_coordinates,Euclidian_cloud);
    Distance_functor<Eigen_matrix_type> dist;
    unsigned cloudsize;
    //for all points
    for(unsigned i=0;i<Euclidian_cloud.rows()-1;i++)
    {
        // for all pair of points
        for(unsigned j=0;j<Euclidian_cloud.rows();j++)
        {
                //store j and distance ij in vector
                m_Distance_index_pairs[j]=std::make_pair(j,dist(Euclidian_cloud.row(i),Euclidian_cloud.row(j)));
        }
        for(unsigned k=0;k<m_Distance_index_pairs.size();k++)
        //sort indices distances vector according to distance
        std::sort(m_Distance_index_pairs.begin(),m_Distance_index_pairs.end(),compare<FT>);
        update_local_point_cloud(Local_cloud,Euclidian_cloud);
        //for all radius step
        cloudsize=0;
        for(unsigned j=0;j<m_number_of_steps;j++)
        {
            //perform pca on local point cloud
            while ((j+1)*stepsize>m_Distance_index_pairs[cloudsize].second && cloudsize<Points_number) {
                cloudsize++;
            }
            PCA_output pca_output(cloudsize,dimension);
            m_Dim_reduction(Local_cloud.block(0,0,cloudsize,dimension),pca_output);
            m_radius_dimenstions_pairs[j].second+=pca_output.get_effective_dimension(m_eigen_threshold);
        }

        //m_Distance_index_pairs.clear();
    }
    for(unsigned i=0;i<m_number_of_steps;i++)
    {
        m_radius_dimenstions_pairs[i].first=stepsize*(i+1);
        m_radius_dimenstions_pairs[i].second/=m_number_of_steps;
    }

  }
  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  void
  T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::update_local_point_cloud(Matrix& Local_cloud, const Matrix& General_point_cloud)
  {
      for(unsigned i=0;i<m_Distance_index_pairs.size();i++)
          Local_cloud.row(i)= General_point_cloud.row(m_Distance_index_pairs[i].first);
  }
//
  template <class Eigen_matrix_type,class Dimensonal_reduction_method>
  T_Point_cloud_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
  T_Point_cloud_dimensionality_analysis(FT radius, const Matrix& General_point_cloud_coordinates, FT eigen_threshold)
  {
    unsigned Points_number=General_point_cloud_coordinates.rows();
    m_Dim_reduction_outputs.reserve(Points_number);
    m_eigen_threshold = eigen_threshold;
    m_radius_threshold = radius;
    Distance_functor<Eigen_matrix_type> dist;
    m_nn_query_algo(dist);
    for(unsigned i=0;i<General_point_cloud_coordinates.rows();i++)
    {
        m_nn_query_algo.add_new_point(General_point_cloud_coordinates.row(i));
    }
    Matrix Local_cloud;
    for(unsigned i=0;i<General_point_cloud_coordinates.rows();i++)
    {
        Local_cloud=get_local_point_cloud(General_point_cloud_coordinates.col(i));
        Dim_reduction_output dim_reduction_output(Points_number,General_point_cloud_coordinates.cols());
        m_Dim_reduction(Local_cloud,dim_reduction_output);
        m_Dim_reduction_outputs[i]=dim_reduction_output;
    }
  }

  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  template <class Euclidianconverter>
  T_Point_cloud_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
  T_Point_cloud_dimensionality_analysis( FT radius, const Matrix& General_point_cloud_coordinates ,  Euclidianconverter Pointcloud_converter, FT eigen_threshold)
  {
    unsigned Points_number=General_point_cloud_coordinates.rows();
    m_Dim_reduction_outputs.reserve(Points_number);
    m_eigen_threshold = eigen_threshold;
    m_radius_threshold = radius;
    Distance_functor<Matrix> dist;
    ANN query(dist);
    m_nn_query_algo=query;
    for(unsigned i=0;i<General_point_cloud_coordinates.rows();i++)
    {
        m_nn_query_algo.add_new_point(General_point_cloud_coordinates.row(i));
    }
    Matrix Euclidian_cloud=Pointcloud_converter(General_point_cloud_coordinates);
    Matrix Local_cloud;
    for(unsigned i=0;i<Euclidian_cloud.rows();i++)
    {
      Local_cloud=get_local_point_cloud(Euclidian_cloud.row(i));
      Dim_reduction_output dim_reduction_output(Points_number,Euclidian_cloud.cols());
      m_Dim_reduction(Local_cloud,dim_reduction_output);
      m_Dim_reduction_outputs[i] = dim_reduction_output;
    }

  }
  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  void
  T_Point_cloud_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::produce_txt_archives(const std::string& output_folder, const std::string& Base_name)
  {
    std::ofstream single_pca_output_file;
    for(unsigned i=0;i<m_Dim_reduction_outputs.size();i++)
    {
        std::string filename=output_folder+Base_name+"_"+std::to_string(i)+".txt";
        single_pca_output_file.open(filename);
        m_Dim_reduction_outputs[i].produce_txt_file(single_pca_output_file);
        single_pca_output_file.close();
        single_pca_output_file.clear();
    }

  }

// Find neighbors of center_point within distance m_radius_threshold
  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  const
  typename T_Point_cloud_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::Matrix&
  T_Point_cloud_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::get_local_point_cloud(const Point& center_point)
  {
      unsigned Point_dimension=center_point.size();
      std::vector<Point> local_cloud;
      m_nn_query_algo.set_query_type(ANN::ANN_BY_RANGE);
      m_nn_query_algo.set_range(m_radius_threshold);
      m_nn_query_algo(center_point,true,std::back_inserter(local_cloud));
      
      unsigned num_neighbors = local_cloud.size();
      Matrix local_matrix_coordinates(num_neighbors, Point_dimension);
      for(unsigned i=0; i<local_cloud.size();i++)
          local_matrix_coordinates.row(i)=local_cloud[i];
      return local_matrix_coordinates;
  }



  template<class Eigen_matrix_type>
  void
  T_Principal_components_analysis<Eigen_matrix_type>::  operator()(const Matrix& Point_cloud_Coordinates, PCA_output& pca_output)const
  {
    unsigned dimension=Point_cloud_Coordinates.rows();
    set_com(Point_cloud_Coordinates,pca_output);
    Matrix X(Point_cloud_Coordinates.rows(), Point_cloud_Coordinates.cols());
    this->compute_centered_matrix(Point_cloud_Coordinates, pca_output.get_com(),X);
    Matrix C(dimension, dimension);
    C = X * X.transpose();
    EigenSolver es(C);
    pca_output.set_eigenvalues(es.eigenvalues().real());
    pca_output.set_eigenvectors(es.eigenvectors().real());
  }

  template<class Eigen_matrix_type>
  void
  T_Principal_components_analysis<Eigen_matrix_type>::set_com(const Matrix& Point_cloud_Coordinates,PCA_output& pca_output)const
  {
    Point com(1,Point_cloud_Coordinates.cols());
    for(unsigned i=0;i<com.size();i++)
    com(0,i)=Point_cloud_Coordinates.col(i).sum();
    pca_output.set_com(com);
  }

  template<class Eigen_matrix_type>
  void
  T_Principal_components_analysis<Eigen_matrix_type>::compute_centered_matrix(const Matrix& Point_cloud_Coordinates, const Point& centroid, Matrix& centered_matrix) const
  {
    //CGAL::NT_converter<K::FT, FT> converter;
    //typename PointContainer::const_iterator it_x = x.begin();
    for(unsigned i=0;i<Point_cloud_Coordinates.rows();i++)
    centered_matrix.row(i)=Point_cloud_Coordinates.row(i)- centroid;
  }
  template <class Eigen_matrix_type>
  void
  T_PCA_output<Eigen_matrix_type>::set_com(const Point& center)
  {
      this->m_com=center;
  }
  template <class Eigen_matrix_type>
  void
  T_PCA_output<Eigen_matrix_type>::set_eigenvalues(const Matrix& eigenvalues)
  {
      this->m_eigenvalues=eigenvalues;
  }
  template <class Eigen_matrix_type>
  void
  T_PCA_output<Eigen_matrix_type>::set_eigenvectors(const Matrix& eigenvectors)
  {
      this->m_eigenvectors=eigenvectors;
  }
  template <class Eigen_matrix_type>
  void
  T_PCA_output<Eigen_matrix_type>::produce_txt_file(std::ofstream& outputfile)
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
  template <class Eigen_matrix_type>
  unsigned
  T_PCA_output<Eigen_matrix_type>::get_effective_dimension(const FT& eigen_threshold)
  {
    unsigned d=0;
    for(unsigned i=0;i<m_eigenvalues.size();i++)
    {
        if(m_eigenvalues(i)>eigen_threshold)
        {
            d+=1;
        }
    }
    return d;
  }
  template <class Eigen_matrix_type>
  std::vector<Eigen_matrix_type>
  T_PCA_output<Eigen_matrix_type>::get_effective_reference_frame(const FT& eigen_threshold)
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
