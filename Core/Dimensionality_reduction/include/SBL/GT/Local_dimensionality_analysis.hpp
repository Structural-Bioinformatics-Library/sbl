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

#ifndef _SBL_GT_DIMEFTION_DETECTION_HPP_
#define _SBL_GT_DIMEFTION_DETECTION_HPP_
/**
   \file Local_dimensionality_analysis.hpp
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

#ifndef _BOOST_PROGRESS_HPP
#define _BOOST_PROGRESS_HPP
#include <boost/progress.hpp>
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

  namespace GT
  {

  //List of classes
  template<typename Value_t, typename Container_t>
  class index_iterator : public std::iterator<std::random_access_iterator_tag, Value_t>
  {
  protected:
     Container_t* container_;
     int          index_;

  public:
     index_iterator() : container_(0), index_(0) { }
     index_iterator(Container_t& container, int index) : container_(&container), index_(index) { }

     bool operator==(const index_iterator& other) { return container_ == other.container_ && index_ == other.index_; }
     bool operator!=(const index_iterator& other) { return !(*this == other); }

     Value_t&       operator*()       { return (*container_)(index_); }
     Value_t const& operator*() const { return (*container_)(index_); }

     Value_t*       operator->()       { return &((*container_)(index_)); }
     Value_t const* operator->() const { return &((*container_)(index_)); }

     index_iterator& operator++() { ++index_; return *this;}
     index_iterator operator++(int) { index_iterator prev(*this); operator++(); return prev;}

     index_iterator& operator--() { --index_; return *this;}
     index_iterator operator--(int) { index_iterator prev(*this); operator--(); return prev;}

     friend index_iterator operator+(const index_iterator& a, int b) { index_iterator ret(a); ret += b; return ret; }
     friend index_iterator operator-(const index_iterator& a, int b) { index_iterator ret(a); ret -= b; return ret; }
     friend index_iterator operator+(int a, const index_iterator& b) { index_iterator ret(b); ret += a; return ret; }
     friend index_iterator operator-(int a, const index_iterator& b) { index_iterator ret(b); ret -= a; return ret; }

     int operator-(const index_iterator& other) const { return index_ - other.index_; }

     bool operator< (const index_iterator& other) { return container_ == other.container_ && index_ <  other.index_; }
     bool operator<=(const index_iterator& other) { return container_ == other.container_ && index_ <= other.index_; }
     bool operator> (const index_iterator& other) { return container_ == other.container_ && index_ >  other.index_; }
     bool operator>=(const index_iterator& other) { return container_ == other.container_ && index_ >= other.index_; }

     index_iterator& operator+=(int b) { index_ += b; }
     index_iterator& operator-=(int b) { index_ -= b; }

     Value_t&       operator[](int i)       { return (*container_)(i); }
     Value_t const& operator[](int i) const { return (*container_)(i); }
  };
  template<typename Value_t, typename Container_t>
  inline index_iterator<Value_t, Container_t> index_begin(Container_t& container)
  {
     return index_iterator<Value_t, Container_t>(container, 0);
  }
  template<typename Value_t, typename Container_t>
  inline index_iterator<Value_t, Container_t> index_end(Container_t& container)
  {
     return index_iterator<Value_t, Container_t>(container, container.size());
  }
  template<typename Value_t, typename Container_t>
  inline index_iterator<const Value_t, const Container_t> index_begin(const Container_t& container)
  {
     return index_iterator<const Value_t, const Container_t>(container, 0);
  }
  template<typename Value_t, typename Container_t>
  inline index_iterator<const Value_t, const Container_t> index_end(const Container_t& container)
  {
     return index_iterator<const Value_t, const Container_t>(container, container.size());
  }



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
  void get_effective_dimension_debug(const FT& eigen_threshold);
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


 FT operator()(const Point& p, const Point& q)const  {
     Point Euclidiancenterdiff(p.rows(),p.cols());
     Euclidiancenterdiff=p-q;
     for(unsigned j=0;j<p.cols();j++){
         if(Euclidiancenterdiff(0,j)>CGAL_PI)
             Euclidiancenterdiff(0,j)+=-2*CGAL_PI;
         else if(Euclidiancenterdiff(0,j)<-CGAL_PI)
             Euclidiancenterdiff(0,j)+=2*CGAL_PI;
     }
     return Euclidiancenterdiff.norm();
 }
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
    typedef typename SBL::GT::T_ANN_metric_space_LAESA<Distance_functor<Matrix>> ANN;
    //typedef typename SBL::GT::T_ANN_metric_space_proximity_tree<Distance_functor<Matrix>> ANN_proximity_tree;
    //typedef typename SBL::GT::T_ANN_meta<ANN_proximity_tree>              ANN;
    typedef typename std::vector<std::pair<FT,FT>> Distance_dimention_pairs;
    typedef typename std::vector<std::tuple<FT,FT,FT,FT>> Eigen_and_radius_dependant_average_dim_and_var;

protected:
    Distance_dimention_pairs m_radius_dimenstions_pairs;//output for the average number of dimensions depending on the radius for given eigenthreshold
    Eigen_and_radius_dependant_average_dim_and_var m_radius_eigen_var_dimenstions;
    Principal_components_analysis m_Dim_reduction; //pca functor
    FT m_max_radius;
    FT m_min_radius;
    FT m_number_of_steps;
    FT m_eigen_threshold;
    ANN m_nn_query_algo;
    std::vector<std::pair<unsigned,FT>> m_Distance_index_pairs; // used to sort distances between points

public:
    // this constructor will compute the average dimension of pcas performed on subpointclouds around points depending on radius
    template<class Euclidianconverter>
    T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates, Euclidianconverter Pointcloud_converter,FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax);
    T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates, FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax,std::ofstream& output);
    T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates,FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax);
    template<class Euclidianconverter>
    T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates, Euclidianconverter Pointcloud_converter,FT eigen_threshold ,FT dmin, FT number_of_steps, FT dmax);
    T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates,FT eigen_threshold ,FT dmin, FT number_of_steps, FT dmax);
    // Returns the output data member storing the average effective dimension depending on radius as a vector of pairs
    const Distance_dimention_pairs& get_distance_dimention_pairs()const{return m_radius_dimenstions_pairs;}
    const Eigen_and_radius_dependant_average_dim_and_var& get_distance_dimention_var_eigen_tuple()const{return m_radius_eigen_var_dimenstions;}

private:
    void launch_point_cloud_iterative_dimensionality_analysis(const Matrix& Point_cloud,FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax);
    void launch_point_cloud_iterative_dimensionality_analysis(const Matrix& Point_cloud,FT eigen_threshold ,FT dmin, FT number_of_steps, FT dmax);
    void launch_point_cloud_iterative_dimensionality_analysis(const Matrix& Point_cloud,FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax,std::ofstream& output);
    void update_local_point_cloud(Matrix& Local_cloud,const std::vector<Point>& Local_cloud_vector);
    void get_local_point_cloud(const Point& center_point,std::vector<Point>& local_cloud);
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

template<class Eigen_matrix_type,class Dimensonal_reduction_method>
template <class Euclidianconverter>
T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates, Euclidianconverter Pointcloud_converter,FT eigen_threshold ,FT dmin, FT number_of_steps, FT dmax)
{

  unsigned Points_number = General_point_cloud_coordinates.rows();
  unsigned dimension = General_point_cloud_coordinates.cols()*2;
  Matrix Euclidian_cloud(Points_number,dimension);
  Pointcloud_converter(General_point_cloud_coordinates,Euclidian_cloud);
  launch_point_cloud_iterative_dimensionality_analysis(Euclidian_cloud,eigen_threshold ,dmin,number_of_steps,dmax);
}
template<class Eigen_matrix_type,class Dimensonal_reduction_method>
template <class Euclidianconverter>
T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates, Euclidianconverter Pointcloud_converter,FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax)
{
  unsigned Points_number = General_point_cloud_coordinates.rows();
  unsigned dimension = General_point_cloud_coordinates.cols()*2;
  Matrix Euclidian_cloud(Points_number,dimension);
  Pointcloud_converter(General_point_cloud_coordinates,Euclidian_cloud);
  launch_point_cloud_iterative_dimensionality_analysis(Euclidian_cloud ,dmin,number_of_steps_radius,dmax, eigenmin, number_of_steps_eigen, eigenmax);
}
template<class Eigen_matrix_type,class Dimensonal_reduction_method>
T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates,FT eigen_threshold ,FT dmin, FT number_of_steps, FT dmax)
{

  launch_point_cloud_iterative_dimensionality_analysis(General_point_cloud_coordinates,eigen_threshold ,dmin,number_of_steps,dmax);
}
template<class Eigen_matrix_type,class Dimensonal_reduction_method>
T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates,FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax)
{

  launch_point_cloud_iterative_dimensionality_analysis(General_point_cloud_coordinates,dmin,number_of_steps_radius,dmax, eigenmin, number_of_steps_eigen, eigenmax);
}
template<class Eigen_matrix_type,class Dimensonal_reduction_method>
T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
T_Point_cloud_iterative_dimensionality_analysis(const Matrix& General_point_cloud_coordinates,FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax,std::ofstream& output)
{

  launch_point_cloud_iterative_dimensionality_analysis(General_point_cloud_coordinates,dmin,number_of_steps_radius,dmax, eigenmin, number_of_steps_eigen, eigenmax,output);
}
// The algo runs through 4 steps,
//for each point:
    // Step 1: sort distances to the reference/processed point by increasing value
    // Step 2: for the specified distance thresholds, perform local pca and store the estimated dimensions
// Step 3: compute the average over all points estimated dimension for each  radius value
  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  void
  T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
  launch_point_cloud_iterative_dimensionality_analysis(const Matrix& Point_cloud,FT eigen_threshold ,FT dmin, FT number_of_steps, FT dmax)
  {

    unsigned Points_number = Point_cloud.rows();
    unsigned dimension = Point_cloud.cols();
    m_radius_dimenstions_pairs.resize(number_of_steps);
    m_eigen_threshold = eigen_threshold;
    m_max_radius=dmax;
    m_min_radius=dmin;
    m_number_of_steps=number_of_steps;
    m_Distance_index_pairs.reserve(Points_number);
    Matrix Local_cloud(Points_number,dimension);
    FT stepsize = (m_max_radius-m_min_radius)/m_number_of_steps;
    Distance_functor<Point> dist;
    ANN query(dist);
    m_nn_query_algo=query;
    std::vector<Point> local_cloud_vector;
    local_cloud_vector.reserve(Points_number);
    for(unsigned i=0;i<Point_cloud.rows();i++)
    {
        m_nn_query_algo.add_new_point(Point_cloud.row(i));
    }
    unsigned cloudsize;
    //for all points
    for(unsigned i=0;i<Point_cloud.rows();i++)
    {

        get_local_point_cloud(Point_cloud.row(i),local_cloud_vector);
        m_Distance_index_pairs.resize(local_cloud_vector.size());
        //std::cout << local_cloud_vector.size() << std::endl;
        // for all pair of pointswithin max radius
        for(unsigned j=0;j<local_cloud_vector.size();j++)
        {
                //store j and distance ij in vector
                m_Distance_index_pairs[j]=std::make_pair(j,dist(Point_cloud.row(i),local_cloud_vector[j]));
        }
        //sort indices distances vector according to distance
        std::sort(m_Distance_index_pairs.begin(),m_Distance_index_pairs.end(),compare<FT>);
        update_local_point_cloud(Local_cloud,local_cloud_vector);
        //for all radius step
        cloudsize=0;
        for(unsigned j=0;j<m_number_of_steps;j++)
        {
            //perform pca on local point cloud
            while ((j+1)*stepsize+m_min_radius>m_Distance_index_pairs[cloudsize].second && cloudsize<local_cloud_vector.size()) {
                cloudsize++;
            }
            PCA_output pca_output(cloudsize,dimension);
            m_Dim_reduction(Local_cloud.block(0,0,cloudsize,dimension),pca_output);
            m_radius_dimenstions_pairs[j].second+=pca_output.get_effective_dimension(m_eigen_threshold);
        }
        m_Distance_index_pairs.clear();
        local_cloud_vector.clear();

        //m_Distance_index_pairs.clear();
    }
    for(unsigned i=0;i<m_number_of_steps;i++)
    {
        m_radius_dimenstions_pairs[i].first=stepsize*(i+1)+m_min_radius;
        m_radius_dimenstions_pairs[i].second/=Point_cloud.rows();
    }


  }
  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  void
  T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
  launch_point_cloud_iterative_dimensionality_analysis(const Matrix& Point_cloud,FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax)
  {

    unsigned Points_number = Point_cloud.rows();
    unsigned dimension = Point_cloud.cols();
    m_radius_eigen_var_dimenstions.resize(number_of_steps_radius*number_of_steps_eigen*Points_number);
    m_max_radius=dmax;
    m_min_radius=dmin;
    m_number_of_steps=number_of_steps_radius;
    m_Distance_index_pairs.reserve(Points_number);
    FT effective_dim_buffer;
    Matrix Local_cloud(Points_number,dimension);
    FT stepsize = (m_max_radius-m_min_radius)/m_number_of_steps;
    FT eigen_step_size = (eigenmax - eigenmin)/number_of_steps_eigen;
    Distance_functor<Point> dist;
    ANN query(dist);
    m_nn_query_algo=query;
    std::vector<Point> local_cloud_vector;
    local_cloud_vector.reserve(Points_number);
    for(unsigned i=0;i<Point_cloud.rows();i++)
    {
        m_nn_query_algo.add_new_point(Point_cloud.row(i));
    }
    unsigned cloudsize;
    //for all points

    boost::progress_display show_progress(Point_cloud.rows());
    for(unsigned i=0;i<Point_cloud.rows();i++)
    {

        get_local_point_cloud(Point_cloud.row(i),local_cloud_vector);
        m_Distance_index_pairs.resize(local_cloud_vector.size());
        //std::cout << local_cloud_vector.size() << std::endl;
        // for all pair of pointswithin max radius
        for(unsigned j=0;j<local_cloud_vector.size();j++)
        {
                //store j and distance ij in vector
                m_Distance_index_pairs[j]=std::make_pair(j,dist(Point_cloud.row(i),local_cloud_vector[j]));
        }
        //sort indices distances vector according to distance
        std::sort(m_Distance_index_pairs.begin(),m_Distance_index_pairs.end(),compare<FT>);
        update_local_point_cloud(Local_cloud,local_cloud_vector);
        //std::cout << local_cloud_vector.size()<<std::endl;
        //for all radius step
        cloudsize=0;
        /*if(i==0){
            for(unsigned j=0;j<m_number_of_steps;j++)
            {
                while ((j+1)*stepsize+m_min_radius>m_Distance_index_pairs[cloudsize].second && cloudsize<local_cloud_vector.size()) {
                    cloudsize++;
                }
                PCA_output pca_output(cloudsize,dimension);
                m_Dim_reduction(Local_cloud.block(0,0,cloudsize,dimension),pca_output);
                for(unsigned k=0;k<number_of_steps_eigen;k++){
                    effective_dim_buffer=pca_output.get_effective_dimension((k+1)*eigen_step_size+eigenmin);
                    std::get<1>(m_radius_eigen_var_dimenstions[j+k*m_number_of_steps])+=effective_dim_buffer;
                    std::cout<<effective_dim_buffer<<std::endl;
                    std::get<3>(m_radius_eigen_var_dimenstions[j+k*m_number_of_steps])=0;
                }
            }
        }*/
        //else{
            for(unsigned j=0;j<m_number_of_steps;j++)
            {
                //perform pca on local point cloud
                while ((j+1)*stepsize+m_min_radius>m_Distance_index_pairs[cloudsize].second && cloudsize<local_cloud_vector.size()) {
                    cloudsize++;
                }
                PCA_output pca_output(cloudsize,dimension);
                m_Dim_reduction(Local_cloud.block(0,0,cloudsize,dimension),pca_output);
                for(unsigned k=0;k<number_of_steps_eigen;k++){
                    effective_dim_buffer=pca_output.get_effective_dimension((k+1)*eigen_step_size+eigenmin);
                    std::get<0>(m_radius_eigen_var_dimenstions[i*m_number_of_steps*number_of_steps_eigen+j*number_of_steps_eigen+k])=(j+1)*stepsize+m_min_radius;
                    std::get<1>(m_radius_eigen_var_dimenstions[i*m_number_of_steps*number_of_steps_eigen+j*number_of_steps_eigen+k])=(k+1)*eigen_step_size+eigenmin;
                    std::get<2>(m_radius_eigen_var_dimenstions[i*m_number_of_steps*number_of_steps_eigen+j*number_of_steps_eigen+k])=effective_dim_buffer;
                    std::get<3>(m_radius_eigen_var_dimenstions[i*m_number_of_steps*number_of_steps_eigen+j*number_of_steps_eigen+k])=cloudsize;
                    if(cloudsize<effective_dim_buffer){
                        assert(false);
                        std::cout<< std::endl<< cloudsize << " " << effective_dim_buffer << std::endl<< std::endl<<pca_output.get_eigenvalues()<<std::endl<<pca_output.get_eigenvalues().sum()<<std::endl<<(k+1)*eigen_step_size+eigenmin<<std::endl<<"Threshold " <<pca_output.get_eigenvalues().sum()*0.95 <<std::endl;
                        pca_output.get_effective_dimension_debug((k+1)*eigen_step_size+eigenmin);
                    }
                    //std::get<3>(m_radius_eigen_var_dimenstions[i*Points_number+j+k*m_number_of_steps])+=std::pow(effective_dim_buffer-std::get<1>(m_radius_eigen_var_dimenstions[j+k*m_number_of_steps]),2)/((i+1)*(i));

                }
            }
        //}
        m_Distance_index_pairs.clear();
        local_cloud_vector.clear();
        ++show_progress;
    }/*
    for (unsigned k=0;k<Points_number;k++){
        for(unsigned i=0;i<m_number_of_steps;i++)
        {

            for(unsigned j=0;j<number_of_steps_eigen;j++)
            {
                    std::get<0>(m_radius_eigen_var_dimenstions[k*m_number_of_steps*number_of_steps_eigen+i*number_of_steps_eigen+j])=stepsize*(i+1)+m_min_radius;
                    std::get<2>(m_radius_eigen_var_dimenstions[k*m_number_of_steps*number_of_steps_eigen+i*number_of_steps_eigen+j])=eigenmin+eigen_step_size*(j+1);
                }
                std::get<0>(m_radius_eigen_var_dimenstions[i+j*m_number_of_steps])=stepsize*(i+1)+m_min_radius;
                //std::get<3>(m_radius_eigen_var_dimenstions[i+j*m_number_of_steps])/=Points_number;
                //std::get<1>(m_radius_eigen_var_dimenstions[i+j*m_number_of_steps])/=Points_number;
                std::get<2>(m_radius_eigen_var_dimenstions[i+j*m_number_of_steps])=eigenmin+eigen_step_size*(j+1);
        }
    }*/
    //std::cout << Point_cloud.rows() << std::endl;


  }

  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  void
  T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::
  launch_point_cloud_iterative_dimensionality_analysis(const Matrix& Point_cloud,FT dmin, FT number_of_steps_radius, FT dmax,FT eigenmin,FT number_of_steps_eigen,FT eigenmax,std::ofstream& output)
  {

    unsigned Points_number = Point_cloud.rows();
    unsigned dimension = Point_cloud.cols();
    m_max_radius=dmax;
    m_min_radius=dmin;
    m_number_of_steps=number_of_steps_radius;
    m_Distance_index_pairs.reserve(Points_number);
    FT effective_dim_buffer;
    Matrix Local_cloud(Points_number,dimension);
    FT stepsize = (m_max_radius-m_min_radius)/m_number_of_steps;
    FT eigen_step_size = (eigenmax - eigenmin)/number_of_steps_eigen;
    Distance_functor<Point> dist;
    ANN query(dist);
    m_nn_query_algo=query;
    std::vector<Point> local_cloud_vector;
    local_cloud_vector.reserve(Points_number);
    for(unsigned i=0;i<Point_cloud.rows();i++)
    {
        m_nn_query_algo.add_new_point(Point_cloud.row(i));
    }
    unsigned cloudsize;
    //for all points

    boost::progress_display show_progress(Point_cloud.rows());
    for(unsigned i=0;i<Point_cloud.rows();i++)
    {

        get_local_point_cloud(Point_cloud.row(i),local_cloud_vector);
        m_Distance_index_pairs.resize(local_cloud_vector.size());
        //std::cout << local_cloud_vector.size() << std::endl;
        // for all pair of pointswithin max radius
        for(unsigned j=0;j<local_cloud_vector.size();j++)
        {
                //store j and distance ij in vector
                m_Distance_index_pairs[j]=std::make_pair(j,dist(Point_cloud.row(i),local_cloud_vector[j]));
        }
        //sort indices distances vector according to distance
        std::sort(m_Distance_index_pairs.begin(),m_Distance_index_pairs.end(),compare<FT>);
        update_local_point_cloud(Local_cloud,local_cloud_vector);
        //std::cout << local_cloud_vector.size()<<std::endl;
        //for all radius step
        cloudsize=0;
        /*if(i==0){
            for(unsigned j=0;j<m_number_of_steps;j++)
            {
                while ((j+1)*stepsize+m_min_radius>m_Distance_index_pairs[cloudsize].second && cloudsize<local_cloud_vector.size()) {
                    cloudsize++;
                }
                PCA_output pca_output(cloudsize,dimension);
                m_Dim_reduction(Local_cloud.block(0,0,cloudsize,dimension),pca_output);
                for(unsigned k=0;k<number_of_steps_eigen;k++){
                    effective_dim_buffer=pca_output.get_effective_dimension((k+1)*eigen_step_size+eigenmin);
                    std::get<1>(m_radius_eigen_var_dimenstions[j+k*m_number_of_steps])+=effective_dim_buffer;
                    std::cout<<effective_dim_buffer<<std::endl;
                    std::get<3>(m_radius_eigen_var_dimenstions[j+k*m_number_of_steps])=0;
                }
            }
        }*/
        //else{
            for(unsigned j=0;j<m_number_of_steps;j++)
            {
                //perform pca on local point cloud
                while ((j+1)*stepsize+m_min_radius>m_Distance_index_pairs[cloudsize].second && cloudsize<local_cloud_vector.size()) {
                    cloudsize++;
                }
                PCA_output pca_output(cloudsize,dimension);
                m_Dim_reduction(Local_cloud.block(0,0,cloudsize,dimension),pca_output);
                for(unsigned k=0;k<number_of_steps_eigen;k++){
                    effective_dim_buffer=pca_output.get_effective_dimension((k+1)*eigen_step_size+eigenmin);
                    output << (j+1)*stepsize+m_min_radius<< " "<<
                    (k+1)*eigen_step_size+eigenmin<< " "<<
                    effective_dim_buffer<< " "<<
                    cloudsize<<std::endl;
                    if(cloudsize<effective_dim_buffer-1){
                        std::cout<< std::endl<< std::endl<< "coudsize: "<< cloudsize << " "<< "effective dim: " << effective_dim_buffer << std::endl << Local_cloud.block(0,0,cloudsize,dimension) << std::endl<< std::endl<<pca_output.get_eigenvalues()<<std::endl<<"Threshold " <<pca_output.get_eigenvalues().sum()*(k+1)*eigen_step_size+eigenmin <<std::endl;
                        pca_output.get_effective_dimension_debug((k+1)*eigen_step_size+eigenmin);
                    }
                    //std::get<3>(m_radius_eigen_var_dimenstions[i*Points_number+j+k*m_number_of_steps])+=std::pow(effective_dim_buffer-std::get<1>(m_radius_eigen_var_dimenstions[j+k*m_number_of_steps]),2)/((i+1)*(i));

                }
            }
        //}
        m_Distance_index_pairs.clear();
        local_cloud_vector.clear();
        ++show_progress;
    }/*
    for (unsigned k=0;k<Points_number;k++){
        for(unsigned i=0;i<m_number_of_steps;i++)
        {

            for(unsigned j=0;j<number_of_steps_eigen;j++)
            {
                    std::get<0>(m_radius_eigen_var_dimenstions[k*m_number_of_steps*number_of_steps_eigen+i*number_of_steps_eigen+j])=stepsize*(i+1)+m_min_radius;
                    std::get<2>(m_radius_eigen_var_dimenstions[k*m_number_of_steps*number_of_steps_eigen+i*number_of_steps_eigen+j])=eigenmin+eigen_step_size*(j+1);
                }
                std::get<0>(m_radius_eigen_var_dimenstions[i+j*m_number_of_steps])=stepsize*(i+1)+m_min_radius;
                //std::get<3>(m_radius_eigen_var_dimenstions[i+j*m_number_of_steps])/=Points_number;
                //std::get<1>(m_radius_eigen_var_dimenstions[i+j*m_number_of_steps])/=Points_number;
                std::get<2>(m_radius_eigen_var_dimenstions[i+j*m_number_of_steps])=eigenmin+eigen_step_size*(j+1);
        }
    }*/
    //std::cout << Point_cloud.rows() << std::endl;


  }

  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  void
  T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::update_local_point_cloud(Matrix& Local_cloud, const std::vector<Point>& Local_cloud_vector)
  {
      for(unsigned i=0;i<m_Distance_index_pairs.size();i++)
          Local_cloud.row(i)= Local_cloud_vector[m_Distance_index_pairs[i].first];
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
    Distance_functor<Matrix> dist;
    ANN query(dist);
    m_nn_query_algo=query;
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

  template<class Eigen_matrix_type,class Dimensonal_reduction_method>
  void
  T_Point_cloud_iterative_dimensionality_analysis<Eigen_matrix_type,Dimensonal_reduction_method>::get_local_point_cloud(const Point& center_point,std::vector<Point>& local_cloud)
  {
      m_nn_query_algo.set_query_type(ANN::ANN_BY_RANGE);
      m_nn_query_algo.set_range(m_max_radius);
      m_nn_query_algo(center_point,true,std::back_inserter(local_cloud));
  }


  template<class Eigen_matrix_type>
  void
  T_Principal_components_analysis<Eigen_matrix_type>::  operator()(const Matrix& Point_cloud_Coordinates, PCA_output& pca_output)const
  {
    unsigned dimension=Point_cloud_Coordinates.rows();
    set_com(Point_cloud_Coordinates,pca_output);
    //std::cout <<  " Point cloud "<< std::endl <<  Point_cloud_Coordinates << std::endl;
    Matrix X(Point_cloud_Coordinates.rows(), Point_cloud_Coordinates.cols());
    this->compute_centered_matrix(Point_cloud_Coordinates, pca_output.get_com(),X);
    //std::cout <<  " Centered point cloud "<< std::endl <<  X << std::endl;
    //std::cout <<  " Centroid "<< std::endl <<  pca_output.get_com() << std::endl;
    Matrix C(dimension, dimension);
    C = X.transpose() * X;
    //std::cout <<  " Covariance matrix " << std::endl <<  C << std::endl;
    EigenSolver es(C);
    pca_output.set_eigenvalues(es.eigenvalues().real());
    pca_output.set_eigenvectors(es.eigenvectors().real());
    //std::cout << " eigenvalues " << std::endl  << pca_output.get_eigenvalues() << std::endl;
    //std::cout << " eigenvectors " << std::endl  <<  pca_output.get_eigenvectors() << std::endl;
  }

  template<class Eigen_matrix_type>
  void
  T_Principal_components_analysis<Eigen_matrix_type>::set_com(const Matrix& Point_cloud_Coordinates,PCA_output& pca_output)const
  {
    Point com2(1,Point_cloud_Coordinates.cols()*2);
    Point com(1,Point_cloud_Coordinates.cols());
    for(unsigned i=0;i<Point_cloud_Coordinates.rows();i++)
        for(unsigned j=0;j<com.size();j++){
            com2(0,j*2)+=std::sin(Point_cloud_Coordinates(i,j));
            com2(0,j*2+1)+=std::cos(Point_cloud_Coordinates(i,j));
        }
    com2/=Point_cloud_Coordinates.rows();
    for(unsigned i=0;i<com.size();i++)
        com(0,i)=std::atan2(com2(0,i*2),com2(0,i*2+1));
    pca_output.set_com(com);
  }

  template<class Eigen_matrix_type>
  void
  T_Principal_components_analysis<Eigen_matrix_type>::compute_centered_matrix(const Matrix& Point_cloud_Coordinates, const Point& centroid, Matrix& centered_matrix) const
  {
      //todo names
    //CGAL::NT_converter<K::FT, FT> converter;
    //typename PointContainer::const_iterator it_x = x.begin(); 
      Point Euclidiancenterdiff(1,Point_cloud_Coordinates.cols());
    for(unsigned i=0;i<Point_cloud_Coordinates.rows();i++){
        for(unsigned j=0;j<Point_cloud_Coordinates.cols();j++){
            Euclidiancenterdiff(0,j)=Point_cloud_Coordinates(i,j)- centroid(0,j);
            if(Euclidiancenterdiff(0,j)>CGAL_PI)
                Euclidiancenterdiff(0,j)+=-2*CGAL_PI;
            else if(Euclidiancenterdiff(0,j)<-CGAL_PI)
                Euclidiancenterdiff(0,j)+=2*CGAL_PI;
        }
        centered_matrix.row(i)=Euclidiancenterdiff;
    }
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
  std::vector<Eigen_matrix_type>
  T_PCA_output<Eigen_matrix_type>::get_effective_reference_frame(const FT& eigen_threshold)
  {
    std::vector<Matrix> Reference_frame;
    FT buffer_sum=0;
    FT Threshold=m_eigenvalues.sum()*eigen_threshold;
    std::vector<size_t> idx(m_eigenvalues.size());
    std::iota(idx.begin(), idx.end(), 0);
    Matrix test=m_eigenvalues;
    std::sort(idx.begin(), idx.end(),[test](size_t i1, size_t i2) {return test(i1) > test(i2);});
    for(unsigned i=0;i<idx.size();i++)
    {
        buffer_sum+=m_eigenvalues.row(idx[i]);
        if(buffer_sum>Threshold)
        {
            Reference_frame.push_back(m_eigenvectors.row(idx[i]));
            return Reference_frame;
        }
        Reference_frame.push_back(m_eigenvectors.row(idx[i]));
    }
    return Reference_frame;
  }
  struct greater
  {
      template<class T>
      bool operator()(T const &a, T const &b) const { return a > b; }
  };
  template <class Eigen_matrix_type>
  unsigned
  T_PCA_output<Eigen_matrix_type>::get_effective_dimension(const FT& eigen_threshold)
  {
    unsigned d=0;
    FT buffer_sum=0;
    FT Threshold=m_eigenvalues.sum()*eigen_threshold;
    if(Threshold==0)
        return d;
    index_iterator<FT,Matrix> begin=index_begin<FT>(m_eigenvalues);
    index_iterator<FT,Matrix> end=index_end<FT>(m_eigenvalues);
    std::sort(begin, end,greater());
    for(unsigned i=0;i<m_eigenvalues.size();i++)
    {
        buffer_sum+=m_eigenvalues(i);
        if(buffer_sum>Threshold)
        {
            d+=1;
            return d;
        }
        d+=1;
    }
    return d;
  }
  template <class Eigen_matrix_type>
  void
  T_PCA_output<Eigen_matrix_type>::get_effective_dimension_debug(const FT& eigen_threshold)
  {
    unsigned d=0;
    FT buffer_sum=0;
    FT Threshold=m_eigenvalues.sum()*eigen_threshold;
    std::cout <<"Treshold: "<<eigen_threshold <<std::endl;
    index_iterator<FT,Matrix> begin=index_begin<FT>(m_eigenvalues);
    index_iterator<FT,Matrix> end=index_end<FT>(m_eigenvalues);
    std::sort(begin,end,greater());
    for(unsigned i=0;i<m_eigenvalues.size();i++)
    {
        buffer_sum+=m_eigenvalues(i);
        std::cout<< "buffer sum: "<<buffer_sum << std::endl;
        if(buffer_sum>Threshold)
        {
            d+=1;
            std::cout<< d<< std::endl ;
            break;
        }
        d+=1;
    }
  }

  }

}


#endif
