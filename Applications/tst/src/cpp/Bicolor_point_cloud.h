#ifndef _BICOLOR_POINT_CLOUD_H_
#define _BICOLOR_POINT_CLOUD_H_

#include <iostream>
#include <fstream>

#include <boost/format.hpp>


/*****************************************************************************//**

A bicolor point cloud contains red and blue points. We shall organize it into a 
binary tree, typically a RPTree. In doing so, we recurvisely split the red and blue
clouds into two sub-clouds. However, in building the tree, we do not explicitely
pass sub-clouds to the sub-trees: instead, we pass a range delimiting the sub-clouds
within the containers used to store the original point cloud.

For this to be possible, each partitionning step permutates the points
in the main container: this permutation is identical to that carried
out by quicksort to position the keys wrt the median.

**********************************************************************************/



//i===============================================================================
// Bicolor point cloud
//i===============================================================================
template <class Kernel>
class T_Bicolor_point_cloud{

public:
  typedef typename Kernel::FT         FT;
  typedef typename Kernel::Point_d    Point_d;
  
  typedef std::vector<Point_d>        Point_container;
protected:
  unsigned int dim;
  
  std::vector<Point_d>  red_points;
  std::vector<Point_d>  blue_points;

public:
  
  T_Bicolor_point_cloud() : dim(0) {}
  
  unsigned int get_dim() const {return dim;}
  unsigned int get_red_size() const {return red_points.size();}
  unsigned int get_blue_size() const {return blue_points.size();}
  
  typename std::vector<Point_d>::iterator get_r_begin() {return red_points.begin();}
  typename std::vector<Point_d>::iterator get_r_end() {return red_points.end();}
  
  typename std::vector<Point_d>::iterator get_b_begin() {return blue_points.begin();}
  typename std::vector<Point_d>::iterator get_b_end() {return blue_points.end();}

  void load_bicolor_point_cloud(std::string fname);
};


// Implementation
//i===============================================================================

template <class Kernel>
void T_Bicolor_point_cloud<Kernel>::load_bicolor_point_cloud(std::string fname)
{
  unsigned int nbr, nbb, i, j;
  double height;
  std::vector<double> coords;
  
  std::ifstream fp;
  fp.open(fname.c_str(), std::ios::in);
  // check
  if (! fp.good()){
    std::cerr << "Fatal error: Cannot open file <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }
  
  fp >> this->dim >> nbr >> nbb;
  
  coords.reserve(dim);
  coords.resize(dim);
  
  // the red points
  for(i=0;i<nbr;i++){
    for(j=0;j<dim;j++) fp >> coords[j];
    Point_d p(coords.size(), coords.begin(), coords.end());
    red_points.push_back(p);
  }

  // the blue points
  for(i=0;i<nbb;i++){
    for(j=0;j<dim;j++) fp >> coords[j];
    Point_d p(coords.size(), coords.begin(), coords.end());
    blue_points.push_back(p);
  }
  
  fp.close();
  std::cerr << boost::format("Section<Loading points>\n#nb_red points:%d #nb_blue points:%d\n\n") % red_points.size() % blue_points.size();
}


//i===============================================================================
// Bicolor point cloud slice: we only keep 2 iterators to store the subset
// of a bicolor point cloud
//i===============================================================================
template <class Kernel>
class T_Bicolor_point_cloud_slice{
public:
  typedef Kernel 				    K;
  typedef T_Bicolor_point_cloud<Kernel>             Bicolor_point_cloud;
  typedef typename Kernel::Point_d                  Point_d;
  typedef typename std::vector<Point_d>::iterator   PC_iter_type;
  
protected:
  Bicolor_point_cloud& whole_pc; // reference to the whole point cloud
  PC_iter_type r_begin, r_end;   // slice of red points
  PC_iter_type b_begin, b_end;   // slice of blue points

public:  
  T_Bicolor_point_cloud_slice(Bicolor_point_cloud& apc) : 
    whole_pc(apc),
    r_begin(apc.get_r_begin()), r_end(apc.get_r_end()),
    b_begin(apc.get_b_begin()), b_end(apc.get_b_end()) {}

  Bicolor_point_cloud& get_whole_pc() {return whole_pc;}
  
  void set_bounds_of_red_slice(PC_iter_type a, PC_iter_type b){
    r_begin = a; r_end = b;}

  void set_bounds_of_blue_slice(PC_iter_type a, PC_iter_type b){
    b_begin = a; b_end = b;} 
  
  // How many points in the whole cloud and in each sub-cloud?
  unsigned get_red_size() const{ return whole_pc.get_red_size();}
  unsigned get_blue_size() const{ return whole_pc.get_blue_size();}
  
  unsigned get_red_slice_size() const{ return distance(r_begin, r_end);}
  unsigned get_blue_slice_size() const{ return distance(r_begin, r_end);}
};


//i===============================================================================

#endif
