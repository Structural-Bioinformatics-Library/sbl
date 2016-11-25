#ifndef K_MEANS_CLUSTERING_H_ALGORITHM_H_
#define K_MEANS_CLUSTERING_H_ALGORITHM_H_

#include <vector>
#include <set>
#include <cmath>
#include <limits>
#include <algorithm>
#include <random>

#include <iostream>
#include <fstream>

#include "boost/format.hpp"

#include <CGAL/Origin.h>
#include <CGAL/Kernel_d/Point_d.h>

// todo: specify these units
#define SBL_KM_NUM_ITERS_MAX 10u
#define SBL_KM_DEFAULT_SEED 19691998


//i===============================================================================
// Selection of a set of centers amidst a set of points
// Typically used for k-means
// Todo: 
// -- add one selector maximizing the min distance
// -- option to initialize with always the same seed (to make things deterministic)// use CGAL::Random???
//i===============================================================================
template <class KMPoint, class KMCenter>
class T_Point_selector_random
{
public:
  //todo: replace with random access iterator
 T_Point_selector_random(std::size_t num_centers, 
                            const std::vector<KMPoint>& points, 
			     std::vector<KMCenter>& centers)
{
  centers.reserve(num_centers);
  std::set<std::size_t> selected;

  // we draw an index at random in the following table; once picked, we exchange it
  // with the index of the last item not picked, at the end of the table
  std::size_t num_points = points.size();
  std::vector<std::size_t> indices( num_points );
  for (std::size_t i = 0; i < num_points; i++) indices[i] = i;
  
  std::random_device rd;     // only used once to initialise (seed) engine
  std::mt19937 rng(rd());    // random-number engine used (Mersenne-Twister in this case)
  std::uniform_int_distribution<int> uni(0, points.size());
  
   for(std::size_t i = 0; i < num_centers; ++i) {
     auto rand_index = uni(rng) % (num_points - i); // in 0..num_pts-i-1

     centers.push_back( points[indices[rand_index]] );
     std::iter_swap(indices.begin() + rand_index, indices.begin() + num_points - i -1);
    }
}
};

template <class KMPoint, class KMCenter, class KMDistance>
class T_Point_selector_plus_plus
{
public:
  T_Point_selector_plus_plus(std::size_t num_centers, 
			     const std::vector<KMPoint>& points, 
			     std::vector<KMCenter>& centers)
  {
    centers.reserve(num_centers);
    
    std::vector<double> squared_distances(points.size(), (std::numeric_limits<double>::max)());
    std::vector<double> squared_distances_cumulative(points.size());
    
    std::random_device rd;     // only used once to initialise (seed) engine
    std::mt19937 rng(rd());    // random-number engine used (Mersenne-Twister in this case)
    std::uniform_int_distribution<int> uni(0, points.size());
    
    auto first_index = uni(rng) % points.size();
    
    centers.push_back(points[first_index]);
    
    for(std::size_t i = 1; i < num_centers; ++i) {
      double cumulated_squared_distances = 0.0;
      // squared_distances holds closest distance that points have, so just test new coming center (i.e. centers.back())
      for(std::size_t j = 0; j < points.size(); ++j) {
        double new_distance = KMDistance()( centers.back().get_com(), points[j] );
        if(new_distance < squared_distances[j]) {
          squared_distances[j] = new_distance;
        }
        cumulated_squared_distances += squared_distances[j];
        squared_distances_cumulative[j] = cumulated_squared_distances;
      }
      
      // check whether there is a way to select a new center
      double total_probability = squared_distances_cumulative.back();
      CGAL_assertion( total_probability != 0.0 &&
                      "Squared distances of all elements to their closest centers are 0.0");
      
      std::uniform_real_distribution<double> unif(0.0, total_probability);
      std::default_random_engine re;
      double rdd = unif(re);
      
      // this can not select end(), since random_ds < total_probability (i.e. squared_distances_cumulative.back())
      // this can not select an already selected item since either (by considering that upper bounds returns greater)
      //  - aready selected item is at 0, and its value is 0.0
      //  - or its value is equal to value of previous element
      std::size_t index = std::upper_bound(
                                      squared_distances_cumulative.begin(), squared_distances_cumulative.end(), rdd)
                                    - squared_distances_cumulative.begin();

      centers.push_back(points[index]);
    }
  }
};



//i===============================================================================
// The representation used for a center. must provide a += operation since
// we accumulate points on a center
// NB: forced to pass the KMVector compliant with the KMPoint ... to accumulate positions
// see also barycenter.h in CGAL
//i===============================================================================
template <class KMPoint, class KMVector>
class T_KM_center{
public:
  
  typedef KMPoint KM_point;
  typedef KMVector KM_vector;
  typedef T_KM_center<KM_point,KM_vector> KM_center;
  
private:
  std::size_t num_points;
  
  KM_vector com;     // center_of_mass obtained by adding up all points with this center
  KM_vector com_next;// embedding for the next iteration 

  KM_point my_origin;
public:
  T_KM_center(const KM_point& p) {
    unsigned d = p.dimension();
    
    std::vector<double> grrr(d, 0.);
    my_origin = KM_point(d, grrr.begin(), grrr.end());
    //com = p - KM_point(d, CGAL::Origin);//todo fix this

    com = p - my_origin;
    com_next = com;//to allocate mem.
    
    num_points = 0;
}

  //NB: we add vectors ... not points  
  void add_point(const KM_point& p){ 
    com_next += p-my_origin;  num_points++;
  }
  bool is_empty() const {return num_points == 0;}
  
  KM_point get_com() const{return my_origin + com;}
  
  void update_center_of_mass() {
    assert(num_points > 0);
    
    // new center of mass and reset of attributes
    com = com_next / double(num_points); // xfc: improve
    num_points = 0;
    com_next = my_origin-my_origin; // KM_vector(); //xfc improve
  }
};


// Options for the initialization of centers
enum KM_initialization_mode {
  SBL_KM_RANDOM_INITIALIZATION,  // centers selected at random
  SBL_KM_PLUS_PLUS_INITIALIZATION, // centers selected with the greedy ++ strategy
  SBL_KM_GREEDY_MAX_MIN_DIST // centers selected by maximizing the min dist. at each step
  };

/*

Centers are stored in a vector. At the end of each iteration, each center is replaced
by the center of mass of points assigned to it. Note that the com is actually computed
by accumulating the coords of points during the assignment, with proper normalization
once all assignments have been done.

The assignment of points to centers is recorded indirectly. That is,
we maintain a vector (point2center_index) whose i-th entry is an
iterator (pointer) onto the vector of centers.

Complexity-wise, the assignment of points to centers is made in a linear pass. we do not
use a search DS since the centers only "live" one iteration.

Todo:
-- test ++

-- input data: vector of points, or random access iterator? see also the const& in the constructor

-- design: we enfore Point_d or not -> compatible with Point_d concept

-- output: spec indices 0..n-1

-- fix my_origin

-- add args to example-kmeans.cpp, and tune output filenames for clusters and centers
*/

template <class KernelD, class KMDistance>
class T_k_means_clustering_algorithm
{
public:
  typedef typename KernelD::Point_d                  KM_point;
  typedef typename KernelD::Vector_d                 KM_vector;
  typedef typename KernelD::Point_d::Cartesian_const_iterator Cartesian_const_iterator;

  typedef KMDistance KM_distance;
  
  typedef T_KM_center<KM_point, KM_vector> KM_center;

private:
  std::vector<KM_center> centers;
  std::size_t num_centers;
  typedef typename std::vector<KM_center>::iterator Centers_iterator;
  
  std::vector<KM_point>&  points;//???? random access iter on the passsed data?
  std::vector<std::size_t> point2center_index; // index of the center (in centers) grabbing each point
  
  std::size_t  num_iters_max;
  KM_initialization_mode init_mode;

  double sum_of_distances_to_centers;

private:
  // Return the index--in the vector centers--of the center grabbing point p
  std::size_t  assign_point_to_center(const KM_point& p);
  
  // Assign all points to centers, and return the num of points whose center changed
  std::size_t assign_points_to_centers(std::size_t iter_index);

  // Compute the main stat: sum of distances of points to their centers
  double compute_sum_of_distances_to_centers() const;

public:
  // Constructor; also runs the calculation
  T_k_means_clustering_algorithm(std::vector<KM_point>& points_,
			       std::size_t num_centers_,
                     KM_initialization_mode init_mode_ = SBL_KM_PLUS_PLUS_INITIALIZATION,
                     std::size_t num_iters_max_ = SBL_KM_NUM_ITERS_MAX);
  
  double  get_sum_of_distances_to_centers() const { return   sum_of_distances_to_centers;}

  // Write clusters and centers to files
  void dump_clusters(std::string ofname_clusters) const;
  void dump_centers(std::string ofname_centers) const;
};


//i===============================================================================
// Implementation
//i===============================================================================

// Return the index--in the vector centers--of the center grabbing point p
template <class KernelD, class KMDistance>
std::size_t   T_k_means_clustering_algorithm<KernelD,KMDistance>::
assign_point_to_center(const KM_point& p){
    double d, dmin;
    std::size_t dmin_index;
    Centers_iterator dmin_iter;
    
    typename std::vector<KM_center>::iterator cib = centers.begin(), cie = centers.end();
    
    dmin = std::numeric_limits<double>::max();
    
    for(std::size_t i=0 ; cib != cie; cib++, i++){
      d = KM_distance()(p, cib->get_com());
      if (d < dmin){ 
	dmin = d;
	dmin_iter = cib;
	dmin_index = i;
      }
    }
    dmin_iter->add_point(p);
    return dmin_index;
  }

// Assign all points to centers, and return the num of points whose center changed
template <class KernelD, class KMDistance>
std::size_t T_k_means_clustering_algorithm<KernelD,KMDistance>::
assign_points_to_centers(std::size_t iteration_index) {

    typename std::vector<KM_point>::iterator itb = points.begin(), ite = points.end();
    std::size_t i = 0, num_points = distance(itb, ite);

    std::size_t num_changes = (iteration_index == 0) ? num_points : 0;
    
    // For each point, find its center, and store the information
    for( ; itb != ite; itb++, i++){
      //std::cerr << "pt " << i << "\n";
      std::size_t dmin_index = assign_point_to_center(*itb);

      // init step: assign each sample to each center
      if (iteration_index==0)
	point2center_index[i] = dmin_index;
      // now, we also need to check whether the center changed for that sample
      else
	if (dmin_index != point2center_index[i]){
	  point2center_index[i] = dmin_index;
	  num_changes++;
	}
    }
      
    // For each center, update the com
    if (num_changes>0){
      typename std::vector<KM_center>::iterator cib = centers.begin(), cie = centers.end();
      for( ; cib != cie; cib++) cib->update_center_of_mass();
     } 

    return num_changes;
    }


// Constructor; also runs the calculation
template <class KernelD,class KMDistance>
T_k_means_clustering_algorithm<KernelD,KMDistance>::
T_k_means_clustering_algorithm(std::vector<KM_point>& points_,
			       std::size_t num_centers_,
			       KM_initialization_mode init_mode_,
			       std::size_t num_iters_max_):
    num_centers(num_centers_),
    points(points_),
    point2center_index(points_.size()),
    num_iters_max(num_iters_max_),
    init_mode(init_mode_)
{
    assert(points.size() >= num_centers);
    
    if (init_mode ==  SBL_KM_RANDOM_INITIALIZATION)
      T_Point_selector_random<KM_point,KM_center>(num_centers, points, centers);
    else if (init_mode== SBL_KM_PLUS_PLUS_INITIALIZATION)
      T_Point_selector_plus_plus<KM_point,KM_center, KM_distance>(num_centers, points, centers);

    // iterate until convergence (assignment of points to centers is stable), or num iter reached
    std::size_t num_iters = 0;
    std::size_t num_changes = 0;

    num_changes = assign_points_to_centers(num_iters++);
    std::cout << boost::format("iter: %d num changes:%d\n") % num_iters % num_changes  << std::flush;
    while(num_changes && num_iters++ < num_iters_max) {
      num_changes = assign_points_to_centers(num_iters);
      std::cout << boost::format("iter: %d num changes:%d\n") % num_iters % num_changes  << std::flush;
    }
    //sort(centers.begin(), centers.end());
    sum_of_distances_to_centers = compute_sum_of_distances_to_centers();
}


// Compute the main stat: sum of distances of points to their centers
template <class KernelD,class KMDistance>
double  T_k_means_clustering_algorithm<KernelD,KMDistance>::
compute_sum_of_distances_to_centers() const {
    double d, sum = 0.0;
    std::size_t i = 0;
    typename std::vector<KM_point>::const_iterator pib = points.begin(), pie = points.end();

    for( ; pib != pie; pib++, i++){
      d = KM_distance()(*pib, centers[point2center_index[i]].get_com());
      sum += d;
    }
    return sum;
  }

// Write clusters and centers to files
template <class KernelD,class KMDistance>
void  T_k_means_clustering_algorithm<KernelD,KMDistance>::
dump_clusters(std::string ofname_clusters) const{

    std::ofstream of;
    of.open(ofname_clusters);
    
    typename std::vector<KM_point>::iterator itb = points.begin(), ite = points.end();
    for(std::size_t i = 0 ; itb != ite; itb++, i++){
      std::cout << i << " " << point2center_index[i] << "\n";
      of <<  point2center_index[i] << "\n";
    }
    of.close();
  }

template <class KernelD,class KMDistance>
void  T_k_means_clustering_algorithm<KernelD,KMDistance>::
dump_centers(std::string ofname_centers) const{

    std::ofstream of;
    of.open(ofname_centers);
    
    typename std::vector<KM_center>::const_iterator cib = centers.begin(), cie = centers.end();
    for(std::size_t i = 0 ; i < centers.size(); i++){
      //std::cout << i << " " << point2center_index[i] << "\n";
      KM_point p = centers[i].get_com();
      Cartesian_const_iterator cb = p.cartesian_begin(), ce = p.cartesian_end();
      of << p.dimension() << " ";
      for(; cb != ce; cb++) of << " " << *cb;
      of << "\n";
    }
    of.close();
  }

#undef SBL_DEFAULT_SEED
#undef SBL_NUM_ITERS_MAX

#endif
