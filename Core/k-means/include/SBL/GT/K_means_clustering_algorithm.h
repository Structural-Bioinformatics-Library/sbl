#ifndef K_MEANS_CLUSTERING_H_ALGORITHM_H_
#define K_MEANS_CLUSTERING_H_ALGORITHM_H_

#include <vector>
#include <set>
#include <cmath>
#include <limits>
#include <algorithm>
#include <random>

// todo: specify these units
#define SBL_KM_NUM_ITERS_MAX 10u
#define SBL_KM_DEFAULT_SEED 19691998


//i===============================================================================
// Intial set of centers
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
  for (int i = 0; i < num_points; i++) indices[i] = i;
  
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

template <class KMPoint, class KMCenter>
class T_Point_selector_plus_plus
{
public:
  T_Point_selector_plus_plus(std::size_t num_centers, 
			     const std::vector<KMPoint>& points, 
			     std::vector<KMCenter>& centers)
{
  //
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
public:
  T_KM_center(const KM_point& p) : com(p-CGAL::ORIGIN), num_points(0) {}

  //NB: we add vectors ... not points  
  void add_point(KM_point& p){ com_next += p-CGAL::ORIGIN; num_points++;}
  bool is_empty() const {return num_points == 0;}
  
  KM_point get_com() const{return CGAL::ORIGIN + com;}
  
  void update_center_of_mass() {
    assert(num_points > 0);
    
    // new center of mass and reset of attributes
    com = com_next / num_points; // xfc: improve
    
    com_next = KM_vector(); num_points = 0;
  }
};


// Options for the initialization of centers
enum KM_initialization_mode {
  SBL_KM_RANDOM_INITIALIZATION,  // centers selected at random
  SBL_KM_PLUS_PLUS_INITIALIZATION // centers selected with the ++ strategy
  };

template <class KMPoint, class KMVector, class KMDistance>
class T_k_means_clustering_algorithm
{
public:
  typedef KMPoint    KM_point;
  typedef KMVector   KM_vector;
  typedef KMDistance KM_distance;

  typedef T_KM_center<KM_point, KM_vector> KM_center;

private:
  std::vector<KM_center> centers;
  std::size_t num_centers;
  typedef typename std::vector<KM_center>::iterator Centers_iterator;
  
  std::vector<KM_point>&  points;
  std::vector<Centers_iterator> point2center; // id of the center each point is assigned to

  std::size_t  num_iters_max;
  KM_initialization_mode init_mode;

  KM_distance distance_functor;

public:
  
  Centers_iterator assign_point_to_center(const KM_point& p){
    double d, dmin;
    
    typename std::vector<KM_center>::iterator cib = centers.begin(), cie = centers.end();

    Centers_iterator dmin_iter = cie;
    dmin = std::numeric_limits<double>::max();

    for( ; cib != cie; cib++){
      d = distance_functor(p, cib->get_com());
      if (d < dmin){ 
	dmin = d;
	dmin_iter = cib;
      }
    }
    return dmin_iter;
  }
  
  bool re_assign_to_centers() {
    bool one_change = false;

    typename std::vector<KM_point>::iterator itb = points.begin(), ite = points.end();
    std::size_t i = 0, num_points = distance(itb, ite);
    
    // For each point, find its center, and store the information
    for( ; itb != ite; itb++, i++){
      Centers_iterator c = assign_point_to_center(*itb);
      // todo: 2center[]
      if (c != point2center[i]){
	point2center[i] = c;
	one_change = true;
      }
    }
      
    // For each center, update the com
    if (one_change){
      typename std::vector<KM_center>::iterator cib = centers.begin(), cie = centers.end();
      for( ; cib != cie; cib++) cib->update_center_of_mass();
     } 

    return one_change;
    }


  // todo const points&
  T_k_means_clustering_algorithm(std::vector<KM_point>& points_,
			       std::size_t num_centers_,
                     KM_initialization_mode init_mode_ = SBL_KM_PLUS_PLUS_INITIALIZATION,
                     std::size_t num_iters_max_ = SBL_KM_NUM_ITERS_MAX) :
    points(points_),
    point2center(points_.size()),
    num_centers(num_centers_),
    init_mode(init_mode_),
    num_iters_max(num_iters_max_)
{
    assert(points.size() >= num_centers);
    
    distance_functor = KM_distance();

    if (init_mode ==  SBL_KM_RANDOM_INITIALIZATION)
      T_Point_selector_random<KM_point,KM_center>(num_centers, points, centers);
    else if (init_mode== SBL_KM_PLUS_PLUS_INITIALIZATION)
      T_Point_selector_plus_plus<KM_point,KM_center>(num_centers, points, centers);

    // iterate until convergence (assignment of points to centers is stable), or num iter reached
    std::size_t num_iters = 0;
    bool one_change  = true;
    while(one_change && num_iters++ < num_iters_max) {
      one_change = re_assign_to_centers();
    }
    //sort(centers.begin(), centers.end());
    sum_of_squared_distances_within_clusters();
}

  double sum_of_squared_distances_within_clusters() const {
    double sum = 0.0;
    typename std::vector<KM_point>::const_iterator pib = points.begin(), pie = points.end();
    for( ; pib != pie; pib++){
      assert(0);
      //sum += std::pow(centers[point_it->center_id].mean - point_it->data, 2);
    }
    return sum;
  }
};



#undef SBL_DEFAULT_SEED
#undef SBL_NUM_ITERS_MAX

#endif
