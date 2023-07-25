#include <vector>
#include <eigen3/Eigen/Core>
#include <random>

#include <SBL/CSB/Cluster_engine_k_means_center_of_mass.hpp>

#include <SBL/CSB/Cluster_engine_k_means_generic.hpp>

using namespace boost;

// Types for kmeans
//i===============================================================================
class Distance_Sd{
  public:
  double operator()(const Eigen::VectorXd& u,  const Eigen::VectorXd v){
    double tmp = u.dot(v), dot = tmp;
    if (tmp<-1)
      dot = -1;
    else if (tmp>1)
      dot = 1;
    return std::acos( dot );
  }
};

class Com_initializer{
public:
  Eigen::VectorXd operator()(unsigned dim){return Eigen::VectorXd::Zero(dim);}
};

// NB: static method : Eigen::VectorXd::Zero(m_current_k);

// The traits class used to run k-means on the sphere S^k
struct K_means_Sd_traits{
  typedef Eigen::VectorXd Point_type;
  typedef Eigen::VectorXd Vector_type;
  typedef Distance_Sd Distance;
  // Center of mass and its initializer, which depends on the dimension, see above
  typedef Com_initializer                                           Center_of_mass_initializer;
  // Functor to initialize the com
  typedef SBL::GT::T_Cluster_engine_k_means_com_Sd<Eigen::VectorXd, Center_of_mass_initializer> Center_of_mass;

};

typedef SBL::GT::K_means_scores Scores;

// Intantiation of k-means
typedef SBL::GT::T_Cluster_engine_k_means<K_means_Sd_traits>  K_means_Sd;

class Prefactor_computation
{
  private:
    // private parameters TODO setters
    unsigned m_nb_replication = 100;

    unsigned m_k_min = 2;
    unsigned m_k_max = 10;
    unsigned m_k_step = 2;

    unsigned m_nb_points_min = 100;
    unsigned m_nb_points_max = 1000;
    unsigned m_nb_points_step = 50;

    // private data member 
    std::random_device m_rd;
    std::mt19937 m_gen;
    std::normal_distribution<double> m_norm_dist;


    std::vector<double> m_expected_score_vec;
    std::vector<unsigned> m_k_vec;
    std::vector<unsigned> m_nb_points_vec;

    // private functions

    void generate_random_points(std::vector<K_means_Sd_traits::Point_type>& point_vec, unsigned N, unsigned k);

    double compute_expected_score(unsigned k, unsigned nb_points);
    Scores simulate_once(unsigned k, unsigned nb_points);

    void dump_points(std::vector<K_means_Sd_traits::Point_type>& pt_vec);
    void dump_prefactor();

  public:
    Prefactor_computation() : m_rd(), m_gen(m_rd()), m_norm_dist(0.0,1.0){}

    // public member functions
    void generate_prefactor_file();
    void set_nb_replication(unsigned nb_replication){m_nb_replication = nb_replication;}
};


void Prefactor_computation::generate_random_points(std::vector<K_means_Sd_traits::Point_type>& point_vec, unsigned N, unsigned k){

  point_vec = std::vector<K_means_Sd_traits::Point_type>(N,K_means_Sd_traits::Point_type(k));

  for (auto& point : point_vec){
    for (unsigned i = 0; i < point.rows(); i++){
      point(i) = m_norm_dist(m_gen);
    }
    point.normalize();
  }
}

double Prefactor_computation::compute_expected_score(unsigned k, unsigned nb_points){
  double dist_ratio_sum = 0;
  for (unsigned i = 0; i < m_nb_replication; i++){
    Scores score = simulate_once(k,nb_points);
    dist_ratio_sum += score.get_dist_ratio();
  }
  return dist_ratio_sum / m_nb_replication;
}

void Prefactor_computation::dump_points(std::vector<K_means_Sd_traits::Point_type>& pt_vec){
  for(auto& point : pt_vec){
    for (double value : point){
      std::cout << value << " ";
    }
    std::cout << std::endl;
  }
}

Scores Prefactor_computation::simulate_once(unsigned k, unsigned nb_points){
  std::vector<std::size_t> clusters;
  std::vector<K_means_Sd_traits::Point_type> random_points;

  generate_random_points(random_points,nb_points,k);
  //dump_points(random_points);

  K_means_Sd km;
  km.set_k(k);
  km.set_mode("plusplus");// km.set_mode("random");

  km(random_points.begin(), random_points.end(), std::back_inserter(clusters));

  // retrieve centers of masses, and compe the sum of intra clusters variances
  std::vector<typename K_means_Sd::Center_of_mass> centers;
  km.get_centers_of_mass(random_points.begin(), random_points.end(), std::back_inserter(centers));

  Scores s = km.get_kmeans_scores(random_points.begin(), random_points.end(), centers);

  return s;
}

void Prefactor_computation::generate_prefactor_file(){

  for (unsigned k = m_k_min; k < m_k_max; k += m_k_step){
    std::cout << "k = " << k << std::endl;
    for (unsigned nb_points = m_nb_points_min; nb_points < m_nb_points_max; nb_points += m_nb_points_step){
      std::cout << "nb_points = " << nb_points << std::endl;
      double expected_score = compute_expected_score(k, nb_points);

      m_expected_score_vec.push_back(expected_score);
      m_k_vec.push_back(k);
      m_nb_points_vec.push_back(nb_points);
    }
  }
  dump_prefactor();
}

void Prefactor_computation::dump_prefactor(){

  std::ofstream out_prefactor("prefactors.csv");  
  out_prefactor << "k,nb_points,score\n";
  for(unsigned i = 0; i < m_k_vec.size(); i++){
    out_prefactor << m_k_vec[i] << "," << m_nb_points_vec[i] << "," << m_expected_score_vec[i] << "\n";
  }
}

int main(int argv, char** argc){
  Prefactor_computation pc;
  pc.generate_prefactor_file();
}
