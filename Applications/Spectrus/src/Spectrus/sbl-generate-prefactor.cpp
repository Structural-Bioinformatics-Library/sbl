#include <vector>
#include <eigen3/Eigen/Core>
#include <random>

// xfc move these files
#include "Cluster_engine_k_means_center_of_mass.hpp"
#include "Cluster_engine_k_means_generic.hpp"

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
    unsigned m_num_replicas = 100;

    unsigned m_k_min = 2;
    unsigned m_k_max = 20;
    unsigned m_k_step = 1;

    unsigned m_nb_points_min = 100;
    unsigned m_nb_points_max = 1500;
    unsigned m_nb_points_step = 20;

    std::string m_output_file_path = "prefactors.csv";

    // private data member
    std::random_device m_rd;
    std::mt19937 m_gen;
    std::normal_distribution<double> m_norm_dist;


    std::vector<double> m_expected_score_vec;
    std::vector<unsigned> m_k_vec;
    std::vector<unsigned> m_nb_points_vec;

    // private functions

    void generate_random_points(std::vector<K_means_Sd_traits::Point_type>& point_vec, unsigned N, unsigned k);
  
    void compute_expected_score(unsigned k, unsigned nb_points, double& ratio_mean, double& ratio_median);
    Scores simulate_once(unsigned k, unsigned nb_points);
  
    void dump_points(std::vector<K_means_Sd_traits::Point_type>& pt_vec);
    void dump_prefactor();

  public:
    Prefactor_computation() : m_rd(), m_gen(m_rd()), m_norm_dist(0.0,1.0){}

    // public member functions
    void generate_prefactor_file();
    void set_nb_replication(unsigned nb_replication){m_num_replicas = nb_replication;}

    void set_k_min(unsigned k_min ){m_k_min = k_min;}
    void set_k_max(unsigned k_max){m_k_max = k_max;}
    void set_k_step(unsigned k_step){m_k_step = k_step;}
    void set_nb_points_min(unsigned nb_points_min){m_nb_points_min = nb_points_min;}
    void set_nb_points_max(unsigned nb_points_max){m_nb_points_max = nb_points_max;}
    void set_nb_points_step(unsigned nb_points_step){m_nb_points_step = nb_points_step;}

    void set_m_output_file_path(std::string output_file_path){m_output_file_path = output_file_path;}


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
  //std::vector<typename K_means_Sd::Center_of_mass> centers;
  //km.get_centers_of_mass(random_points.begin(), random_points.end(), std::back_inserter(centers));

  Scores s = km.get_scores(random_points.begin(), random_points.end()); // , centers);

  return s;
}


void Prefactor_computation::compute_expected_score(unsigned k, unsigned nb_points, double& ratio_mean, double& ratio_median)
{
  double sum=0.;
  std::vector<double> ratios(m_num_replicas);
  
  for (unsigned i = 0; i < m_num_replicas; i++){
    Scores score = simulate_once(k,nb_points);
    double r = score.get_dist_ratio();
    ratios[i] = r;
    sum += r;
  }

  std::sort(ratios.begin(),ratios.end());
  if (m_num_replicas % 2 == 0)
    ratio_median = (ratios[m_num_replicas/2] + ratios[(m_num_replicas/2)+1])/2.0;
  else
    ratio_median = ratios[m_num_replicas/2];
      
  ratio_mean = sum / m_num_replicas;
}

void Prefactor_computation::dump_prefactor(){

  std::ofstream out_prefactor(m_output_file_path);
  out_prefactor << "k,nb_points,score\n";
  for(unsigned i = 0; i < m_k_vec.size(); i++){
    out_prefactor << m_k_vec[i] << "," << m_nb_points_vec[i] << "," << m_expected_score_vec[i] << "\n";
  }
}

void Prefactor_computation::generate_prefactor_file(){
  double ratio_mean=0, ratio_median=0;
  
  for (unsigned k = m_k_min; k < m_k_max; k += m_k_step){
    std::cout << "k = " << k << std::endl;
    for (unsigned nb_points = m_nb_points_min; nb_points < m_nb_points_max; nb_points += m_nb_points_step){
      std::cout << "nb_points = " << nb_points << std::endl;
      //double expected_score = compute_expected_score(k, nb_points);
      compute_expected_score(k, nb_points, ratio_mean, ratio_median);
      
      m_expected_score_vec.push_back(ratio_median);
      m_k_vec.push_back(k);
      m_nb_points_vec.push_back(nb_points);
    }
  }
  dump_prefactor();
}



int main(int argc, char** argv){
  boost::program_options::variables_map vm;
  boost::program_options::options_description description("Options");

  bool help = false;

  description.add_options()
    ("min_k,mk", boost::program_options::value<unsigned>()->default_value(2), "min k")
    ("max_k,Mk", boost::program_options::value<unsigned>()->default_value(20), "max k")
    ("step_k,sk", boost::program_options::value<unsigned>()->default_value(1), "step k")
    ("min_p,mp", boost::program_options::value<unsigned>()->default_value(100), "min nb point")
    ("max_p,Mp", boost::program_options::value<unsigned>()->default_value(1500), "max nb point")
    ("step_p,sp", boost::program_options::value<unsigned>()->default_value(100), "step nb point")
    ("output,o", boost::program_options::value<std::string>(), "Output file")
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(argc == 1 || help){
    std::cout << description << std::endl;
    exit(EXIT_SUCCESS);
  }


  Prefactor_computation pc;

  pc.set_k_min(vm["min_k"].as<unsigned>());
  pc.set_k_max(vm["max_k"].as<unsigned>());
  pc.set_k_step(vm["step_k"].as<unsigned>());
  pc.set_nb_points_min(vm["min_p"].as<unsigned>());
  pc.set_nb_points_max(vm["max_p"].as<unsigned>());
  pc.set_nb_points_step(vm["step_p"].as<unsigned>());

  if (vm.count("output"))
    pc.set_m_output_file_path(vm["output"].as<std::string>());


  pc.generate_prefactor_file();
}
