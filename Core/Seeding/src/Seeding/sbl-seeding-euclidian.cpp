#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_k_means_center_of_mass.hpp>

#include <SBL/GT/Seed_selectors.hpp>
#include <SBL/GT/Seed_reselectors.hpp>

#include <Eigen/Dense>


using namespace boost::program_options;

using namespace std;

//! Implements squared euclidian distance for eigen vectors
struct Squared_distance{
  double operator()(const Eigen::VectorXd& d1, const Eigen::VectorXd& d2){
    if (d1.size() != d2.size()){
      throw std::runtime_error("Datapoints do not have the same number of dimensions");
    }
    return (d1 - d2).squaredNorm();
  }
}; 

typedef SBL::GT::T_Cluster_engine_k_means_com_euclidean<Eigen::VectorXd, Eigen::VectorXd> Center_of_mass;


typedef SBL::GT::T_Seed_selector_minimax<Squared_distance>   Selector_minimax;
typedef SBL::GT::T_Seed_selector_k_means_plus_plus<Squared_distance> Selector_plus_plus;
typedef SBL::GT::T_Seed_selector_random<Squared_distance>              Selector_random;

typedef SBL::GT::T_seed_inertia_calculator<Squared_distance> Seed_inertia_calculator;
typedef SBL::GT::T_com_inertia_calculator<Squared_distance, Center_of_mass> Com_inertia_calculator;

typedef SBL::GT::T_Seed_reselector<Squared_distance, Seed_inertia_calculator>   Reselector;
typedef SBL::GT::T_Seed_reselector<Squared_distance, Com_inertia_calculator>   Reselector_com_inertia;


vector<Eigen::VectorXd> read_data(string filepath){
  fstream fin;
  fin.open(filepath);

  vector<Eigen::VectorXd> data;


  string line;
  
  getline(fin, line);
  unsigned idx = -1;

  while (getline(fin, line)){
    stringstream ss(line);
    
    string token;

    std::vector<double> values;

    while (getline(ss, token, ',')){
      values.push_back(stod(token));
    }

    Eigen::VectorXd datum(values.size());
    for (unsigned i = 0; i < values.size(); i++){
      datum(i) = values[i];
    }
    data.push_back(datum);
  }
  return data;
}


int main(int argc, char *argv[])
{
  try
  {
    options_description desc{"Options"};
    desc.add_options()
      ("help,h", "Help screen")
      ("filepath", value<string>()->default_value("../../../data/points-N100-d2.csv"), "Dataset filepath")
      ("k", value<unsigned>()->default_value(10), "Number of seeds to sample")
      ("random-seed", value<unsigned>()->default_value(std::chrono::high_resolution_clock::now().time_since_epoch().count()), "Random seed")
      ("n-local-trials", value<unsigned>()->default_value(0), "Number of local trials to sample candidates in greedy seeding variants, 0 defaults to 2 + log(k)")
      ("method", value<string>()->default_value("RANDOM"), "Seeding method used (RANDOM MINIMAX EDG EDG-EGD EGD-EGC)")
      ;

      variables_map vm;
      store(parse_command_line(argc, argv, desc), vm);
      notify(vm);

      if (vm.count("help") || argc <= 1){
        std::cout << desc << '\n';
        exit(0);
      }

      string filepath = vm["filepath"].as<string>();
      string method = vm["method"].as<string>();
     
      unsigned k = vm["k"].as<unsigned>();
      unsigned random_seed = vm["random-seed"].as<unsigned>();
      unsigned n_local_trials = vm["n-local-trials"].as<unsigned>();
      vector<Eigen::VectorXd> data;
      
      std::cout << "Reading data..." << std::endl;
      data = read_data(filepath);
      if (data.size() == 0)
        throw std::runtime_error("Data reading went wrong");

      double sse = 0;

      n_local_trials = n_local_trials == 0 ? round(2 + log(k)) : n_local_trials; 

      std::vector<Eigen::VectorXd> seeds;
      std::vector<unsigned> labels;

      if (method == "RANDOM"){
        Selector_random select(random_seed);
        sse = select(k, data.begin(), data.end(), std::back_inserter(seeds), &labels);
      }
      else if (method == "MINIMAX"){
        Selector_minimax select(random_seed);
        sse = select(k, data.begin(), data.end(), std::back_inserter(seeds), &labels); 
      }
      else if (method == "EGD"){
        Selector_plus_plus select(random_seed);
        sse = select(k, data.begin(), data.end(), std::back_inserter(seeds), &labels, n_local_trials);
      }
      else if (method == "EGD-EGD"){
        Selector_plus_plus select(random_seed);
        Reselector reselect(random_seed);
   
        select(k, data.begin(), data.end(), std::back_inserter(seeds), &labels, n_local_trials);
        sse = reselect(k, data.begin(), data.end(), seeds.begin(), &labels, n_local_trials);
      }
      else if (method == "EGD-EGC"){
        Selector_plus_plus select(random_seed);
        Reselector_com_inertia reselect(random_seed);
   
        select(k, data.begin(), data.end(), std::back_inserter(seeds), &labels, n_local_trials);
        sse = reselect(k, data.begin(), data.end(), seeds.begin(), &labels, n_local_trials);
      }
      else
        throw std::runtime_error("Unknown method : " + method);


      std::cout << "SSE = " << sse << std::endl;

      std::ofstream outFile("seeding_clusters.txt");
      for (unsigned label : labels) {
          outFile << label << '\n';
      }
      outFile.close();

      std::ofstream outFile2("seeding_seeds.txt");
      for (Eigen::VectorXd seed : seeds) {
        for (unsigned i = 0; i < seed.size(); i++){
          if (i > 0) { outFile2 << ","; }
          outFile2 << seed(i);
        }
        outFile2 << std::endl;
      }
      outFile2.close();

  }
  catch (const error &ex)
  {
    std::cerr << ex.what() << '\n';
  }

  return 0;  
}
  
  