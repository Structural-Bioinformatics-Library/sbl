
#include <iostream>
#include <fstream>

#include <sys/types.h>
#include <dirent.h>
#include <errno.h>
#include <vector>
#include <string>
#include <iterator>

#include <boost/format.hpp>
#include <boost/regex.hpp>
#include <boost/format.hpp>

#include "markovChain/markov_chain.h"


#include "Application_manager_hit_vectors_blind.hpp"

namespace boost_po = boost::program_options;

// Static variables  
unsigned Application_manager_hit_vectors_blind::s_max_iter = 2000;
double Application_manager_hit_vectors_blind::s_precision  = 0.000001;

void Application_manager_hit_vectors_blind::
parse_command_line(int argc, char *argv[])
{
  
 try{
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("idir,i", boost_po::value<std::string>(), "Directory containing the input files")
      ("odir,o", boost_po::value<std::string>(), "Directory to place the output files")
  ;

   //transfer command line to variable vm
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 
    
    //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}

    if (vm.count("idir")) {
      ifilename = vm["idir"].as<std::string>();
      std::cerr << "Input directory:\t" << ifilename << "\n";
    }
    if (vm.count("odir")) {
      ofilename = vm["odir"].as<double>();
      std::cerr << "Output directory:\t" << ofilename << "\n";
    }
 }
 catch(std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }
  
}

//================================================================================
// application
//================================================================================

void Application_manager_hit_vectors_blind::gen_source_hitting_vector(int source_idx) 
{
  char file_path[100];
  sprintf(file_path, "input/markov_chain_restart/mcr_%d", source_idx);

  MarkovChain* mc = new MarkovChain("Ers", NULL, 0, file_path);

  // Counting number of states
  m_n_states = mc->state_space_size();

  // Create Initial Distribution
  double *states, *probas;
  states = (double*) malloc(sizeof(double)*m_n_states);
  probas = (double*) malloc(sizeof(double)*m_n_states);

  for (int i=0; i<m_n_states; i++) {
    states[i]=i;
    probas[i]=0;
  } 
  probas[source_idx] = 1;

  DiscreteDistribution* initial = new DiscreteDistribution(m_n_states, states, probas);

  // Assign distribution to the chain
  mc->set_init_distribution(initial);

  // Creating a DiscreteDistribution containing the stationary distribution
  Distribution* distribution = mc->StationaryDistributionPower(
Application_manager_hit_vectors_blind::s_max_iter,
Application_manager_hit_vectors_blind::s_precision, initial, false);
    
  dump_source_dist(dynamic_cast<DiscreteDistribution*>(distribution), source_idx);


  delete initial;
  delete distribution;

  delete mc;  
}


void Application_manager_hit_vectors_blind::gen_all_proteins_hitting_vector()
{

  MarkovChain* mc = new MarkovChain("Ers", NULL, 0, "input/markov_chain");

  // Counting number of states
  m_n_states = mc->state_space_size();

  // Create Initial Distribution
  double *states, *probas;
  states = (double*) malloc(sizeof(double)*m_n_states);
  probas = (double*) malloc(sizeof(double)*m_n_states);

  for (int i=0; i<m_n_states; i++) {
    states[i]=i;
    if (m_tar.find(i) == m_tar.end())
      // This distribution never reaches the precision rate because of the non communicating classes
      probas[i]=1;
    else
      probas[i]=0;
  } 

  DiscreteDistribution* initial = new DiscreteDistribution(m_n_states, states, probas);

  // Assign distribution to the chain
  mc->set_init_distribution(initial);

  // Creating a DiscreteDistribution containing the stationary distribution
  Distribution* distribution = mc->StationaryDistributionPower(
Application_manager_hit_vectors_blind::s_max_iter,
Application_manager_hit_vectors_blind::s_precision,
initial, false);
    
  dump_all_proteins_dist(dynamic_cast<DiscreteDistribution*>(distribution));


  delete initial;
  delete distribution;

  delete mc;   
}


void Application_manager_hit_vectors_blind::dump_source_dist(DiscreteDistribution* dis, int source_idx)
{
  FILE* outf = fopen("output/restart_distribution.txt","a");

  for (int i = 0; i < dis->nb_vals(); i++)
      if (m_tar.find((int)dis->getValue(i)) != m_tar.end()){
        m_sourceid_targetid_triples.push_back(std::tuple<unsigned, unsigned, double>(source_idx, (int)dis->getValue(i), dis->getProbaByIndex(i)));
        fprintf(outf, "%d\t%d\t%10.8f\n", source_idx, (int)dis->getValue(i), dis->getProbaByIndex(i));
      }

  fclose(outf);
}



void Application_manager_hit_vectors_blind::dump_all_proteins_dist(DiscreteDistribution* dis)
{
  FILE* outf = fopen("output/normalization_distribution.txt","w");

  double sum=0;

  for (int i = 0; i < dis->nb_vals(); i++)
    if ( m_tar.find((int)dis->getValue(i)) != m_tar.end())
      sum += dis->getProbaByIndex(i);

  for (int i = 0; i < dis->nb_vals(); i++)
    if ( m_tar.find((int)dis->getValue(i)) != m_tar.end()) {
      m_stationary_distribution.push_back(std::pair<unsigned, double>((int)dis->getValue(i), (dis->getProbaByIndex(i)/sum)));
      fprintf(outf, "%d\t%10.8f\n", (int)dis->getValue(i), (dis->getProbaByIndex(i)/sum));
    }

  fclose(outf);
}



//================================================================================
// application
//================================================================================


//todo fc
void clean()
{
  FILE* outf = fopen("output/restart_distribution.txt","w");
  fclose(outf);
}

void Application_manager_hit_vectors_blind::run_application()
{
  // load sources and targets
  int index;
  std::string protein_name;

  // Fetching states of interest  
  std::ifstream f_src((ifilename + "/source_idx.txt"));
  while (f_src >> index) m_src.insert(index);

  std::ifstream f_tar((ifilename + "/target_idx.txt"));
  while (f_tar >> index) m_tar.insert(index);

  std::ifstream f_map((ifilename + "/map_protein_name_idx.txt"));
  while (f_map >> protein_name >> index)
    m_protein_id_to_protein_name_map.insert(std::pair<int, std::string>(index, protein_name));

  //ok todo: load the map <protein id, protein name>
  // todo use ofilename






  // Cleans the output file
  clean();

  // Calculating distributions
  int iter=0;
  for (std::set<int>::iterator i=m_src.begin(); i!=m_src.end(); i++) {
    iter++;
    std::cout << "Status: " << "\t\t\t" << iter << " out of " << m_src.size()+1 << "\n";
    this->gen_source_hitting_vector(*i);
  }
  
  this->gen_all_proteins_hitting_vector();
}
