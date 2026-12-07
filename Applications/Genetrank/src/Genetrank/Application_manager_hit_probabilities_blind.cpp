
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
#include <boost/iterator/distance.hpp>
#include <boost/timer/progress_display.hpp>

#include "markovChain/markov_chain.h"


#include "Application_manager_hit_probabilities_blind.hpp"

namespace boost_po = boost::program_options;

// Static variables
unsigned Application_manager_hit_vectors_blind::s_max_iter = 20000;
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
	  ("Time-to-hit,T", boost_po::value<bool>(), "Compute average hitting times")
  ;

   //transfer command line to variable vm
    boost_po::variables_map vm;
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm);

    //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}

    if (vm.count("idir")) {m_idir = vm["idir"].as<std::string>();}
    if (vm.count("odir")) {m_odir = vm["odir"].as<std::string>();}
	if (vm.count("Time-to-hit")) {m_hitting_times = vm["Time-to-hit"].as<bool>();}
 }
 catch(std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }

}

//================================================================================
// application
//================================================================================

// Distribution used for normalization
//i===============================================================================

void Application_manager_hit_vectors_blind::gen_all_proteins_hitting_probas_vector_no_restart()
{

  MarkovChain* mc = new MarkovChain("Ers", NULL, 0, (m_idir + "/markov_chain").c_str());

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

  dump_all_proteins_hitting_probas_no_restart(dynamic_cast<DiscreteDistribution*>(distribution));

  delete initial;
  delete distribution;

  delete mc;
}


void Application_manager_hit_vectors_blind::
dump_all_proteins_hitting_probas_no_restart(DiscreteDistribution* dis)
{
  FILE* outf = fopen((m_odir + "/normalization-distribution.txt").c_str(), "w");

  double sum=0;

  for (int i = 0; i < dis->nb_vals(); i++)
    if ( m_tar.find((int)dis->getValue(i)) != m_tar.end())
      sum += dis->getProbaByIndex(i);

  for ( int i = 0; i < dis->nb_vals(); i++)
    if ( m_tar.find((int)dis->getValue(i)) != m_tar.end()) {
      m_stationary_distribution.push_back(std::pair<unsigned, double>((int)dis->getValue(i), (dis->getProbaByIndex(i)/sum)));
      fprintf(outf, "%d\t%10.8f\n", (int)dis->getValue(i), (dis->getProbaByIndex(i)/sum));
    }

  fclose(outf);
}


// Hitting probas
//i===============================================================================

void Application_manager_hit_vectors_blind::gen_source_hitting_probas_vector(int source_idx)
{

  MarkovChain* mc = new MarkovChain("Ers", NULL, 0, (m_idir + "/mcr_" + to_string(source_idx)).c_str());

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

  dump_source_hitting_probas(dynamic_cast<DiscreteDistribution*>(distribution), source_idx);


  delete initial;
  delete distribution;

  delete mc;
}

void Application_manager_hit_vectors_blind::
dump_source_hitting_probas(DiscreteDistribution* dis, int source_idx)
{
  //FILE* outf = fopen((m_odir + "/restart_distribution.txt").c_str(), "a");
  FILE* outf = fopen((m_odir + "/hit-vectors.txt").c_str(), "a");

  for (int i = 0; i < dis->nb_vals(); i++)
      if (m_tar.find((int)dis->getValue(i)) != m_tar.end()){
        m_sourceid_targetid_triples.push_back(std::tuple<unsigned, unsigned, double>(source_idx, (int)dis->getValue(i), dis->getProbaByIndex(i)));
        fprintf(outf, "%d\t%d\t%10.8f\n", source_idx, (int)dis->getValue(i), dis->getProbaByIndex(i));
      }

  fclose(outf);
}

// Hitting times
//i===============================================================================

void Application_manager_hit_vectors_blind::gen_source_hitting_times_vector( int source_idx )
{

  MarkovChain* mc = new MarkovChain("Ers", NULL, 0, (m_idir + "/mcr_" + to_string(source_idx)).c_str());

  // Counting number of states
  m_n_states = mc->state_space_size();

  // Create hitting indicator vector with target states
  bool *hitSet;
  hitSet = (bool*) malloc(sizeof(bool)*m_n_states);

  for (int i=0; i<m_n_states; i++) {
    hitSet[i] = (m_tar.find(i) != m_tar.end());
  }

  // Creating an array containing the average hitting times from all sources
  double** hitTimes = mc->AverageHittingTimeDT_ConditionalIterative( hitSet );
  // Creating a second one with the **total** hitting times. This is for
  // cross checking purposes
  double* totHitTimes = mc->AverageHittingTimeDTIterative( hitSet );

  dump_source_hitting_times( hitTimes[source_idx], totHitTimes[source_idx], source_idx );

  // Cleanup
  for ( int i = 0; i < m_n_states; i++ ) {
    free( hitTimes[i] );
  }
  free( hitTimes );
  free( hitSet );
  free( totHitTimes );

  delete mc;
}

void Application_manager_hit_vectors_blind::dump_source_hitting_times( double* times, double totTime, int source_idx )
{
  FILE* outf = fopen((m_odir + "/hit-time-vectors.txt").c_str(), "a");
  double totTimeCheck = 0.0;

  for ( std::set<int>::iterator iter = m_tar.begin(); iter != m_tar.end(); iter++ ) {
    m_sourceid_targetid_triples.push_back(std::tuple<unsigned, unsigned,
					  double>(source_idx, *iter, times[*iter]) );
    totTimeCheck += times[*iter];
    fprintf(outf, "%d\t%d\t%10.8f\n", source_idx, *iter, times[*iter] );
  }

  fprintf( outf, "# Check total: %f should be %f\n", totTimeCheck, totTime );

  fclose(outf);
}





//================================================================================
// Main application
//================================================================================


//todo fc
void clean(std::string filename)
{
  FILE* outf = fopen(filename.c_str(),"w");
  if ( (FILE*)NULL != outf )
    fclose(outf);
}

void Application_manager_hit_vectors_blind::run_application()
{
  // load sources and targets
  int index;
  std::string protein_name;

  // Fetching states of interest
  std::ifstream f_src((m_idir + "/source_idx.txt"));
  while (f_src >> index) m_src.insert(index);

  std::ifstream f_tar((m_idir + "/target_idx.txt"));
  while (f_tar >> index) m_tar.insert(index);

  std::ifstream f_map((m_idir + "/map_protein_name_idx.txt"));
  while (f_map >> protein_name >> index)
    m_protein_id_to_protein_name_map.insert(std::pair<int, std::string>(index, protein_name));

  // todo use odir



  // Cleans the output file
  // clean((m_odir + "/restart_distribution.txt"));
  clean((m_odir + "/hit-vectors.txt"));

  // 1. Used to compute the distrib. used for normalization
  this->gen_all_proteins_hitting_probas_vector_no_restart();

  // 2. Hitting probas: per source
  int iter=0;
  int N = boost::distance(m_src.begin(), m_src.end());
  boost::timer::progress_display show_progress_probas(N);
  std::cout << "Hitting probas: progress up to " << N << " sources\n" << std::flush;
  for (std::set<int>::iterator i=m_src.begin(); i!=m_src.end(); i++) {
    std::cout << "Status: " << "\t\t\t" << ++iter << " out of " << m_src.size() << "\n";
    this->gen_source_hitting_probas_vector(*i);
	++show_progress_probas;
  }

  // 3. Average hitting times:  per source
  if (m_hitting_times){
	clean((m_odir + "/hit-time-vectors.txt"));
	std::cout << "Status: computing average hitting times" << std::endl;
	iter=0;
	std::cout << "Hitting times: progress up to " << N << " sources\n" << std::flush;
	boost::timer::progress_display show_progress_times(N);
	for (std::set<int>::iterator i=m_src.begin(); i!=m_src.end(); i++) {
	  std::cout << "Status: " << "\t\t\t" << ++iter << " out of " << m_src.size() << "\n";
	  this->gen_source_hitting_times_vector(*i);
	  ++show_progress_times;
	}
  }
}
