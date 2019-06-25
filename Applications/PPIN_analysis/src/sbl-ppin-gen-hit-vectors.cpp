// Example that reads a Markov chains from files then outputs them
// to other files: either as whole Markov chains, either only their generators.
//
// Usage: example4
//

// Include necessary header files to use marmoteCore and other functonalities.
#include "markovChain/markov_chain.h"
#include "Distribution/discrete_distribution.h"
#include "transitionStructure/sparse_matrix.h"
#include <stdlib.h>
#include <iostream>
#include <sstream>
#include <algorithm>

#include<limits>
#include<fstream>

#define MAX_ITER 20000
#define PRECISION 0.000001

void list_significant_distribution(DiscreteDistribution* dis, int source_idx);
void get_restart_distribution(int source_idx);
void get_normalization_distribution();
void list_distribution(DiscreteDistribution* dis);
void clean();

std::set<int> m_src, m_tar;
int m_n_states;

int main(int argc, char** argv) 
{
  int index, iter=0;

  // Fetching states of interest  
  std::ifstream f_src("input/source_idx.txt");
  while (f_src >> index) m_src.insert(index);

  std::ifstream f_tar("input/target_idx.txt");
  while (f_tar >> index) m_tar.insert(index);

  // Just for safety
  clean();

  // Calculating distributions
  for (std::set<int>::iterator i=m_src.begin(); i!=m_src.end(); i++) {
    iter++;
    std::cout << "Status: " << "\t\t\t" << iter << " out of " << m_src.size()+1 << "\n";
    get_restart_distribution(*i);
  }

  get_normalization_distribution();

  return 0;
}

void get_restart_distribution(int source_idx) 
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
  Distribution* distribution = mc->StationaryDistributionPower(MAX_ITER, PRECISION, initial, false);
    
  list_significant_distribution( dynamic_cast<DiscreteDistribution*>(distribution), source_idx );


  delete initial;
  delete distribution;

  delete mc;  
}


void clean()
{
  FILE* outf = fopen("output/restart_distribution.txt","w");
  fclose(outf);
}


void list_significant_distribution(DiscreteDistribution* dis, int source_idx)
{
  FILE* outf = fopen("output/restart_distribution.txt","a");

  for (int i = 0; i < dis->nb_vals(); i++)
      if (m_tar.find((int)dis->getValue(i)) != m_tar.end())
        fprintf(outf, "%d\t%d\t%10.8f\n", source_idx, (int)dis->getValue(i), dis->getProbaByIndex(i));

  fclose(outf);
}


void get_normalization_distribution()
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
  Distribution* distribution = mc->StationaryDistributionPower(MAX_ITER, PRECISION, initial, false);
    
  list_distribution(dynamic_cast<DiscreteDistribution*>(distribution));


  delete initial;
  delete distribution;

  delete mc;   
}


void list_distribution(DiscreteDistribution* dis)
{
  FILE* outf = fopen("output/normalization_distribution.txt","w");

  double sum=0;

  for (int i = 0; i < dis->nb_vals(); i++)
    if ( m_tar.find((int)dis->getValue(i)) != m_tar.end())
      sum += dis->getProbaByIndex(i);

  for (int i = 0; i < dis->nb_vals(); i++)
    if ( m_tar.find((int)dis->getValue(i)) != m_tar.end())
      fprintf(outf, "%d\t%10.8f\n", (int)dis->getValue(i), (dis->getProbaByIndex(i)/sum));

  fclose(outf);
}


