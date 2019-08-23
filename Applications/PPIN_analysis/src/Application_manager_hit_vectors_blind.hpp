#ifndef _APPLI_MANAGER_BLIND_HIT_VECTORS_H_
#define _APPLI_MANAGER_BLIND_HIT_VECTORS_H_

#include <boost/program_options.hpp>
#include <cstdlib>
#include <stdio.h>
#include <iostream>

#include <list>
#include <vector>
#include <string>

#include "Distribution/discrete_distribution.h"


#include "Graph_for_PPIN.hpp"
#include "PPIN_analysis.hpp"

using namespace boost;

// todo fc: add command line options
// #define MAX_ITER 20000
// #define PRECISION 0.000001


class Application_manager_hit_vectors_blind{
public:
  static unsigned s_max_iter;
  static double s_precision;
protected:

// Command line input
std::string m_idir=".", m_odir=".";

bool m_hitting_times;

// Input: the  sets of source and target proteins
std::set<int> m_src, m_tar;
int m_n_states;
std::map<int,std::string> m_protein_id_to_protein_name_map; // todo: rm (Unused)

// Output: DS to store the output
typedef std::vector< std::pair<unsigned, double> > Stationary_distribution;
Stationary_distribution m_stationary_distribution;

typedef std::tuple<unsigned, unsigned, double> Sourceid_targetid_hit_probability;
std::vector< Sourceid_targetid_hit_probability > m_sourceid_targetid_triples;

private:

  // For all proteins of the PPIN; normalization distribution
  void gen_all_proteins_hitting_probas_vector_no_restart();
  void dump_all_proteins_hitting_probas_no_restart(DiscreteDistribution* dis);

  // Computes the hit vector for a given source
  void gen_source_hitting_probas_vector(int source_idx);
  void dump_source_hitting_probas(DiscreteDistribution* dis, int source_idx);

  // Computes the hitting times vector for a given source
  void gen_source_hitting_times_vector(int source_idx);
  void dump_source_hitting_times(double* times, double totTime, int source_idx);

  // Hitting times for all proteins of the PPIN
  // void gen_all_proteins_hitting_times_vector();

  void dump_source_dist(DiscreteDistribution* dis, int source_idx);
  void dump_all_proteins_dist(DiscreteDistribution* dis);
  void dump_source_times(double* times, double totTime, int source_idx);

public:

  Application_manager_hit_vectors_blind() : m_hitting_times(false)
  {}
  ~Application_manager_hit_vectors_blind() {}

  void parse_command_line(int argc, char*argv[]);

  void run_application();
};

#endif
