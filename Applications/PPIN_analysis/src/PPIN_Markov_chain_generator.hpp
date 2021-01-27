#ifndef _PPIN_Markov_chain_generator_hpp_
#define _PPIN_Markov_chain_generator_hpp_


// #ifndef _BOOST_GRAPH_VISITORS_HPP_
// #define _BOOST_GRAPH_VISITORS_HPP_
// #include <boost/graph/visitors.hpp>
// #endif
#include <algorithm>
#include <iterator>

#include <boost/format.hpp>
#include <boost/graph/topological_sort.hpp>

#include <boost/tokenizer.hpp>

#include <boost/filesystem.hpp>

#include<cstdlib>
//#include<cmath>
#include<limits>

#include<string>
#include<map>
#include<set>


#include <boost/config.hpp>
#include <iostream>
#include <fstream>
#include <filesystem>

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/dijkstra_shortest_paths.hpp>

namespace boost_fs = boost::filesystem;

// template definition
//i===============================================================================
template <class GraphType>
class T_PPIN_Markov_chain_generator{

public:
  // Retrieving the types and possibly renaming them
  typedef GraphType Graph_type;
  typedef typename boost::graph_traits<Graph_type>::vertex_descriptor Vertex_type;
  typedef typename boost::graph_traits<Graph_type>::edge_descriptor Edge_type;
  typedef typename boost::graph_traits<Graph_type>::adjacency_iterator Adjacency_iterator;
  typedef typename boost::graph_traits<Graph_type>::vertex_iterator Vertex_iterator;
  typedef typename boost::graph_traits<Graph_type>::edge_iterator  Edge_iterator;

  typedef typename boost::graph_traits<Graph_type>::in_edge_iterator In_edge_iterator;
  typedef typename boost::graph_traits<Graph_type>::out_edge_iterator Out_edge_iterator;
  // typedef boost::graph_traits < Graph >::out_edge_iterator out_edge_iterator;

  // retrieve more types in particular those of iterators
  // http://programmingexamples.net/wiki/Boost/BGL/BidirectionalGraph

  // todo: define output types

protected:

  std::map<std::string, int> m_protein_index_by_name;
  std::map<int, std::string> m_protein_name_by_index;
  std::set<std::string> m_proteins;
  std::vector<std::vector<double>> m_ppi;
  std::set<int> m_source;
  std::set<int> m_target;
  std::vector<std::vector<double>> m_mc_base;

private:

  double m_restart_rate;
  std::string m_odir;
  std::string m_pathways_dir;
  std::string m_sources_filename;
  std::string m_targets_filename;
  std::string m_graph_filename;

public:

  void run(double restart_rate, std::string odir, std::string sources_filename, std::string targets_filename, std::string graph_filename, std::string pathways_dir);
  void map_proteins();
  void load_ppi();
  void load_augmentations();
  void load_target();
  void load_source();
  void gen_markov_chain();
  void gen_mc_restart();
  void progress_bar(double percentage);

};

// Implementation
//i===============================================================================

// The order to call the methods is important
template <class GraphType>
void T_PPIN_Markov_chain_generator<GraphType>::run(double restart_rate, std::string odir, std::string sources_filename, std::string targets_filename, std::string graph_filename, std::string pathways_dir)
{

  m_restart_rate = restart_rate;
  m_odir = odir;
  m_sources_filename = sources_filename;
  m_targets_filename = targets_filename;
  m_graph_filename = graph_filename;
  m_pathways_dir = pathways_dir;

  map_proteins();
  load_ppi();
  load_augmentations();
  load_target();
  load_source();
  gen_markov_chain();
  gen_mc_restart();
}

template <class GraphType>
void T_PPIN_Markov_chain_generator<GraphType>::map_proteins()
{

  std::string protein1;
  std::string protein2;
  double weight;

  std::ifstream f_graph(m_graph_filename);
  std::ofstream f_protein_map(m_odir + "/map_protein_name_idx.txt");

  int idx=0;

  while(f_graph >> protein1 >> protein2 >> weight) {
	  m_proteins.insert(protein1);
	  m_proteins.insert(protein2);
  }

  for (std::set<std::string>::iterator i = m_proteins.begin(); i != m_proteins.end(); ++i) {
    m_protein_index_by_name.insert(std::pair<std::string, int>(*i, idx));
    m_protein_name_by_index.insert(std::pair<int, std::string>(idx, *i));
    f_protein_map << *i << "\t" << idx << "\n";
    idx++;
  }

  //Statistics
  std::cout << "Nodes:\t" << m_proteins.size() << "\n";
}


template <class GraphType>
void T_PPIN_Markov_chain_generator<GraphType>::load_ppi()
{

  // initialize the adjacency matrix to represent the ppi
  int len = m_proteins.size();
  m_ppi = std::vector<std::vector<double>>(len, std::vector<double>(len, 0));

  std::ifstream f_graph(m_graph_filename);
  std::string prot1, prot2;
  double weight;
  int i, j;

  while (f_graph >> prot1 >> prot2 >> weight) {
    i = m_protein_index_by_name[prot1];
    j = m_protein_index_by_name[prot2];

	// In case there are self-relations in the input file,
	// we don't want to use those
	//if (i == j)
		//continue;

	// It is important to define the format of the file very clearly, because
	// if a relation appears more than once with different weights the only weight
	// used will be the last one that appeared.
    m_ppi[i][j] = weight;
    m_ppi[j][i] = weight;
  }

  // Statistics
  int sum=0;
  for (i=0; i<len; ++i)
    for (j=0; j<len; ++j)
      sum+=m_ppi[i][j];

  std::cout << "Edges:\t" << sum << "\n";
}


template <class GraphType>
void T_PPIN_Markov_chain_generator<GraphType>::load_augmentations()
{
	std::vector<std::string> directed_types = {"activation", "inhibition", "phosphorylation", "dephosphorylation", "ubiquination"};

	std::string protein1, protein2, type;
	int prot1_idx, prot2_idx, sum=0;

	for (const auto& pathway_file_name : boost_fs::directory_iterator(m_pathways_dir)) {
		std::ifstream f_aug(pathway_file_name.path().string());

		while (f_aug >> protein1 >> protein2 >> type) {

			if (m_proteins.find(protein1) == m_proteins.end() || m_proteins.find(protein2) == m_proteins.end())
				continue;

			prot1_idx = m_protein_index_by_name[protein1];
			prot2_idx = m_protein_index_by_name[protein2];

			if (m_ppi[prot1_idx][prot2_idx] == 0)
				sum++;

			m_ppi[prot1_idx][prot2_idx] = 1;
			// If the type of the relation is undirected, add it in both directions
			if (std::find(directed_types.begin(), directed_types.end(), type) == directed_types.end())
				m_ppi[prot2_idx][prot1_idx] = 1;
		}
	}

	std::cout << "Edges from Pathways:\t" << sum << "\n";
}


template <class GraphType>
void T_PPIN_Markov_chain_generator<GraphType>::load_target()
{
  std::ifstream f_tar(m_targets_filename);
  std::string protein;
  int prot_idx, sum=0;

  while (f_tar >> protein) {
    sum++;

    // Checking if protein is in PPI
    if (m_proteins.find(protein) == m_proteins.end())
      continue;

    prot_idx = m_protein_index_by_name[protein];
    m_target.insert(prot_idx);
  }

  // Write to file
  std::ofstream f_out(m_odir + "/target_idx.txt");

  for (std::set<int>::iterator i = m_target.begin(); i != m_target.end(); i++)
    f_out << *i << "\n";

  f_out.close();

  // Statistics
  std::cout << "Target:\t" << m_target.size() << "\tout of " << sum << "\n";
}


template <class GraphType>
void T_PPIN_Markov_chain_generator<GraphType>::load_source()
{
  std::ifstream f_src(m_sources_filename);
  std::string protein;
  int prot_idx, sum=0;
  std::ofstream f_out_names(m_odir + "/source_names.txt");
  
  while (f_src >> protein) {
    sum++;

    // Checking if protein is in PPI
    if (m_proteins.find(protein) == m_proteins.end()) {
      // std::cerr << "Source " << protein << " not in list. Discarded." << std::endl;
      continue;
    }

    prot_idx = m_protein_index_by_name[protein];

    // Looking for protein in target set
    if (m_target.find(prot_idx) != m_target.end()) {
      // std::cerr << "Source " << protein << " is a target. Discarded." << std::endl;
      sum--;
      continue;
    }

    m_source.insert(prot_idx);
    f_out_names << protein << std::endl;
  }
  f_out_names.close();

  // Write to file
  std::ofstream f_out(m_odir + "/source_idx.txt");
  for (std::set<int>::iterator i = m_source.begin(); i != m_source.end(); i++) {
    f_out << *i << "\n";
  }
  f_out.close();

  // Statistics
  std::cout << "Source:\t" << m_source.size() << "\tout of " << sum << "\n";
}


// Generates the base Markov Chain with the absorbing states
template <class GraphType>
void T_PPIN_Markov_chain_generator<GraphType>::gen_markov_chain()
{
  std::ofstream f_out(m_odir + "/markov_chain.mcl");
  const int len = m_proteins.size();
  double sum=0;

  m_mc_base = m_ppi;

  // Create absorbing states
  // TODO - This can be made parallel easily with execution::par_unseq + foreach
  for (std::set<int>::iterator i=m_target.begin(); i!=m_target.end(); i++) {
    for (int j=0; j<len; j++) {
      m_mc_base[*i][j] = 0;
    }
    m_mc_base[*i][*i] = 1;
  }

  // Normalize matrix
  // TODO - This can be made parallel easily with execution::par_unseq + foreach
  for (int i=0; i<len; i++) {
    sum=0;
    for (int j=0; j<len; j++) sum += m_mc_base[i][j];
    for (int j=0; j<len; j++) m_mc_base[i][j] /= sum;
  }

  // Write to file
  f_out.precision(17);
  f_out << "discrete sparse\n" << len << "\n";
  for (int i=0; i<len; i++)
    for (int j=0; j<len; j++)
      if (m_mc_base[i][j] != 0)
        f_out << i << "\t" << j << "\t" << m_mc_base[i][j] << "\n";
  f_out << "stop\n" << *m_source.begin() << "\n";
}


// Generates the Markov Chains with restart embed
template <class GraphType>
void T_PPIN_Markov_chain_generator<GraphType>::gen_mc_restart()
{
  const int len = m_proteins.size();
  std::string fname;
  std::vector<std::vector<double>> mc_tmp;
  int n_iter=0;

  std::cout << "\nGenerating Markov chains...\n";

  // Iterate through all the sources
  // TODO - This can be made parallel easily with execution::par_unseq + foreach
  for (std::set<int>::iterator src=m_source.begin(); src!=m_source.end(); src++) {

    // Show progress
    n_iter++;
    progress_bar((double)n_iter/(double)m_source.size());

	// Start with the base markov chain
    mc_tmp = m_mc_base;

	// Remove all interactions with all other sources
	/*for (auto src2=m_source.begin(); src2 != m_source.end(); src2++) {
		if (src2 == src)
			continue;

		for (int i = 0; i < len; i++) {
			mc_tmp[i][*src2] = 0;
			mc_tmp[*src2][i] = 0;
		}
	}*/

    // Configure restart keeping the absorbing states
	// TODO - This can be made parallel easily with execution::par_unseq + foreach
    for (int i=0; i<len; i++) {
      if (m_target.find(i) != m_target.end()) continue;
      for (int j=0; j<len; j++) mc_tmp[i][j] *= (1 - m_restart_rate);
      mc_tmp[i][*src] += m_restart_rate;
    }

    // Print to file
    fname = m_odir + "/mcr_" + std::to_string(*src) + ".mcl";
    std::ofstream f_out(fname);
    f_out.precision(17);

    f_out << "discrete sparse\n" << len << "\n";
    for (int i=0; i<len; i++)
      for (int j=0; j<len; j++)
        if (mc_tmp[i][j] != 0)
          f_out << i << "\t" << j << "\t" << mc_tmp[i][j] << "\n";
    f_out << "stop\n" << *src << "\n";

    // Free memory
    mc_tmp.clear();

  }

  std::cout << "\n\n";
}


template <class GraphType>
void T_PPIN_Markov_chain_generator<GraphType>::progress_bar(double percentage)
{
  int val = (int) (percentage * 100), lpad = (int) (percentage * 60), rpad = 60 - lpad;
  printf ("\r%3d%% [%.*s%*s]", val, lpad, "||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||", rpad, "");
  fflush (stdout);

}

#endif
