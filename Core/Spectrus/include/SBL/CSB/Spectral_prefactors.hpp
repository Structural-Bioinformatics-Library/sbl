// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Edoardo Sarti  <edoardo.sarti@inria.fr>
//                
//               

#ifndef _SBL_SPECTRUS_HPP_
#define _SBL_SPECTRUS_HPP_

#include <iostream>
#include <eigen3/Eigen/Core>
#include <boost/program_options.hpp>

#include <boost/random.hpp>
#include <boost/random/normal_distribution.hpp>

#include <SBL/CSB/Cluster_engine_spectral_clustering.hpp>

class T_Spectral_prefactor{
  
public:

  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>     Matrix_sample;
  typedef T_Spectral_clustering<SC_graph_type> Spectral_clust;

  Matrix_sample sample_coords;
  SC_graph_type m_g;
  std::vector< Eigen::VectorXd >  m_unit_vecs_Rk; // points/unit vectors to be clustered


  T_Spectral_prefactor() : {}

  // Generate uniform sample on d-sphere
  void d_muller(unsigned dim, unsigned npoints, const Matrix_sample& sample_coords);

  void compute_prefactors();
}


void T_Spectral_prefactor::d_muller(unsigned dim, unsigned npoints, const Matrix_sample& sample_coords)
{
  boost::mt19937 rng; // I don't seed it on purpouse (it's not relevant)
  boost::normal_distribution<> nd(0.0, 1.0);
  boost::variate_generator<boost::mt19937&, boost::normal_distribution<> > var_nor(rng, nd);

  double g[dim] = {0.};
  sample_coords = Matrix_sample::Zero(dim, npoints);

  for (unsigned i = 0; i < npoints; i++) {
    for (unsigned j = 0; j < dim; j++) {
      g[j] = var_nor();
    }
    double d = pow(CGAL::squared_distance(g), 0.5);
    
    for (unsigned j = 0; j < dim; j++) {
      sample_coords(j, i) = g[j]/d;
    }
  }
}

void T_Spectral_prefactor::compute_prefactors()
{
  K_means_Sd km;

  for (unsigned k = 2; k < 401; k++)
  {

    m_unit_vecs_Rk.resize(sample_coords.cols); // resize: reserve + set size to n
    for (unsigned i = 0; i < ; i++) {
      m_unit_vecs_Rk[i] = sample_coords.col(i);
    }

    std::vector<std::size_t> clusters;// for each point: index of its cluster
    km(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end(), std::back_inserter(clusters));

    std::vector<typename K_means_Sd::Center_of_mass> centers;
    km.get_centers_of_mass(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end(), // points to be added
	  		 clusters.begin(), clusters.end(), // indices for clusters
	  		 std::back_inserter(centers)); // results

    double score =  km.get_score(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end(),
			       centers, clusters);

    std::cout << "Number of clusters: " << k << "\t\tScore: " << score << std::endl;

  }

}

