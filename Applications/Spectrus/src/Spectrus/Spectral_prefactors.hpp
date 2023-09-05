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

//#ifndef _SBL_SPECTRUS_HPP_
//#define _SBL_SPECTRUS_HPP_

#include <iostream>
#include <eigen3/Eigen/Core>
#include <boost/program_options.hpp>

#include <boost/random.hpp>
#include <boost/random/normal_distribution.hpp>

#include <CGAL/Kd_tree.h>
//#include <CGAL/Fuzzy_sphere.h>
//#include <CGAL/Fuzzy_iso_box.h>
#include <CGAL/Search_traits_d.h>
#include <CGAL/Search_traits.h>
#include <CGAL/Fuzzy_sphere.h>

#include <SBL/CSB/Cluster_engine_spectral_clustering.hpp>

class Spectral_prefactor{
  
public:

  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>     Matrix_sample;
  typedef T_Spectral_clustering<SC_graph_type> Spectral_clust;

  //Matrix_sample sample_coords;
  //SC_graph_type m_g;
  //std::vector< Eigen::VectorXd >  m_unit_vecs_Rk; // points/unit vectors to be clustered


  //Spectral_prefactor() : {};

  // Generate uniform sample on d-sphere
  void d_muller(unsigned dim, unsigned npoints, Matrix_sample& sample_coords);

  void compute_prefactors();
};


void Spectral_prefactor::d_muller(unsigned dim, unsigned npoints, Matrix_sample& sample_coords)
{
  boost::mt19937 rng; // I don't seed it on purpouse (it's not relevant)
  boost::normal_distribution<> nd(0.0, 1.0);
  boost::variate_generator<boost::mt19937&, boost::normal_distribution<> > var_nor(rng, nd);

  double g[dim];
  double sqd;
  sample_coords = Matrix_sample::Zero(dim, npoints);

  for (unsigned i = 0; i < npoints; i++) {
    sqd = 0;
    for (unsigned j = 0; j < dim; j++) {
      g[j] = var_nor();
      sqd += g[j]*g[j];
    }
    double d = pow(sqd, 0.5);
    
    for (unsigned j = 0; j < dim; j++) {
      sample_coords(j, i) = g[j]/d;
    }
  }
}

void Spectral_prefactor::compute_prefactors()
{
  K_means_Sd km;
  km.set_mode("plusplus");
  Matrix_sample sample_coords;
  std::vector< Eigen::VectorXd >  m_unit_vecs_Rk;
  unsigned npoints = 1000;

  for (unsigned k = 2; k < 401; k++)
  {
    km.set_k(k);
    std::cout << "K = " << k << std::endl; 
    d_muller(k, npoints, sample_coords);
    m_unit_vecs_Rk.resize(sample_coords.cols()); // resize: reserve + set size to n
    for (unsigned i = 0; i < sample_coords.cols(); i++) {
      //std::cout << "i = " << i << std::endl;
      m_unit_vecs_Rk[i] = sample_coords.col(i);
    }

    std::cout << "kmeans model" << std::endl;
    std::vector<std::size_t> clusters;// for each point: index of its cluster
    km(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end(), std::back_inserter(clusters));

    std::cout << "kmeans get centers" << std::endl;
    std::vector<typename K_means_Sd::Center_of_mass> centers;
    km.get_centers_of_mass(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end(), // points to be added
	  		 std::back_inserter(centers)); // results

    std::cout << "kmeans get av dist" << std::endl;
    double score =  km.get_ave_ratio_distances_NN1_NN2(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end(), centers);

    std::cout << "Number of clusters: " << k << "\t\tScore: " << score << std::endl;

  }

}

//#endif