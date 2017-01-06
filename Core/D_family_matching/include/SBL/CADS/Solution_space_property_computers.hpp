// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//  
#ifndef _SOLUTION_SPACE_PROPERTY_COMPUTERS_HPP_
#define _SOLUTION_SPACE_PROPERTY_COMPUTERS_HPP_
      

class Maximum_spanning_tree_property
{
  
public:
  
  struct D_Solution
  {
  public:
    
    unsigned              K;
    unsigned              D;
    int                   score;
    std::vector<unsigned> meta_cluster_sizes;

    bool operator<(const D_Solution& sol){return this->score < sol.score; } 

    D_Solution(){this->score = -1; };

    void update_solution(unsigned K, unsigned D, int score, std::vector<unsigned> sizes)
    {
      this->K = K;
      this->D = D;
      this->score = score;
      this->meta_cluster_sizes = sizes;
    };
    
    template <class Archive>
    inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("k_value", K);
      ar & boost::serialization::make_nvp("solution_diameter", D);
      ar & boost::serialization::make_nvp("score", score);
      ar & boost::serialization::make_nvp("meta_cluster_sizes", meta_cluster_sizes);
    }
  };

  typedef D_Solution Solution_space;
  
public:
  
  bool operator()(Solution_space s){return s.score > 0;  }

  
  boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options;
    return options;
  };
  
  
};

template <class Dummy = void>
class T_Random_spanning_tree_property
{
public:
  
  struct D_Solution
  {
    unsigned              m_K;
    unsigned              m_D;
    int                   m_score;
    std::vector<unsigned> m_meta_cluster_sizes;
    
    D_Solution() {};

    D_Solution(unsigned K, unsigned D, int score, std::vector<unsigned> meta_cluster_sizes) : m_K(K), m_D(D), m_score(score), m_meta_cluster_sizes(meta_cluster_sizes) {};

    bool operator<(D_Solution sol){return this->m_score < sol.m_score; } 
    
    template <class Archive>
    inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("k_value", m_K);
      ar & boost::serialization::make_nvp("solution_diameter", m_D);
      ar & boost::serialization::make_nvp("score", m_score);
      ar & boost::serialization::make_nvp("meta_cluster_sizes", m_meta_cluster_sizes);
    }
  };

  typedef std::vector<D_Solution> D_Solutions;

  struct Solution_space
  {
    D_Solution best_solution;
    D_Solutions other_solutions;
    std::vector<unsigned> epsilon_divergences;
    
    template <class Archive>
    inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("best_solution", best_solution);
      ar & boost::serialization::make_nvp("other_solutions", other_solutions);
      ar & boost::serialization::make_nvp("divergences", epsilon_divergences);
    };

    void update_solution(unsigned K, unsigned D, int score, std::vector<unsigned> sizes)
    {
      D_Solution new_solution(K, D, score, sizes);
      if(new_solution.m_score > this->best_solution.m_score)
	{
	  if(!this->other_solutions.empty()) this->other_solutions.push_back(this->best_solution);
	  this->best_solution = new_solution;
	}
      else
	this->other_solutions.push_back(new_solution);
      
      // Make sure the other solutions are sorted in increasing order
      std::sort(this->other_solutions.begin(), this->other_solutions.end());
    };

    void add_divergence(unsigned epsilon)
    {
      this->epsilon_divergences.push_back(epsilon);
    };

    
  };


private:

  static double s_epsilon;

  static int s_p;

  static unsigned s_num_iter;
  
public:

  bool operator()(Solution_space& s)
  {
    if(s.other_solutions.size() < this->s_p - 1) return false;

    //We want to compare the score of the p greatest elements
    unsigned s_index = s.other_solutions.size() - this->s_p + 1;
    s.add_divergence((s.best_solution.m_score - s.other_solutions[s_index].m_score));
    
    if(s.other_solutions.size() > s_num_iter - 1)
      {
	std::cout << "Solution has not converged after" << s_num_iter
		  << " iterations. Current divergence: "
		  << (s.best_solution.m_score - s.other_solutions[s_index].m_score)
		  << std::endl;
	return true;
      }
       
    return ((s.best_solution.m_score - s.other_solutions[s_index].m_score) <= this->s_epsilon);
  }

  
  boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options;

    options.add_options()

      ("epsilon",
       boost::program_options::value<double>(&this->s_epsilon)->default_value(1),
       "Threshold for the stop condition: the p best scores have to have a maximum difference within epsilon.")
      
      ("p_scores",
       boost::program_options::value<int>(&this->s_p)->default_value(2),
       "The number of scores to consider for the stop condition.")

      ("num-iterations",
       boost::program_options::value<unsigned>(&this->s_num_iter)->default_value(1000),
       "The maximum number of iterations before halting the algorithm.")
      ;
    
    return options;
  };
  
  
};

template <class Dummy>
double T_Random_spanning_tree_property<Dummy>::s_epsilon = 1;

template <class Dummy>
int T_Random_spanning_tree_property<Dummy>::s_p = 2;

template <class Dummy>
unsigned T_Random_spanning_tree_property<Dummy>::s_num_iter = 1000;

typedef T_Random_spanning_tree_property<> Random_spanning_tree_property;

#endif
