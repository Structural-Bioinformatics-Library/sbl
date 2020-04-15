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
#ifndef _SBL_CADS_SOLUTION_SPACE_PROPERTY_COMPUTERS_HPP_
#define _SBL_CADS_SOLUTION_SPACE_PROPERTY_COMPUTERS_HPP_

/**
   \file Solution_space_property_computers.hpp

   \brief Classes designed to represent the solution space of our algorithm and how to compute the properties which determine if our stop condition is met.  

   \author Frederic Cazals, Romain Tetley

   \details 

   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

namespace SBL
{
  namespace CADS
  {

    struct D_Solution;
    
    class Maximum_spanning_tree_property;

    template <class Dummy>
    class T_Random_spanning_tree_property;

    

      /**
	 \sbl_add_package_internal_class{D_family_matching, 
	 \class D_Solution
	 \brief The solution space for the Maximum Spanning tree algorithm.       
	 }
      */   
    
    struct D_Solution
    {
      
      //! \name Attributes
      //! @{
      
    public:
      
      //! The number of meta-clusters
      unsigned              K;
      
      //! The diameter of the solution (by parameter)
      unsigned              D;
      
      //! The score of the solution
      int                   score;
      
      //! The sizes of each individual meta cluster
      std::vector<unsigned> meta_cluster_sizes;
      
      //! @}
      //! \name Constructors
      //! @{
      
    public:
      
      //! The individual D_Solution is always initialized with a score = -1
      D_Solution(){this->score = -1; };

      //! Initialization from given parameters
      D_Solution(unsigned K, unsigned D, int score, std::vector<unsigned> meta_cluster_sizes) : K(K), D(D), score(score), meta_cluster_sizes(meta_cluster_sizes) {};

      //! @}
      //! \name Operator
      //! @{
      
    public:
      
      inline bool operator<(const D_Solution& sol)const{return this->score < sol.score; } 
      
      inline unsigned get_num_meta_clusters() {return this->K; }

      //! @}
      //! \name Internal functions
      //! @{
      
    public:

      //! This function is needed for the cases where the solution space is a unique D solution
      void update_solution(unsigned K, unsigned D, int score, std::vector<unsigned> sizes)
      {
        this->K = K;
        this->D = D;
        this->score = score;
        this->meta_cluster_sizes = sizes;
      };
      
      //! @}
      //! \name Serialization
      //! @{
      
      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
      {
        ar & boost::serialization::make_nvp("k_value", K);
        ar & boost::serialization::make_nvp("solution_diameter", D);
        ar & boost::serialization::make_nvp("score", score);
        ar & boost::serialization::make_nvp("meta_cluster_sizes", meta_cluster_sizes);
      }
      
      //! @}
      
    };//end struct D_Solution
    
    
    
    /**
       \sbl_add_package_internal_class{D_family_matching, 
       \class Maximum_spanning_tree_property
       \brief The solution space for the maximum spanning tree algorithm.       
       }
    */   

    class Maximum_spanning_tree_property
    {
  
    public:
      
      //typedef for the other classes (here the solution space is a unique D_Solution
      typedef D_Solution Solution_space;
      
    public:

      //! \name Functor
      //! @{
      

      //! A functor to decide wether we have met our stop condition
      bool operator()(Solution_space s){return s.score > 0;  }
      
      //! @}
      //! \name Command line options
      //! @{

    public:

      //! The program options depend on the solution space, so it is mandatory that
      //! each of the property computers have an add_options function (even
      //! if in this case we do not add any options).
      boost::program_options::options_description add_options(void)const
      {
        boost::program_options::options_description options;
        return options;
      };
  
      //! @}
      
    };//end class Maximum_spanning_tree_property        
    
    
    /**
       \sbl_add_package_internal_class{D_family_matching, 
       \class T_Random_spanning_tree_property
       \brief The solution space for the random spanning tree algorithm.     
       \param Dummy We use a dummy template in order to be allowed to initialize any static parameters in this file.
       }
    */   
    
    template <class Dummy = void>
    class T_Random_spanning_tree_property
    {
    public:
      
      // a vector of D solutions for the solution space
      typedef std::vector<D_Solution> D_Solutions;
      
      // Here the solution space is slightly more complicated and requires its own class
      struct Solution_space
      {
        // We record the best solution
        D_Solution best_solution;
        
        // We record the other ones (for the purpose of statistics)
        D_Solutions other_solutions;
        
        // It is useful to have the divergences at each time (for statistics)
        std::vector<unsigned> epsilon_divergences;


        inline unsigned get_num_meta_clusters() {return this->best_solution.get_num_meta_clusters(); }


        // Serialization
        template <class Archive>
        inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
        {
          ar & boost::serialization::make_nvp("best_solution", best_solution);
          ar & boost::serialization::make_nvp("other_solutions", other_solutions);
          ar & boost::serialization::make_nvp("divergences", epsilon_divergences);
        };

        void update_solution(D_Solution& new_solution)
        {
          if(new_solution.score > this->best_solution.score)
            {
              if(!this->other_solutions.empty()) this->other_solutions.push_back(this->best_solution);
              this->best_solution = new_solution;
            }
          else
            this->other_solutions.push_back(new_solution);
          
          // Make sure the other solutions are sorted in increasing order
          std::sort(this->other_solutions.begin(), this->other_solutions.end());
        };

        // We need this function to update the solution space (and carry out further computations if needed)
        void update_solution(unsigned K, unsigned D, int score, std::vector<unsigned> sizes)
        {
          D_Solution new_solution(K, D, score, sizes);
          this->update_solution(new_solution); 
          // if(new_solution.score > this->best_solution.score)
          //   {
          //     if(!this->other_solutions.empty()) this->other_solutions.push_back(this->best_solution);
          //     this->best_solution = new_solution;
          //   }
          // else
          //   this->other_solutions.push_back(new_solution);
          
          // // Make sure the other solutions are sorted in increasing order
          // std::sort(this->other_solutions.begin(), this->other_solutions.end());
        };
        
        // Just for the purpose of adding divergences in the correct order (before sorting the solution space)
        void add_divergence(unsigned epsilon)
        {
          this->epsilon_divergences.push_back(epsilon);
        };
        
        
      };
      
      //! \name Attributes
      //! @{
      
    private:
      
      static double s_epsilon;
      
      static std::size_t s_p;
      
      static unsigned s_num_iter;

      //! @}
      //! \name Functor
      //! @{
  
    public:

      //! A functor to determine whether the stop condition is met. 
      bool operator()(Solution_space& s)
      {
        if(s.other_solutions.size() < this->s_p - 1) return false;
        
        //We want to compare the score of the p greatest elements
        unsigned s_index = s.other_solutions.size() - this->s_p + 1;
        s.add_divergence((s.best_solution.score - s.other_solutions[s_index].score));
        
        if(s.other_solutions.size() > s_num_iter - 1)
          {
            std::cout << "Solution has not converged after" << s_num_iter
                      << " iterations. Current divergence: "
                      << (s.best_solution.score - s.other_solutions[s_index].score)
                      << std::endl;
            return true;
          }
        
        return ((s.best_solution.score - s.other_solutions[s_index].score) <= this->s_epsilon);
      }
      
      //! @}
      //! \name Command line options
      //! @{
      
    public:
      
      //! In this case we need propgram options to parameterize when the
      //! Stop condition is met. 
      boost::program_options::options_description add_options(void)const
      {
        boost::program_options::options_description options;
        
        options.add_options()
          
          ("epsilon",
           boost::program_options::value<double>(&this->s_epsilon)->default_value(1),
           "Threshold for the stop condition: the p best scores have to have a maximum difference within epsilon.")
          
          ("p_scores",
           boost::program_options::value<std::size_t>(&this->s_p)->default_value(2),
           "The number of scores to consider for the stop condition.")
          
          ("num-iterations",
           boost::program_options::value<unsigned>(&this->s_num_iter)->default_value(1000),
           "The maximum number of iterations before halting the algorithm.")
          ;
        
        return options;
      };
      
      //! @}
  
    };//end class T_Random_spanning_tree_property

    //static initializations
    template <class Dummy>
    double T_Random_spanning_tree_property<Dummy>::s_epsilon = 1;

    template <class Dummy>
    std::size_t T_Random_spanning_tree_property<Dummy>::s_p = 2;

    template <class Dummy>
    unsigned T_Random_spanning_tree_property<Dummy>::s_num_iter = 1000;
    
    typedef T_Random_spanning_tree_property<> Random_spanning_tree_property;

  }//end namespace CADS
}//end namespace SBL
#endif
