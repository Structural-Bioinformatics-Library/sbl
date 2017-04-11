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
#ifndef _SBL_CADS_VI_COMPUTER_HPP_
#define _SBL_CADS_VI_COMPUTER_HPP_


/**
   \file VI_computer.hpp

   \brief Defines a templated functor to compute the so called Variation of Infromation (or VI) between two clusterings (Meila, 2003).  

   \author Frederic Cazals, Romain Tetley

   \details 

   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#include <math.h> //log

namespace SBL
{
  namespace CADS
  {

    template <class Clustering>
    class T_VI_computer;

    template <class Clustering>
    class T_VI_computer
    {
    public:

      typedef typename Clustering::value_type Cluster;

    public:

      inline double operator()(const Clustering& C1, const Clustering& C2) const;

    private:

      inline double compute_associated_entropy(const Clustering& C) const;

      inline double compute_mutual_information(const Clustering& C1, const Clustering& C2) const;

      inline double compute_intersection_size(const Cluster& c1, const Cluster& c2) const;

    };//end class T_VI_computer

    //Implementation

    template <class Clustering>
    double
    T_VI_computer<Clustering>::
    operator()(const Clustering& C1, const Clustering& C2) const
    {
      double H_C1 = compute_associated_entropy(C1);
      double H_C2 = compute_associated_entropy(C2);
      double I_C1_C2 = compute_mutual_information(C1, C2);

      return H_C1 + H_C2 - 2 * I_C1_C2;
    }

    template <class Clustering>
    double
    T_VI_computer<Clustering>::
    compute_associated_entropy(const Clustering& C) const
    {
      double data_set_size = 0;
      double associated_entropy = 0;

      for(typename Clustering::const_iterator it = C.begin();
          it != C.end();
          it++)
        data_set_size += it->size();


      for(typename Clustering::const_iterator it = C.begin();
          it != C.end();
          it++)
        {
          double P_cluster = (it->size() / data_set_size);
          associated_entropy -= P_cluster * std::log(P_cluster); 
        }
        
      return associated_entropy;
    }

    template <class Clustering>
    double
    T_VI_computer<Clustering>::
    compute_mutual_information(const Clustering& C1, const Clustering& C2) const
    {
      double data_set_size = 0;
      double mutual_information = 0;

      // Both clusterings are on the same data set
      for(typename Clustering::const_iterator it = C1.begin();
          it != C1.end();
          it++)
        data_set_size += it->size();

      for(typename Clustering::const_iterator it = C1.begin();
          it != C1.end();
          it++)
        {
          for(typename Clustering::const_iterator jt = C2.begin();
              jt != C2.end();
              jt++)
            {
              double P_both_clusters = this->compute_intersection_size(*it, *jt) / data_set_size;
              double P_cluster_1 = it->size() / data_set_size;
              double P_cluster_2 = jt->size() / data_set_size;
              if(P_both_clusters == 0) continue;
              mutual_information += (P_both_clusters * std::log(P_both_clusters / (P_cluster_1 * P_cluster_2)));
            }
        }

      return mutual_information;
    }

    template <class Clustering>
    double
    T_VI_computer<Clustering>::
    compute_intersection_size(const Cluster& c1, const Cluster& c2) const
    {
      double intersection_size = 0;
      for(typename Cluster::const_iterator it = c1.begin();
          it != c1.end();
          it++)
        for(typename Cluster::const_iterator jt = c2.begin();
            jt != c2.end();
            jt++)
          if(*it == *jt) {intersection_size += 1; break; }

      return intersection_size;
    }

  }//end namespace CADS
  
}//end namespace SBL

#endif
