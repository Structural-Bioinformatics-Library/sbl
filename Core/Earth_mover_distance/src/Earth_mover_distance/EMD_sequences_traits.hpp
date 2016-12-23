// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Simon Marillet <simon.marillet@inria.fr>
//                
//
#ifndef _EMD_SEQUENCES_TRAITS_HPP_
#define _EMD_SEQUENCES_TRAITS_HPP_

#include <boost/algorithm/string.hpp>
#include <SBL/CADS/Earth_mover_distance_vertices_accessor_vector.hpp>
#include <SBL/CSB/Alignment_engine_sequences_seqan.hpp>
#include "EMD_sequences_custom_scoring_matrices.hpp"
#include "Sequences_loader.hpp"


template <class NT>
class T_EMD_sequences_traits
{
public:

  typedef SBL::Models::T_Sequences_loader<NT>                                       Sequences_loader;
  
  typedef SBL::CADS::T_Earth_mover_distance_vertices_accessor_vector<unsigned, NT>  EMD_vertices_accessor;

  class EMD_distance
  {
  public:
    
    typedef NT        FT;
    
    typedef unsigned  Point;

    typedef SBL::CSB::T_Alignment_engine_sequences_seqan<Sequence>  Aligner;
  
  private:
    
    static std::vector<std::vector<FT> > s_distances;
    
  public:
      
    template <class Clonotypes>
    static inline void initialize_distances(const Clonotypes& clono1, const Clonotypes& clono2, const std::string& sequence_type)
    {
      EMD_distance::s_distances = std::vector<std::vector<FT> >(clono1.size(), std::vector<FT>(clono2.size(), 0));
      for (unsigned i = 0; i < clono1.size(); i++)
    	{
    	  std::string seq1 = clono1[i][5];
    	  for (unsigned j = 0; j <clono2.size(); j++)
    	    {	  
    	      double dist = 0 ;
    	      std::string seq2 = clono2[j][5];
    	      if(sequence_type == "nt")
    		dist = EMD_distance::align_and_score_nt(seq1, seq2);
    	      else if (sequence_type == "aa")
    		dist = EMD_distance::align_and_score_aa(seq1, seq2);
    	      else
    		{
    		  std::cerr << "Distance::Distance() Error: unknown sequence type: "
    			    << sequence_type << std::endl;
    		  exit(EXIT_FAILURE);
    		}
    	      EMD_distance::s_distances[i][j] = -dist;
    	    }
    	}
    }
    inline FT operator()(const Point& p, const Point& q)const 
    {
      return EMD_distance::s_distances[p][q];
    }

  private:
    
    static FT align_and_score_nt(const std::string & s1, const std::string & s2)
    {
      Sequence seq1, seq2;
      seq1.reserve(s1.size());
      seq2.reserve(s2.size());
      for (unsigned i = 0 ; i < s1.size(); i++)
	seq1.push_back(Alignment_item(s1[i]));
      for (unsigned i = 0 ; i < s2.size(); i++)
	seq2.push_back(Alignment_item(s2[i]));
  
      Aligner aligner(seq1, seq2);
      aligner.set_substitution_matrix(nt_scoring_matrix);
      aligner.get_aligner().set_gap_open_score(-2);
      aligner.get_aligner().set_gap_extend_score(-1);
      aligner.align();

      return aligner.get_score();
    }


    static FT align_and_score_aa(const std::string & s1, const std::string & s2)
    {
      Sequence seq1, seq2;
      seq1.reserve(s1.size());
      seq2.reserve(s2.size());
      for (unsigned i = 0 ; i < s1.size(); i++)
	seq1.push_back(Alignment_item(s1[i]));
      for (unsigned i = 0 ; i < s2.size(); i++)
	seq2.push_back(Alignment_item(s2[i]));
  
      Aligner aligner(seq1, seq2);
      aligner.set_substitution_matrix(aa_scoring_matrix);
      aligner.get_aligner().set_gap_open_score(-2);
      aligner.get_aligner().set_gap_extend_score(-1);
      aligner.align();
  
      return aligner.get_score();
    }
  };

};//end class EMD_traits


template <class FT>
std::vector<std::vector<FT> > T_EMD_sequences_traits<FT>::EMD_distance::s_distances;

#endif
