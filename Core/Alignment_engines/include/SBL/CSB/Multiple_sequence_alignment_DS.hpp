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
// Author(s)     : Frédéric Cazals
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _SBL_CSB_MULTIPLE_SEQUENCE_ALIGNMENT_DS_HPP_
#define _SBL_CSB_MULTIPLE_SEQUENCE_ALIGNMENT_DS_HPP_

#include <iostream>

#include <map>
#include <vector>
#include <array>
#include <regex>

#include <fstream>

namespace SBL
{
  namespace CSB
  {
    /*
    Code to parse Fasta files containing aligned sequences
    parser works in two modes :
    - the number of sequences and their length is known, in which case the parser enforces that the file contains the correct number of sequences of correct size
    - the number of sequences and their length is unknown in which case the parser enforces that all sequences all have the same size as the first sequence of the file

    The parser is parametrized by 3 classes :
    SeqName: type used to represent the sequence, typically a string
    Score: score per column, typically a float/double
    UnitRep: type used to represent the units: string (Arginine), letter (K), etc


    UnitRep must holds :
    - the type `Unit` used to represent each unit in the vectors
    - a regex that matches each token that correspond to a Unit
    - a function `to_unit` that takes a token (a string) and returns a Unit

    */
    template <class SeqName, class UnitRep, class Score>
    class T_Multiple_sequence_alignment_DS;

    template <class SeqName, class UnitRep, class Score>
    class T_Multiple_sequence_alignment_DS
    {
    protected:
      typedef std::map<SeqName, unsigned> Sequence_to_index_map;
      typedef std::vector<SeqName> Index_to_sequence_vec;
      typedef typename UnitRep::Unit Unit_type;
      typedef std::vector<Unit_type> Row_type;
      typedef std::vector<Row_type> MSA_type;

      // map a sequence name to the index  of its row in the MSA; indices from 0..n-1
      Sequence_to_index_map m_seq_to_index;
      Index_to_sequence_vec v_index_to_map;

      // 2D array representing the MSA: indices from 0..n-1 and 0..m-1
      MSA_type m_MSA;

      // https://en.cppreference.com/w/cpp/regex/regex_token_iterator
      // https://en.cppreference.com/w/cpp/regex
      // Dico of regex to split an input string
      std::regex m_rgx;

      unsigned nb_sequence;
      unsigned length_sequence;

    public:
      // Silly constructor to show how to allocate data structures dynamically
      // https://stackoverflow.com/questions/71817529/how-to-dynamically-allocate-a-2d-stdarray-in-c-or-why-i-should-not-use-it
      T_Multiple_sequence_alignment_DS(unsigned n, unsigned m)
      {
        nb_sequence = n;
        length_sequence = m;
        // prepare DS to accommodate
        v_index_to_map.resize(n);
        m_MSA.resize(n);
        for (auto &row : m_MSA)
          row.resize(m);
        
        m_rgx = UnitRep::m_rgx;
      }

      T_Multiple_sequence_alignment_DS() {
        nb_sequence = 0;
        length_sequence = 0;

        m_rgx = UnitRep::m_rgx;
      }

      // Load the MSA from a file
      void load(std::string fname);

      // Print the MSA
      void print();

    };

    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>
    ::load(std::string fname)
    {
      std::ifstream ifs(fname);

      unsigned sequence_index {0};
      unsigned unit_index {0};

      bool sequence_length_known = (length_sequence != 0);
      bool nb_sequence_known = (nb_sequence != 0);

      for (std::string line ; std::getline(ifs,line);){
        if (line[0] == '>'){ // name line
          SeqName name = line.substr(1);
          if (nb_sequence_known){
            if (sequence_index >= nb_sequence){
              std::cout << "Too much sequences were found in MSA file\n";
              exit(0);
            }
            v_index_to_map[sequence_index] = name;
          }
          else {
            v_index_to_map.push_back(name);
            m_MSA.push_back(Row_type());
            if (sequence_length_known){
              m_MSA[sequence_index].resize(length_sequence);
            }
          }
          m_seq_to_index[name] = sequence_index;

          if(!sequence_length_known && (sequence_index == 1)){
            if (unit_index == 0){
              std::cout << "First sequence is empty\n";
              exit(0);
            }

            // after the first line, we know the length of the sequences
            // we can resize all the vectors accordingly
            sequence_length_known = true;
            length_sequence = unit_index;
            for (auto &row : m_MSA)
              row.resize(length_sequence);
          }
          if (sequence_length_known && sequence_index != 0 && unit_index<length_sequence){
            std::cout << " sequence of index " << sequence_index-1 << " is too short\n";
            exit(0);
          }
          ++sequence_index;
          unit_index = 0;
        }
        else { // sequence line
          std::sregex_token_iterator itb(line.begin(), line.end(), m_rgx);
          std::sregex_token_iterator ite;
          for (; itb != ite; ++itb)
          {
            if (sequence_length_known){
              if (unit_index >= length_sequence){
                std::cout << " sequence of index " << sequence_index-1 << " is too long\n";
                exit(0);
              }
              m_MSA[sequence_index-1][unit_index] = UnitRep::to_unit((*itb).str());
            }
            else {
              m_MSA[sequence_index-1].push_back(UnitRep::to_unit((*itb).str()));
            }
            
            ++unit_index;
          }
          
        }

      }
      if (sequence_index == 0){
        std::cout << "no sequences found\n";
        exit(0);
      }
      if (sequence_index == 1){
        std::cout << "only one sequence found\n";
        exit(0);
      }
      if (unit_index<length_sequence){
          std::cout << " sequence of index " << sequence_index-1 << " is too short\n";
          exit(0);
        }
      if (nb_sequence_known && sequence_index!=nb_sequence){
        std::cout << "not enough sequences\n";
        exit(0);
      }
      if (!nb_sequence_known){
        nb_sequence = sequence_index;
      }
    }

    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>
    ::print()
    {
      for(unsigned i = 0; i< m_MSA.size() ; ++i){
        std::cout << v_index_to_map[i] << "\n";
        for (Unit_type unit : m_MSA[i]){
          std::cout << unit;
        }
        std::cout << "\n";
      }
    }

 } // end namespace CSB
} // end namespace SBL

#endif
