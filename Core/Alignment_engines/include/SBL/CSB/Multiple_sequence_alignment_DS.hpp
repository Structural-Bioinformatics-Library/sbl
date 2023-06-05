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

#include <map>
#include <vector>
#include <array>
#include <regex>

namespace SBL
{
  namespace CSB
  {
    // SeqName: type used to represent the sequence, typically a string
    // Unit: type used to represent the units: string (Arginine), letter (K), etc
    // Score: score per column, typically a float/double
    template <class SeqName, class UnitRep, class Score>
    class T_Multiple_sequence_alignment_DS;

    enum Split_mode
    {
      By_letter,
      By_triple
    };

    template <class SeqName, class UnitRep, class Score>
    class T_Multiple_sequence_alignment_DS
    {
    protected:
      typedef std::map<SeqName, unsigned> Sequence_to_index_map;

      typedef std::vector<UnitRep> Row_type;
      typedef std::vector<Row_type> MSA_type;

      // map a sequence name to the index  of its row in the MSA; indices from 0..n-1
      Sequence_to_index_map m_seq_to_index;

      // 2D array representing the MSA: indices from 0..n-1 and 0..m-1
      MSA_type m_MSA;

      // https://en.cppreference.com/w/cpp/regex/regex_token_iterator
      // https://en.cppreference.com/w/cpp/regex
      // Dico of regex to split an input string
      std::regex m_rgx_1;
      std::regex m_rgx_3;

    public:
      // Silly constructor to show how to allocate data structures dynamically
      // https://stackoverflow.com/questions/71817529/how-to-dynamically-allocate-a-2d-stdarray-in-c-or-why-i-should-not-use-it
      T_Multiple_sequence_alignment_DS(unsigned n, unsigned m)
      {
        // prepare DS to accommodate
        m_MSA.resize(n);
        for (auto &row : m_MSA)
          row.resize(m);

        m_rgx_1 = std::regex("(\\w)");
        m_rgx_3 = std::regex("([\\w]{3})");
        // std::regex rgx("(\\w\\w\\w)");
      }

      // Load the MSA from a file
      void load(std::string fname)
      {
        std::string test = "ABCDEFGHIJ";

        std::sregex_token_iterator itb(test.begin(), test.end(), m_rgx_3);
        std::sregex_token_iterator ite;
        for (; itb != ite; ++itb)
        {
          std::cout << *itb << '\n';
        }
      }
    };
  } // end namespace CSB
} // end namespace SBL

#endif
