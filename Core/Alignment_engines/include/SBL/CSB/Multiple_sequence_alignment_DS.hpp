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
#include <boost/algorithm/string.hpp>

#include <fstream>

// todo: check const for functions and arguments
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

    NB: a position is valid in the MSA provided that the number of blanks in that colume is <= valid_threshold
    */

    template <class SeqName, class UnitRep, class Score>    class T_Multiple_sequence_alignment_DS;
    /**
   \sbl_add_package_main_class{Alignment_engines,T_Multiple_sequence_alignment_DS,
   Data structure to handle MSA.
   \details  Data structure to handle MSA and manipulate all types of indices ie alignment indices, chain/sequence indices, and valid sequence indices.
    \tparam SeqName the sequence name eg  a string
    \tparam UnitRep the type used to represent a unit eg a character
    \tparam Score the number type used to represent a score
    }
    */    
    template <class SeqName, class UnitRep, class Score>
    class T_Multiple_sequence_alignment_DS
    {
    protected:
      typedef SeqName SeqName_type;
      typedef std::map<SeqName, unsigned> Sequence_to_index_map;
      typedef std::vector<SeqName> Index_to_sequence_vec;
      typedef typename UnitRep::Unit Unit_type;
      typedef std::vector<Unit_type> Row_type;
      typedef std::vector<Row_type> MSA_type;
      
      // types for the the alignment index to chain index table
      typedef std::vector<unsigned> Alignment_index_to_sequence_index;
      typedef std::vector<unsigned> Chain_index_to_alignment_index;
      typedef std::vector<Alignment_index_to_sequence_index> Alignment_index_to_sequence_index_table;
      typedef std::vector<Chain_index_to_alignment_index> Chain_index_to_alignment_index_table;

protected:      
      // The Unit that code for a missing unit in the alignment, typically a "-"
      Unit_type m_alignment_blank_unit;
      
      // map a sequence name to the index  of its row in the MSA; indices from 0..n-1
      Sequence_to_index_map m_seq_to_index;
      Index_to_sequence_vec m_index_to_map;
      
      // Sequences and valid positions in the alignment
      std::vector<unsigned> m_sequence_length;//length of each sequence
      unsigned m_nb_sequence = 0;
      unsigned m_alignment_length = 0;
      
      // The sequel is set by toto void setup_valid_alignment(unsigned valid_threshold = 0)
      std::vector<unsigned> m_nb_missing_residue_per_position;
      unsigned m_valid_threshold = 0; // max num of missing residues tolerated at that position
      unsigned m_valid_length = 0; // num of valid positions/columns in the MSA

      // Table to look up the index of a Unit within a sequence
      // from the index of this Unit within the alignment
      Alignment_index_to_sequence_index_table m_alignment_idx_to_seq_idx;
      Chain_index_to_alignment_index_table m_chain_idx_to_alignment_idx;
      Alignment_index_to_sequence_index_table m_valid_alignment_idx_to_seq_idx;
      Chain_index_to_alignment_index_table m_chain_idx_to_valid_alignment_idx;
      
      // 2D array representing the MSA: indices from 0..n-1 and 0..m-1
      MSA_type m_MSA;

      // https://en.cppreference.com/w/cpp/regex/regex_token_iterator
      // https://en.cppreference.com/w/cpp/regex
      // Dico of regex to split an input string
      std::regex m_rgx;
      
      bool m_verbose = false;

    private:
      // utils to easily compute chain_index_to_alignment_index from alignment_index_to_sequence_index
      // the output vector must have already been resized to the correct length.
      void invert_vec(const Alignment_index_to_sequence_index&, Chain_index_to_alignment_index&);

      // Compute the table to look up the index of a Unit within a sequence
      // from the index of this Unit within the alignment.
      void compute_alignment_index_to_sequence_index();

      // Compute the table to look up the index of a Unit within the alignment
      // from its index within a particular sequence.
      void compute_chain_index_to_alignment_index();


      // Compute a vector that associate to each position in the alignment, the
      // number of time this position is blank in a sequence.
      virtual void compute_nb_missing_residue_per_position(); // see Class _DS_PCR

      //void compute_valid_chain_index_to_alignment_index();
      void compute_valid_alignment_length();

      // Compute the table to look up the index of a Unit within a sequence
      // from the index of this Unit within the valid alignment.
      void compute_valid_alignment_index_to_sequence_index();

      // Compute the table to look up the index of a Unit within the valid alignment
      // from its index within a particular sequence.
      void compute_chain_index_to_valid_alignment_index();

    public:
      // Silly constructor to show how to allocate data structures dynamically
      // https://stackoverflow.com/questions/71817529/how-to-dynamically-allocate-a-2d-stdarray-in-c-or-why-i-should-not-use-it
      T_Multiple_sequence_alignment_DS(unsigned n, unsigned m)
      {
        m_nb_sequence = n;
        m_alignment_length = m;
	
        // prepare DS to accommodate
        m_index_to_map.resize(n);
        m_MSA.resize(n);
        for (auto &row : m_MSA){
          row.resize(m);
        }
        m_rgx = UnitRep::m_rgx;
        m_alignment_blank_unit = UnitRep::m_alignment_blank_unit;
      }

      T_Multiple_sequence_alignment_DS() {
        m_nb_sequence = 0;
        m_alignment_length = 0;

        m_rgx = UnitRep::m_rgx;
        m_alignment_blank_unit = UnitRep::m_alignment_blank_unit;
      }

      // Load the MSA from a file, and stores the result into m_MSA
      // Returns true if no error was observed
      // Possible errors: one seq. too short; too many sequences
      bool load(std::string fname);
      
      bool store_unique_seq(std::string seq_name, std::string seq);
      
      // Print the MSA
      void set_verbose(bool v){m_verbose = v;}
      unsigned get_nb_sequences(){ return m_nb_sequence;}
      unsigned get_alignment_length(){ return m_alignment_length;}
      unsigned get_valid_alignment_length(){ return m_valid_length;}
      
      unsigned alignment_index_to_sequence_index(unsigned chain_index,unsigned alignment_index){
        return m_alignment_idx_to_seq_idx[chain_index][alignment_index];
      }

      unsigned sequence_index_to_alignment_index(unsigned chain_index,unsigned sequence_index){
        return m_chain_idx_to_alignment_idx[chain_index][sequence_index];
      }

      bool unit_exist(unsigned chain_index,unsigned alignment_index)
      {return (m_MSA[chain_index][alignment_index] != m_alignment_blank_unit);}

      // Second arg: valid align index ie index in the rang 0..num_alids-1
      bool unit_exists_from_vai(unsigned chain_index, unsigned vai){
	return unit_exist(chain_index, 
			  sequence_index_to_alignment_index(chain_index, valid_alignment_index_to_sequence_index(chain_index,vai)) );
      }

      unsigned get_sequence_length(unsigned chain_index){
        return m_sequence_length[chain_index]; }

      SeqName get_sequence_name(unsigned chain_index){
        return m_index_to_map[chain_index];}

      bool is_position_valid(unsigned alignment_index){
        return m_nb_missing_residue_per_position[alignment_index] <= m_valid_threshold;  }

      unsigned valid_alignment_index_to_sequence_index(unsigned chain_index,unsigned valid_alignment_index){
        return m_valid_alignment_idx_to_seq_idx[chain_index][valid_alignment_index]; }

      unsigned sequence_index_to_valid_alignment_index(unsigned chain_index,unsigned sequence_index){
        return m_chain_idx_to_valid_alignment_idx[chain_index][sequence_index];  }

    
      void setup_valid_alignment(unsigned valid_threshold = 0){
        m_valid_threshold = valid_threshold;
        compute_nb_missing_residue_per_position();
        compute_valid_alignment_length();
        compute_valid_alignment_index_to_sequence_index();
        compute_chain_index_to_valid_alignment_index();
      }

      void print() const;
      void print_alignment_index_to_sequence_index();
      void print_valid_alignment_index_to_sequence_index();

    };

//i===============================================================================
// Implementation
//i===============================================================================
    

    // NB: used by Spectrus in single seq/struct mode
    template<class SeqName, class UnitRep, class Score> 
    bool T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::store_unique_seq(std::string seq_name, std::string seq){
      m_index_to_map.push_back( seq_name); // update vector
      m_seq_to_index[seq_name] = 0;
      
      m_nb_sequence = 1;
      m_alignment_length = seq.size();
      m_sequence_length.push_back( seq.size() - std::count_if( seq.begin(), seq.end(), []( char c ){ return c == '_'; }) );

      m_MSA.push_back( Row_type() );
      m_MSA[0].resize(m_alignment_length);

      // transfer the symbols
      for(unsigned i=1; i <= m_alignment_length; i++)
	m_MSA[0][i-1] = UnitRep::to_unit( seq.substr(i-1, 1) );
      
      compute_alignment_index_to_sequence_index();
      compute_chain_index_to_alignment_index();

      return true;
    }


    template<class SeqName, class UnitRep, class Score> 
    bool T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::load(std::string fname)
    {
      std::ifstream ifs(fname);

      unsigned sequence_index = 0;
      unsigned unit_index =0;

      bool sequence_length_known = (m_alignment_length != 0);
      bool m_nb_sequence_known = (m_nb_sequence != 0);

      for (std::string line ; std::getline(ifs,line);){
        if (line[0] == '#') {continue;}
	
	// name line
        if (line[0] == '>'){ 
          SeqName name = line.substr(1);

	  // after the first sequence, a  sequence length >0  is expected
          if(!sequence_length_known && (sequence_index == 1)){
            if (unit_index == 0){
              std::cerr << "First sequence is empty\n" << std::endl;
              return false;
            }
            // when reading the second line starting with a '>',
            // we just finished reading the first sequence,
            // thus, we know the length of the sequences
            sequence_length_known = true;
            m_alignment_length = unit_index;
          }

	  // The constructor with num of sequences n and m was called
          if (m_nb_sequence_known){
            if (sequence_index >= m_nb_sequence){
              std::cerr << "Too many sequences were found in MSA file\n" << std::endl;
              return false;
            }
            m_index_to_map[sequence_index] = name;
          }
	  // n and m unknown: learned on the fly
          else {
            m_index_to_map.push_back(name);
            m_MSA.push_back(Row_type());
            if (sequence_length_known){
              m_MSA[sequence_index].resize(m_alignment_length);
            }
          }
          m_seq_to_index[name] = sequence_index;

          if (sequence_index > 0 && unit_index<m_alignment_length){
            std::cerr << " sequence of index " << sequence_index-1 << " is too short\n" << std::endl;
            return false;
          }
          sequence_index++;
          unit_index = 0;
        }
	// sequence line
        else { 
          std::sregex_token_iterator itb(line.begin(), line.end(), m_rgx);
          std::sregex_token_iterator ite;
          for (; itb != ite; ++itb){
            if (sequence_length_known){
              if (unit_index >= m_alignment_length){
                std::cerr << " sequence of index " << sequence_index-1 << " is too long\n" << std::endl;
                return false;
              }
              m_MSA[sequence_index-1][unit_index] = UnitRep::to_unit((*itb).str());
            }
            else {
              m_MSA[sequence_index-1].push_back(UnitRep::to_unit((*itb).str()));
            }
            
            ++unit_index;
          }
        }
      }// end for: iterations on lines

      if (sequence_index == 0){
        std::cerr << "no sequences found\n" << std::endl;
        return false;
      }
      if (sequence_index == 1){
        std::cerr << "only one sequence found\n" << std::endl;
        return false;
      }
      if (unit_index<m_alignment_length){
          std::cerr << " sequence of index " << sequence_index-1 << " is too short\n" << std::endl;
          return false;
        }
      if (m_nb_sequence_known && sequence_index!=m_nb_sequence){
        std::cerr << "not enough sequences\n" << std::endl;
        return false;
      }
      if (!m_nb_sequence_known){
        m_nb_sequence = sequence_index;
      }

      compute_alignment_index_to_sequence_index();
      compute_chain_index_to_alignment_index();

      return true;
    }

// Alignment index and chain index
//i===============================================================================
    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::compute_alignment_index_to_sequence_index()
    {
      m_alignment_idx_to_seq_idx.resize(m_nb_sequence);
      m_sequence_length.resize(m_nb_sequence);
      for (unsigned i = 0; i <m_nb_sequence; ++i){
	//  resize the vector storing indices for each sequence
        m_alignment_idx_to_seq_idx[i].resize(m_alignment_length);
	
        unsigned chain_i = 0;
        for (unsigned j = 0;j<m_alignment_length;++j){

          if(m_MSA[i][j] != m_alignment_blank_unit){
            ++chain_i;

            if (chain_i != 0){
              m_alignment_idx_to_seq_idx[i][j] = chain_i-1;
            }
            else{
              m_alignment_idx_to_seq_idx[i][j] = 0;
            }
          }// end not a blank
          else{
            m_alignment_idx_to_seq_idx[i][j] = static_cast<unsigned>(-1);
          }
        }
        m_sequence_length[i] = chain_i;
      }
    }

//
    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::
    invert_vec(const Alignment_index_to_sequence_index& ali_seqi, Chain_index_to_alignment_index& seqi_ali){
      for (unsigned alignment_i = ali_seqi.size()-1; alignment_i != static_cast<unsigned>(-1); alignment_i--){
        if (ali_seqi[alignment_i] != static_cast<unsigned>(-1))
          seqi_ali[ali_seqi[alignment_i]] = alignment_i;
      }
    }

    // inverts m_alignment_idx_to_seq_idx :
    // for each pair m_alignment_idx_to_seq_idx[i] = j
    // creates a par m_chain_idx_to_alignment_idx[j] = i
    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::compute_chain_index_to_alignment_index()
    {
      m_chain_idx_to_alignment_idx.resize(m_nb_sequence);
      for (unsigned j=0; j<m_nb_sequence; j++){
        m_chain_idx_to_alignment_idx[j].resize(get_sequence_length(j));
        invert_vec(m_alignment_idx_to_seq_idx[j],m_chain_idx_to_alignment_idx[j]);
        
      }
    }


// Valid indices
//i===============================================================================

    // valid indices
    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::
    compute_nb_missing_residue_per_position()
    {
      m_nb_missing_residue_per_position.resize(get_alignment_length());
      for (unsigned j=0 ; j < get_alignment_length() ; j++ ){
        unsigned missing1 = 0;
        for (auto& msa_seq : m_MSA){//msa_seq: vector<Unit_type>
          if (msa_seq[j] == m_alignment_blank_unit)
            missing1++;
        }//end seqs
        m_nb_missing_residue_per_position[j] = missing1;
      }
    }

    // a position is considered valid if less than n sequences have a blank unit at this position
    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::compute_valid_alignment_length()
    {
      unsigned nb_valid_residues_count = 0;
      for (unsigned i=0; i<get_alignment_length(); i++ ){
        if (is_position_valid(i)){
          nb_valid_residues_count++;
        }
	else if (m_verbose)
	  std::cout << "position not valid " << i << " ";
      }
      m_valid_length = nb_valid_residues_count;
    }

    // a position is considered valid if less than n sequences have a blank unit at this position
    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::compute_valid_alignment_index_to_sequence_index()
    {
      // allocate the table of valid_alignment index for each chain -- this number of the same for all
      m_valid_alignment_idx_to_seq_idx.resize(get_nb_sequences());
      for (auto& valid_alignment : m_valid_alignment_idx_to_seq_idx ){
        valid_alignment.resize(get_valid_alignment_length());
      }
      
      // copies the values of m_alignment_idx_to_seq_idx into m_valid_alignment_idx_to_seq_idx
      // skipping the positions in the alignment that are not valid
      unsigned valid_index = 0;
      for (unsigned i = 0; i<get_alignment_length(); i++ ){
        if (is_position_valid(i)){
          for (unsigned chain_i = 0; chain_i<get_nb_sequences();chain_i++){
            m_valid_alignment_idx_to_seq_idx[chain_i][valid_index] = m_alignment_idx_to_seq_idx[chain_i][i];
          }
          valid_index++;
        }
      }
    }



    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::compute_chain_index_to_valid_alignment_index()
    {
      m_chain_idx_to_valid_alignment_idx.resize(m_nb_sequence);
      for (unsigned j=0; j<m_nb_sequence; j++){
        m_chain_idx_to_valid_alignment_idx[j].resize(get_sequence_length(j));
        invert_vec(m_valid_alignment_idx_to_seq_idx[j],m_chain_idx_to_valid_alignment_idx[j]);
      }
    }



    // todo replace a some operator << with an output stream; const
    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::print() const{

      for(unsigned i = 0; i< m_MSA.size() ; ++i){
        std::cout << "Chain and size:" << m_index_to_map[i] << " " << m_sequence_length[i] << "\n";
        for (Unit_type unit : m_MSA[i]){
          std::cout << unit;
        }
        std::cout << std::endl;
      }
    }

    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::print_alignment_index_to_sequence_index()
    {
      if (m_verbose)
	std::cout << "T_Multiple_sequence_alignment_DS::print_alignment_index_to_sequence_index\n";
      for(unsigned i = 0; i< get_nb_sequences() ; ++i){
	std::cout << boost::format("File chain is %s; %d indices in the table m_alignment_index_to_sequence_index\n") 
         % m_index_to_map[i] % m_alignment_idx_to_seq_idx[i].size();
        for (unsigned chain_i : m_alignment_idx_to_seq_idx[i]){
          std::cout << chain_i<<" ";
        }
        std::cout << std::endl;
      }
    }

    template<class SeqName, class UnitRep, class Score> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::print_valid_alignment_index_to_sequence_index()
    {
      if (m_verbose)
	std::cout << "T_Multiple_sequence_alignment_DS::print_valid_alignment_index_to_sequence_index\n";
      for(unsigned i = 0; i< get_nb_sequences() ; ++i){
	std::cout << boost::format("File chain is %s; %d indices in the table m_valid_alignment_idx_to_seq_idx\n") 
         % m_index_to_map[i] % m_valid_alignment_idx_to_seq_idx[i].size();
	
        for (unsigned chain_i : m_valid_alignment_idx_to_seq_idx[i]){
          std::cout << chain_i<<" ";
        }
        std::cout << std::endl;
      }
    }



    // template<class SeqName, class UnitRep, class Score> 
    // void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score>::compute_valid_chain_index_to_alignment_index()
    // {

    // }

    // Class retrieving a one letter (char) representation of a nucleotide
    class Nucleotide_code
    {
      public :
        typedef char Unit;
        inline static const std::regex m_rgx = std::regex("([\\w\\-])");
        inline static const Unit m_alignment_blank_unit = '-';

        static Unit to_unit(std::string s){
          char c = s[0];
          switch (c){
                case 'A':
                case 'a':
                    return 'A';
                    break;
                case 'C':
                case 'c':
                    return 'C';
                    break;
                case 'T':
                case 't':
                    return 'T';
                    break;
                case 'G':
                case 'g':
                    return 'G';
                case '-':
                  return '-';
                default :
                  std::cout << "Unrecognized character while parsing";
                  return '?';
            }
        }
    };

    // Class retrieving a one letter (char) representation of a residue
    class Residue_one_letter_code
    {
      public :
        typedef char Unit;
        inline static const std::regex m_rgx = std::regex("([\\w\\-])");
        inline static const Unit m_alignment_blank_unit = '-';
      
        static Unit to_unit(std::string s){
          return s[0];
        }
    };

    // Class converting a 3 lettre rep of a residue into a one letter (char) representation
    class Residue_three_letter_code
    {
      public :
        typedef char Unit;
        inline static const std::regex m_rgx = std::regex("([\\w]{3}|\\-)");
        inline static const Unit m_alignment_blank_unit = '-';

        static Unit to_unit(std::string s){
          if (s[0] == '-') return '-';
          return three_letter_code_to_one_letter_code.at(boost::to_upper_copy<std::string>(s));
        }
      
      private :
        inline static const std::map<std::string, char> three_letter_code_to_one_letter_code {{"CYS",'C'},{"ASP",'D'},{"SER",'S'},{"GLN",'Q'},{"LYS",'K'},{"ILE",'I'},{"PRO",'P'},{"THR",'T'},{"PHE",'F'},{"ASN",'N'},{"GLY",'G'},{"HIS",'H'},{"LEU",'L'},{"ARG",'R'},{"TRP",'W'},{"ALA",'A'},{"VAL",'V'},{"GLU",'E'},{"TYR",'Y'},{"MET",'M'}};
    };

 } // end namespace CSB
} // end namespace SBL

#endif
