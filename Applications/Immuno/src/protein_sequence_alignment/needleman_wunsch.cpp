#include <iostream>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include<cstdlib>
#include <boost/container/vector.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/matrix_proxy.hpp>
#include <boost/numeric/ublas/io.hpp>
#include "../parsing/Parsing.hpp"

namespace bnu = boost::numeric::ublas;

template <class Sequence=std::string, typename Symbol=char>
class T_needleman_wunsch{

  enum direction {MIS_LEFT, MIS_UP, MATCH};

public:
  typedef typename bnu::matrix<double> D_matrix;
  typedef typename bnu::matrix<direction> E_matrix;
  typedef typename std::map<std::pair<Symbol, Symbol>, double> Scoring_map;
  typedef typename std::pair<std::string, std::string> Aligned_sequences;

private:
  Sequence m_s1;
  Sequence m_s2;
  Scoring_map m_scoring_map;
  double m_gap_open,  m_gap_extend;
  bool m_count_end_gaps;
  
  unsigned m_n1, m_n2;
  D_matrix m_align_matrix;
  E_matrix m_backtrack_matrix;
  
  Aligned_sequences m_aligned_sequences;
  std::string m_match_string;
 
  double m_score;
  double m_identity;
  double m_gap_proportion;
  double m_length;

private:
  template <class Matrix_vect>
  void _max_from_vector(double* max_score, unsigned* max_index,
		       Matrix_vect &vect);
  
public:
  // Default parameters as specified by EMBOSS for a BLOSUM62 scoring
  // matrix. By default semi-global alignment.
  T_needleman_wunsch(Sequence s1_, Sequence s2_,
		     Scoring_map scoring_map_,
		     double gap_open_=-10, double gap_extend_=-0.5,
		     bool count_end_gaps=false):
    m_s1(s1_),
    m_s2(s2_),
    m_scoring_map(scoring_map_),    
    m_gap_open(gap_open_),
    m_gap_extend(gap_extend_),
    m_count_end_gaps(count_end_gaps)
  {
    this->m_n1 = this->m_s1.size();
    this->m_n2 = this->m_s2.size();
    this->m_align_matrix = D_matrix(this->m_n1 + 1, this->m_n2 + 1);
    this->m_backtrack_matrix = E_matrix(this->m_n1 + 1, this->m_n2 + 1);
  }

  void align(void);
  void fill_matrices(void);
  void backtrack(unsigned indx1, unsigned indx2);

  // accessors
  Aligned_sequences aligned_sequences(void){return this->m_aligned_sequences;}
  std::string match_string(void){return this->m_match_string;}
  double score(void){return this->m_score;}
  double identity(void){return this->m_identity;}
  double gaps(void){return this->m_gap_proportion;}
  double length(void){return this->m_length;}
};


template <class Sequence, typename Symbol>
template <class Matrix_vect>
void
T_needleman_wunsch<Sequence, Symbol>::_max_from_vector(double* max_score, unsigned* max_index,
				    Matrix_vect &vect)
{
  double max_val = vect(0);
  unsigned max_indx;
  for (unsigned i = 1; i < vect.size(); i++)
    {
      double val = vect(i);
      if (max_val < val)
	{
	  max_val = val;
	  max_indx = i;
	}
      *max_score = max_val;
      *max_index = max_indx;
    }
}

// Implementation
//i===============================================================================

template <class Sequence, typename Symbol>
void
T_needleman_wunsch<Sequence, Symbol>::align(void)
{
  this->fill_matrices();

  // Global alignment
  if (this->m_count_end_gaps)
    {
      this->backtrack(this->m_n1, this->m_n2);
      this->m_score = this->m_align_matrix(this->m_n1, this->m_n2);
    }
  // Semi-global alignment: ignore starting and ending gaps.
  // Start backtracking from the max of the last row/column depending
  // on which sequence is the longest
  else
    {
      double max_score;
      unsigned max_index;

      // Take the max from last row
      if (this->m_n1 < this->m_n2) 
	{
	  bnu::matrix_row<D_matrix> vect(this->m_align_matrix, this->m_n1);
	  _max_from_vector<bnu::matrix_row<D_matrix> >(&max_score, &max_index, vect);
	  this->backtrack(this->m_n1, max_index);
	}
      // Take the max from last column
      else
	{
	  bnu::matrix_column<D_matrix> vect(this->m_align_matrix, this->m_n2);
	  _max_from_vector<bnu::matrix_column<D_matrix> >(&max_score, &max_index, vect);
	  this->backtrack(max_index, this->m_n2);
	}
      this->m_score = max_score;
    }
}


template <class Sequence, typename Symbol>
void
T_needleman_wunsch<Sequence, Symbol>::fill_matrices(void)
{
  assert(this->m_n1 > 0 && this->m_n2 > 0);
  unsigned indx1 = 1; // skip the first row

  // Initialize the start position
  this->m_align_matrix(0, 0) = 0;
  this->m_backtrack_matrix(0, 0) = MATCH;

  // Initialize the first row
  if (this->m_count_end_gaps)
    this->m_align_matrix(1, 0) = this->m_gap_open;
  else
    this->m_align_matrix(1, 0) = 0;
    
  this->m_backtrack_matrix(1, 0) = MIS_UP;
  for (unsigned i = 2; i <= this->m_n1; i++)
    {
      if (this->m_count_end_gaps)
	this->m_align_matrix(i, 0) = this->m_align_matrix(i - 1, 0) + this->m_gap_extend;
      else
	this->m_align_matrix(i, 0) = 0;
      this->m_backtrack_matrix(i, 0) = MIS_UP;
    }

  // Initialize the first column
  if (this->m_count_end_gaps)
    this->m_align_matrix(0, 1) = this->m_gap_open;
  else
    this->m_align_matrix(0, 1) = 0;
  this->m_backtrack_matrix(0, 1) = MIS_LEFT;
  for (unsigned i = 2; i <= this->m_n2; i++)
    {
      if (this->m_count_end_gaps)
	this->m_align_matrix(0, i) = this->m_align_matrix(0, i - 1) + this->m_gap_extend;
      else
	this->m_align_matrix(0, i) = 0;
      this->m_backtrack_matrix(0, i) = MIS_LEFT;
    }
 
  for (typename Sequence::const_iterator it1 = this->m_s1.begin(); it1 != this->m_s1.end(); ++it1)
    {
      // skip the first column
      unsigned indx2 = 1;
      
      for (typename Sequence::const_iterator it2 = this->m_s2.begin(); it2 != this->m_s2.end(); ++it2)
	{
	  double match_score = this->m_align_matrix(indx1 - 1, indx2 - 1) +
	                       this->m_scoring_map.at(std::make_pair(*it1, *it2));
	  
	  double mis_up_score;
	  if (this->m_backtrack_matrix(indx1 - 1, indx2) == MIS_UP)
	    mis_up_score = this->m_align_matrix(indx1 - 1, indx2) + this->m_gap_extend;
	  else
	    mis_up_score = this->m_align_matrix(indx1 - 1, indx2) + this->m_gap_open;
	    
	  double mis_left_score;
	  if (this->m_backtrack_matrix(indx1, indx2 - 1) == MIS_LEFT)
	    mis_left_score = this->m_align_matrix(indx1, indx2 - 1) + this->m_gap_extend;
	  else
	    mis_left_score = this->m_align_matrix(indx1, indx2 - 1) + this->m_gap_open;

	  if (match_score >= mis_left_score && match_score >= mis_up_score)
	    {
	      this->m_align_matrix(indx1, indx2) = match_score;
	      this->m_backtrack_matrix(indx1, indx2) = MATCH;
	    }
	  else if (mis_left_score > mis_up_score)
	    {
		this->m_align_matrix(indx1, indx2) = mis_left_score;
		this->m_backtrack_matrix(indx1, indx2) = MIS_LEFT;
	    }
	  else
	    {
	      this->m_align_matrix(indx1, indx2) = mis_up_score;
	      this->m_backtrack_matrix(indx1, indx2) = MIS_UP;
	    }
	  indx2++;
	}
      indx1++;
    }
  // DEBUG
  for (unsigned i = 0; i < this->m_align_matrix.size1(); i++)
    {
      for (unsigned j = 0; j < this->m_align_matrix.size2(); j++)
  	std::cout << std::setw(4) << this->m_align_matrix(i, j) << " ";   
      std::cout << std::endl;
    }
  
  std::cout << std::endl;
  
  for (unsigned i = 0; i < this->m_backtrack_matrix.size1(); i++)
    {
      for (unsigned j = 0; j < this->m_backtrack_matrix.size2(); j++)
  	std::cout << this->m_backtrack_matrix(i, j) << " ";   
      std::cout << std::endl;
    }  
}
 
 
template <class Sequence, typename Symbol>
void
T_needleman_wunsch<Sequence, Symbol>::backtrack(unsigned indx1, unsigned indx2)
{
  // seq1, seq2, match_string
  std::stringstream ss1, ss2, ssm;
  unsigned match = 0;
  unsigned gap = 0;
  unsigned total_len = 0;
    
  // end gaps for the semi-global alignment
  if (! this->m_count_end_gaps)
    {
      for (unsigned i = this->m_n1 - 1; i >= indx1; i--)
	{
	  ss1 << this->m_s1[i];
	  ss2 << "-";
	  ssm << " ";
	  gap++;
	  total_len++;
	}  
      for (unsigned i = this->m_n2 - 1; i >= indx2; i--)
	{
	  ss1 << "-";
	  ss2 << this->m_s2[i];
	  ssm << " ";
	  gap++;
	  total_len++;
	}
    }
  
  while (indx1 > 0 || indx2 > 0)
    {
      if (this->m_backtrack_matrix(indx1, indx2) == MATCH)
	{
	  ss1 << this->m_s1[indx1 - 1];
	  ss2 << this->m_s2[indx2 - 1];
	  if (this->m_s1[indx1 - 1] == this->m_s2[indx2 - 1])
	    {
	      match++;
	      ssm << "|";
	    }
	  else
	      ssm << ".";

	  indx1--;
	  indx2--;
	}
      else if (this->m_backtrack_matrix(indx1, indx2) == MIS_UP)
	{
	  ss1 << this->m_s1[indx1 - 1];
	  ss2 << "-";
	  ssm << " ";
	  indx1--;
	  gap++;
	}
      else if (this->m_backtrack_matrix(indx1, indx2) == MIS_LEFT)
	{
	  ss1 << "-";
	  ss2 << this->m_s2[indx2 - 1];
	  ssm << " ";
	  indx2--;
	  gap++;
	}
      else
	assert(false);
	  
      total_len++;
    }
  std::string str1 = ss1.str();
  std::string str2 = ss2.str();
  std::string strm = ssm.str();
  std::reverse(str1.begin(), str1.end());
  std::reverse(str2.begin(), str2.end());
  std::reverse(strm.begin(), strm.end());
  
  this->m_aligned_sequences = std::make_pair(str1, str2);
  this->m_match_string = strm;
  
  this->m_length = total_len;
  this->m_identity = 100 * static_cast<double>(match) / total_len;
  this->m_gap_proportion = 100 * static_cast<double>(gap) / total_len;
}


int main(int argc, char** argv){

  if (argc < 3)
    {
      std::cout << "Usage: " << argv[0] << " seq1.fa seq2.fa count_gaps" << std::endl;
      std::exit(EXIT_SUCCESS);
    }

  typedef class T_needleman_wunsch<std::string> Needle;
  std::string fname1(argv[1]);
  std::string fname2(argv[2]);
  bool count_end_gaps = static_cast<bool>(std::atoi(argv[3]));
  Fasta_parser fp1(fname1);
  Fasta_parser fp2(fname2);
  std::string seq1;
  std::string seq2;
  fp1.get_next_entry(seq1);
  fp2.get_next_entry(seq2);
  
  std::set<char> alphabet;
  alphabet.insert('a');
  alphabet.insert('c');
  alphabet.insert('d');
  alphabet.insert('e');
  alphabet.insert('f');
  alphabet.insert('g');
  alphabet.insert('h');
  alphabet.insert('i');
  alphabet.insert('k');
  alphabet.insert('l');
  alphabet.insert('m');
  alphabet.insert('n');
  alphabet.insert('p');
  alphabet.insert('q');
  alphabet.insert('r');
  alphabet.insert('s');
  alphabet.insert('t');
  alphabet.insert('v');
  alphabet.insert('w');
  alphabet.insert('y');

  Needle::Scoring_map scoring;
    
  for (std::set<char>::const_iterator it1 = alphabet.begin(); it1 != alphabet.end(); ++it1)
    for (std::set<char>::const_iterator it2 = alphabet.begin(); it2 != alphabet.end(); ++it2)
	if (*it1 == *it2)
	  scoring[std::make_pair(*it1, *it2)] = 1;
	else
	  scoring[std::make_pair(*it1, *it2)] = 0;
  
  Needle nw(seq1, seq2, scoring, -3, -0.5, count_end_gaps);
  nw.align();
  
  Needle::Aligned_sequences aligned_seqs = nw.aligned_sequences();
  std::cout << "length: " << nw.length() << std::endl;
  std::cout << "score: " << nw.score() << std::endl;
  std::cout << "identity: " << nw.identity() << "%" << std::endl;
  std::cout << "gaps: " << nw.gaps() << "%" << std::endl;
  std::cout << aligned_seqs.first << std::endl;
  std::cout << nw.match_string() << std::endl;
  std::cout << aligned_seqs.second << std::endl;
  
  return 0;
}
