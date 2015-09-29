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

template <class Sequence>
class T_nw{

  enum direction {MIS_LEFT, MIS_UP, MATCH};

private:
  Sequence m_s1;
  Sequence m_s2;
  std::map<std::pair<char, char>, double> m_scoring_map;
  double m_gap_open;
  double m_gap_extend;
  bool m_count_end_gaps;
  
  unsigned m_n1;
  unsigned m_n2;
  bnu::matrix<double> m_align_matrix;
  bnu::matrix<double> m_backtrack_matrix;
  std::pair<std::string, std::string> m_aligned_sequences;
  std::string m_match_string;
  double m_score;
  double m_identity;
  double m_gap_proportion;
  double m_length;

public:

  T_nw(Sequence s1_, Sequence s2_,  std::map<std::pair<char, char>, double> scoring_map_,
       double gap_open_=-10, double gap_extend_=-1, bool count_end_gaps=false):
    m_s1(s1_),
    m_s2(s2_),
    m_scoring_map(scoring_map_),    
    m_gap_open(gap_open_),
    m_gap_extend(gap_extend_),
    m_count_end_gaps(count_end_gaps)
  {
    this->m_n1 = this->m_s1.size();
    this->m_n2 = this->m_s2.size();
    this->m_align_matrix = bnu::matrix<double>(this->m_n1 + 1, this->m_n2 + 1);
    this->m_backtrack_matrix = bnu::matrix<double>(this->m_n1 + 1, this->m_n2 + 1);
  }


  void _get_max_from_vector(double* max_score, unsigned* max_index,
			   bnu::matrix_vector_range<bnu::matrix<double> >* vect);
  void align(void);
  void fill_matrices(void);
  void backtrack(unsigned indx1, unsigned indx2);

  // accessors
  std::pair<std::string, std::string> aligned_sequences(void){return this->m_aligned_sequences;}
  std::string match_string(void){return this->m_match_string;}
  double score(void){return this->m_score;}
  double identity(void){return this->m_identity;}
  double gaps(void){return this->m_gap_proportion;}
  double length(void){return this->m_length;}
};


template <class Sequence>
void
T_nw<Sequence>::_get_max_from_vector(double* max_score, unsigned* max_index,
				    bnu::matrix_vector_range<bnu::matrix<double> >* vect)
{
  double max_val = (*vect)(0);
  unsigned max_indx;
  for (unsigned i = 1; i < vect->size(); i++)
    {
      double val = (*vect)(i);
      if (max_val < val)
	{
	  max_val = val;
	  max_indx = i;
	}
      *max_score = max_val;
      *max_index = max_indx;
    }
}


// TODO: fix. How can we compute the max of a matrix_row or
// matrix_column indifferently adn without copying to a vector?
template <class Sequence>
void
T_nw<Sequence>::align(void)
{
  this->fill_matrices();

  if (this->m_count_end_gaps)
    {
      this->m_score = this->m_align_matrix(this->m_n1, this->m_n2);
      this->backtrack(this->m_n1, this->m_n2);
    }
  else
    {
      bool n1_gt_n2 = this->m_n1 > this->m_n2;
      double max_score;
      unsigned max_index;
      bnu::vector_expression<> vect;

      // std::cout << bnu::norm_inf(row(this->m_align_matrix, this->m_n1)) << std::endl;
      
      if (n1_gt_n2) // last row
	// vect = bnu::matrix_row<bnu::matrix<double> >(this->m_align_matrix, this->m_n1);
	vect = row(this->m_align_matrix, this->m_n1);
      else // last column
	// vect = bnu::matrix_column<bnu::matrix<double> >(this->m_align_matrix, this->m_n2);
	vect = column(this->m_align_matrix, this->m_n2);     

      exit(0);
      
      // _get_max_from_vector(&max_score, &max_index, vect);

      this->m_score = max_score;

      if(n1_gt_n2)
	this->backtrack(this->m_n1, max_index);
      else
	this->backtrack(max_index, this->m_n2);
    }
}

template <class Sequence>
void
T_nw<Sequence>::fill_matrices(void)
{
  assert(this->m_n1 > 0 && this->m_n2 > 0);
  typename Sequence::const_iterator it1 = this->m_s1.begin();
  typename Sequence::const_iterator it2 = this->m_s2.begin();
  unsigned indx1 = 0, indx2 = 0;

  // initialize the first row/column: all gaps
  this->m_align_matrix(0, 0) = 0;
  this->m_backtrack_matrix(0, 0) = MATCH;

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

  // skip first row
  indx1++;
 
  for (;it1 != this->m_s1.end(); ++it1)
    {
      // skip first column
      indx2 = 1;
      for (it2 = this->m_s2.begin(); it2 != this->m_s2.end(); ++it2)
	{
	  double match_score = this->m_align_matrix(indx1 - 1, indx2 - 1) + this->m_scoring_map.at(std::make_pair(*it1, *it2));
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

	  if (match_score > mis_left_score && match_score > mis_up_score)
	    {
	      this->m_align_matrix(indx1, indx2) = match_score;
	      this->m_backtrack_matrix(indx1, indx2) = MATCH;
	    }
	  else if (match_score > mis_up_score)
	    {
		this->m_align_matrix(indx1, indx2) = mis_left_score;
		this->m_backtrack_matrix(indx1, indx2) = MIS_LEFT;
	    }
	  else
	    {
	      this->m_align_matrix(indx1, indx2) = this->m_align_matrix(indx1 - 1, indx2);
	      this->m_backtrack_matrix(indx1, indx2) = MIS_UP;
	    }
	  indx2++;
	}
      indx1++;
    }

  // DEBUG
  // for (unsigned i = 0; i < this->m_align_matrix.size1(); i++)
  //   {
  //     for (unsigned j = 0; j < this->m_align_matrix.size2(); j++)
  // 	std::cout << std::setw(4) << this->m_align_matrix(i, j) << " ";	  
  //     std::cout << std::endl;
  //   }

  // largest value of the last column
}
 
 
template <class Sequence>
void
T_nw<Sequence>::backtrack(unsigned indx1, unsigned indx2)
{
  // unsigned indx1 = this->m_n1, indx2 = this->m_n2;
  // seq1, seq2, match_string
  std::stringstream ss1, ss2, ssm;
  unsigned match = 0;
  // unsigned mismatch = 0;
  unsigned gap = 0;
  unsigned total_len = 0;
  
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
	    {
	      //  mismatch++;
	      ssm << ".";
	    }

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

  if (argc < 2)
    {
      std::cout << "Usage: " << argv[0] << " seq1.fa seq2.fa" << std::endl;
      std::exit(EXIT_SUCCESS);
    }
  std::string fname1(argv[1]);
  std::string fname2(argv[2]);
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

  std::map<std::pair<char, char>, double> scoring;
    
  for (std::set<char>::const_iterator it1 = alphabet.begin(); it1 != alphabet.end(); ++it1)
    for (std::set<char>::const_iterator it2 = alphabet.begin(); it2 != alphabet.end(); ++it2)
	if (*it1 == *it2)
	  scoring[std::make_pair(*it1, *it2)] = 1;
	else
	  scoring[std::make_pair(*it1, *it2)] = 0;
  
  T_nw<std::string> nw(seq1, seq2, scoring, -3, -0.5);
  nw.align();
  
  std::pair<std::string, std::string> aligned_seqs = nw.aligned_sequences();
  std::cout << "length: " << nw.length() << std::endl;
  std::cout << "score: " << nw.score() << std::endl;
  std::cout << "identity: " << nw.identity() << "%" << std::endl;
  std::cout << "gaps: " << nw.gaps() << "%" << std::endl;
  std::cout << aligned_seqs.first << std::endl;
  std::cout << nw.match_string() << std::endl;
  std::cout << aligned_seqs.second << std::endl;
  
  return 0;
}
