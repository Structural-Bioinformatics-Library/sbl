#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <boost/numeric/ublas/matrix.hpp>

namespace bnu = boost::numeric::ublas;

template <class Sequence>
class T_nw{

  enum direction {MIS_LEFT, MIS_UP, MATCH};

private:
  Sequence s1;
  Sequence s2;
  std::map<std::pair<char, char>, double> scoring_map;
  // double gap_open;
  // double gap_extend;
  double gap;
  
  bnu::matrix<double> align_matrix;
  bnu::matrix<double> backtrack_matrix;
  std::pair<std::string, std::string> aligned_sequences;
  double align_score;
  unsigned n1;
  unsigned n2;
  double align_identity;
  double gap_prop;

public:

  T_nw(Sequence s1_, Sequence s2_,  std::map<std::pair<char, char>, double> scoring_map_,
       double gap_=-1):
    s1(s1_),
    s2(s2_),
    scoring_map(scoring_map_),    
    gap(gap_)    
  {
    this->n1 = s1.size();
    this->n2 = s2.size();
    this->align_matrix = bnu::matrix<double>(n1 + 1, n2 + 1);
    this->backtrack_matrix = bnu::matrix<double>(n1 + 1, n2 + 1);
  }


  void align(void);
  void fill_matrices(void);
  void backtrack(void);

  // accessors
  std::pair<std::string, std::string> get_aligned_sequences(void){return this->aligned_sequences;}
  double score(void){return this->align_score;}
  double identity(void){return this->align_identity;}
  double gaps(void){return this->gap_prop;}
};

template <class Sequence>
void
T_nw<Sequence>::align(void)
{
  this->fill_matrices();
  this->backtrack();
}

template <class Sequence>
void
T_nw<Sequence>::fill_matrices(void)
{
  assert(this->n1 > 0 && this->n2 > 0);
  typename Sequence::const_iterator it1 = this->s1.begin();
  typename Sequence::const_iterator it2 = this->s2.begin();
  unsigned indx1 = 0, indx2 = 0;
  // bool last_gap = false;

  // initialize the first row/column: all gaps
  this->align_matrix(0, 0) = 0;
  // this->align_matrix(1, 0) = this->gap_open;
  this->align_matrix(1, 0) = this->gap;
  for (unsigned i = 2; i <= this->n1; i++)
    // this->align_matrix(i, 0) = this->align_matrix(i - 1, 0) + this->gap_extend;
    this->align_matrix(i, 0) = this->align_matrix(i - 1, 0) + this->gap;

  // this->align_matrix(0, 1) = this->gap_open;
  this->align_matrix(0, 1) = this->gap;
  for (unsigned i = 2; i <= this->n2; i++)
    // this->align_matrix(0, i) = this->align_matrix(0, i - 1) + this->gap_extend;
    this->align_matrix(0, i) = this->align_matrix(0, i - 1) + this->gap;

  // skip first row/column
  indx1++;
 
  for (;it1 != this->s1.end(); ++it1)
    {
      indx2 = 1;
      for (it2 = this->s2.begin(); it2 != this->s2.end(); ++it2)
	{	    
	  double match_score = this->align_matrix(indx1 - 1, indx2 - 1) + scoring_map[std::make_pair(*it1, *it2)];
	  double mis_up_score = this->align_matrix(indx1 - 1, indx2) + this->gap;
	  double mis_left_score = this->align_matrix(indx1, indx2 - 1) + this->gap;
	  
	  if (match_score > mis_left_score)
	    {
	      if (match_score > mis_up_score)
		{
		  this->align_matrix(indx1, indx2) = match_score;
		  this->backtrack_matrix(indx1, indx2) = MATCH;
		}
	      else
		{
		  this->align_matrix(indx1, indx2) = mis_up_score;
		  this->backtrack_matrix(indx1, indx2) = MIS_UP;
		}
	    }
	  else
	    {
	      if (mis_left_score > mis_up_score)
		{
		  this->align_matrix(indx1, indx2) = mis_left_score;
		  this->backtrack_matrix(indx1, indx2) = MIS_LEFT;
		}
	      else
		{
		  this->align_matrix(indx1, indx2) = mis_up_score;
		  this->backtrack_matrix(indx1, indx2) = MIS_UP;
		}
	    }
	  indx2++;
	}
      indx1++;
    }
  this->align_score = this->align_matrix(this->n1, this->n2);
}


template <class Sequence>
void
T_nw<Sequence>::backtrack(void)
{
  unsigned indx1 = this->n1, indx2 = this->n2;
  std::stringstream ss1, ss2;
  unsigned match = 0;
  // unsigned mismatch = 0;
  unsigned gap = 0;
  unsigned total_len = 0;
  
  while (indx1 > 0 && indx2 > 0)
    {
      if (this->backtrack_matrix(indx1, indx2) == MATCH)
	{
	  ss1 << this->s1[indx1 - 1];
	  ss2 << this->s2[indx2 - 1];
	  if (this->s1[indx1 - 1] == this->s2[indx2 - 1])
	    match++;
	  // else
	  //  mismatch++;

	  indx1--;
	  indx2--;
	}
      else if (this->backtrack_matrix(indx1, indx2) == MIS_UP)
	{
	  ss1 << this->s1[indx1 - 1];
	  ss2 << "-";
	  indx1--;
	  gap++;
	}
      else if (this->backtrack_matrix(indx1, indx2) == MIS_LEFT)
	{
	  ss1 << "-";
	  ss2 << this->s2[indx2 - 1];
	  indx2--;
	  gap++;
	}
      total_len++;
    }
  std::string str1 = ss1.str();
  std::string str2 = ss2.str();
  std::reverse(str1.begin(), str1.end());
  std::reverse(str2.begin(), str2.end());
  this->aligned_sequences = std::make_pair(str1, str2);
  this->align_identity = 100 * static_cast<double>(match) / total_len;
  this->gap_prop = 100 * static_cast<double>(gap) / total_len;
}


int main(void){
  std::string seq1("mtpiltvliclglslgprthvqaghlpkptlwaepgsvitqgspvtlrcqggqetqeyrlyrekktalwitripqelvkkgqfpipsitwehagryrcyygsdtagrsessdplelvvtgayikptlsaqpspvvnsggnvilqcdsqvafdgfslckegedehpqclnsqphargssraifsvgpvspsrrwwyrcyaydsnspyewslpsdllellvlgvskkpslsvqpgpivapeetltlqcgsdagynrfvlykdgerdflqlagaqpqaglsqanftlgpvsrsyggqyrcygahnlssewsapsdpldiliagqfydrvslsvqpgptvasgenvtllcqsqgwmqtflltkegaaddpwrlrstyqsqkyqaefpmgpvtsahagtyrcygsqsskpyllthpsdplelvvsgpsggpsspttgptstsgpedqpltptgsdpqsglgrhlgvvigilvavilllllllllflilrhrrqgkhwtstqrkadfqhpagavgpeptdrglqwrsspaadaqeenlyaavkhtqpedgvemdtrsphdedpqavtyaevkhsrprremasppsplsgefldtkdrqaeedrqmdteaaaseapqdvtyaqlhsltlrreatepppsqegpspavpsiyatlaih");
  std::string seq2("mtpivtvliclglslgprthvqtgtipkptlwaepdsvitqgspvtlscqgsleaqeyrlyrekksaswitrirpelvkngqfhipsitwehtgrygcqyysrarwselsdplvlvmtgaypkptlsaqpspvvtsggrvtlqcesqvafggfilckegeeehpqclnsqphargssraifsvgpvspnrrwshrcygydlnspyvwsspsdllellvpgvskkpslsvqpgpvvapgesltlqcvsdvgydrfvlykegerdlrqlpgrqpqaglsqanftlgpvsrsyggqyrcygahnlssecsapsdpldilitgqirgtpfisvqpgptvasgenvtllcqswrqfhtflltkagaadaplrlrsiheypkyqaefpmspvtsahagtyrcygslnsdpyllshpseplelvvsgpsmgssppptgpistpagpedqpltptgsdpqsglgrhlgvvigilvavvlllllllllflilrhrrqgkhwtstqrkadfqhpagavgpeptdrglqwrsspaadaqeenlyaavkdtqpedgvemdtraaaseapqdvtyaqlhsltlrrkatepppsqereppaepsiyatlaih");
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
  
  T_nw<std::string> nw(seq1, seq2, scoring, -1);
  nw.align();
  
  std::pair<std::string, std::string> aligned_seqs = nw.get_aligned_sequences();
  std::cout << nw.score() << std::endl;
  std::cout << nw.identity() << std::endl;
  std::cout << nw.gaps() << std::endl;
  std::cout << aligned_seqs.first << std::endl;
  std::cout << aligned_seqs.second << std::endl;
  
  return 0;
}
