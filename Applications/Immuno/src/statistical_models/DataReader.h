#ifndef __DATAREADER
#define __DATAREADER

#include <cctype>
#include <cstdlib>
#include <ctime>
#include "Parsing.h"

int Aa_to_number(char c);
int Aa_to_class(char c);
bool sequence_ok(std::string seq);

template <class Stats>
unsigned int readAndCollect(std::string filename,Stats & sts, unsigned k){
  Fasta_parser fp(filename);
  std::vector< std::pair<std::string, std::string> > sequences;
  unsigned long n = fp.get_all_entries(sequences);
  unsigned int discarded_sequences = 0;
  set<cxtstring, ltstr> auxSet;

  srand(time(NULL));

  cout << "counting distinct keys (" << n << " in total) ..." << endl;
  unsigned long nkeys = n;
  cout<<"Number of distinct keys : "<< nkeys << endl;
  sts.init(nkeys);//let's create a hash table of this exact size
  
  std::cout << std::endl << "Counting symbols..." << std::endl;
  for (std::vector< std::pair<std::string, std::string> >::iterator it = sequences.begin();
       it != sequences.end(); ++it){
    std::string cur_seq = (*it).second;
    if (! sequence_ok(cur_seq)){
      discarded_sequences++;
      
      std::cout << "Discarded: " + cur_seq << std::endl;
      continue;
    }
    //std::cout << cur_seq << std::endl; 
    for(int i = 0; i < cur_seq.length(); i++){
      cxtstring c;
      //int current = Aa_to_number(cur_seq[i]) - 1; // -1: temporary hack
      int current = Aa_to_class(cur_seq[i]) - 1; // -1: temporary hack
      for(int j = 1; j <= k; j++){
	int s;
	int abs_pos = i - j;

	if (abs_pos < 0){
	  // s = 0;
	  s = rand() % ALPHABET_CARD; // random symbol
	  //std::cout << "-";
	}
	else{
	  // s = Aa_to_number(cur_seq[abs_pos]) - 1; // -1: temporary hack	  
	   s = Aa_to_class(cur_seq[j])- 1; // -1: temporary hack
	  //std::cout << cur_seq[abs_pos];
	}
	c.set(j - 1, s);
      }
      //std::cout << c.to_string() << std::endl;
      sts.incr(c, current);
    }
    //std::cout << std::endl;
  }
  //std::cout << "   Done" << std::endl;
  return discarded_sequences;
}

bool sequence_ok(std::string seq){
  for(unsigned int i = 0; i < seq.length(); i++)
    //    if (Aa_to_number(seq[i]) == -1)
      if (Aa_to_class(seq[i]) == -1)
      return false;
    return true;
}

int Aa_to_class(char c){
  if (ALPHABET_CARD != 6){
    std::cerr << "ALPHABET_CARD != 6 for complete Aa alphabet"  
	      << std::endl;
    exit(EXIT_FAILURE);
  }

  char mc = toupper(c);
  // hydrophobic "small"
  if (mc == 'G' || mc == 'A' || mc == 'V' || mc == 'C' ||
      mc == 'L' || mc == 'I' || mc == 'M')
    return 1;
  // hydrophobic large
  if (mc == 'F' || mc == 'Y' || mc == 'W')
    return 2;
  // polar
  if (mc == 'S' || mc == 'T' || mc == 'N' || mc == 'Q')
    return 3;
  // acidic
  if (mc == 'E' || mc == 'D')
    return 4;
  // basic
  if (mc == 'H' || mc == 'K' || mc == 'R')
    return 5;
  // proline
  if (mc == 'P')
    return 6;
  return -1;
  // std::cerr << "Unknown residue: " << c << std::endl; 
  // exit(EXIT_FAILURE);
} 


int Aa_to_number(char c){
  if (ALPHABET_CARD != 20){
    std::cerr << "ALPHABET_CARD != 20 for complete Aa alphabet"  
	      << std::endl;
    exit(EXIT_FAILURE);
  }
    
  switch(toupper(c)){
  case 'A': return 1;
  case 'C': return 2;
  case 'D': return 3;
  case 'E': return 4;
  case 'F': return 5;
  case 'G': return 6;
  case 'H': return 7;
  case 'I': return 8;
  case 'K': return 9;
  case 'L': return 10;
  case 'M': return 11;
  case 'N': return 12;
  case 'P': return 13;
  case 'Q': return 14;
  case 'R': return 15;
  case 'S': return 16;
  case 'T': return 17;
  case 'V': return 18;
  case 'W': return 19;
  case 'Y': return 20;
  default: 
    return -1;
    // std::cerr << "Unknown residue: " << c << std::endl; 
    // exit(EXIT_FAILURE);
  }
}

#endif
