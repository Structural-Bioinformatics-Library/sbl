#ifndef __DATAREADER
#define __DATAREADER

#include <cctype>
#include <cstdlib>

#include "Parsing.h"

int Aa_to_number(char c);
int Aa_to_class(char c);

template <class Stats>
unsigned int readAndCollect(std::string filename,Stats & sts, unsigned k){
  Fasta_parser fp(filename);
  std::vector< std::pair<std::string, std::string> > sequences;
  unsigned long n = fp.get_all_entries(sequences);
  unsigned int discarded_sequences = 0;

  set<cxtstring, ltstr> auxSet;
  cout << "counting distinct keys (" << n << " in total) ..." << endl;
  unsigned long nkeys = n; // hardcoding drowns kitties
  cout<<"Number of distinct keys : "<<nkeys<<endl;
  sts.init(nkeys);//let's create a hash table of this exact size
  
  std::cout << std::endl << "Counting symbols...";
  for (std::vector< std::pair<std::string, std::string> >::iterator it = sequences.begin();
       it != sequences.end(); ++it){
    std::string cur_seq = (*it).second;
    for(unsigned int i = 0; i < cur_seq.length(); i++){
      bool sequence_ok = true;
      cxtstring c;
      int current = Aa_to_number(cur_seq[i]);
      // int current = Aa_to_class(cur_seq[i]);
      for(unsigned int j = 0; j < k; j++){
	int s;
	int range = i - j;

	if (range <= 0 || range > k){
	  s = 0;
	}
	else{
	  s = Aa_to_number(cur_seq[j]);	  
	  // s = Aa_to_class(cur_seq[j]);
	}

	if(s < 0){
	  sequence_ok = false;
	  break; // leave current position
	}
	else
	  c.set(j, s);
      }
      if (sequence_ok)
	sts.incr(c, current);
      else{
	discarded_sequences++;
	break;  // leave current sequence
      }
    }
  }
  std::cout << "   Done" << std::endl;
  return discarded_sequences;
}

int Aa_to_class(char c){
  char mc = toupper(c);
  // hydrophobic "small"
  if (mc == 'G' or mc == 'A' or mc == 'V' or mc == 'C' or
      mc == 'L' or mc == 'I' or mc == 'M')
    return 1;
  // hydrophobic large
  if (mc == 'F' or mc == 'Y' or mc == 'W')
    return 2;
  // polar
  if (mc == 'S' or mc == 'T' or mc == 'N' or mc == 'Q')
    return 3;
  // acidic
  if (mc == 'E' or mc == 'D')
    return 4;
  // basic
  if (mc == 'H' or mc == 'K' or mc == 'R')
    return 5;
  // proline
  if (mc == 'P')
    return 6;
  return -1;
  // std::cerr << "Unknown residue: " << c << std::endl; 
  // exit(EXIT_FAILURE);
} 


int Aa_to_number(char c){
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
