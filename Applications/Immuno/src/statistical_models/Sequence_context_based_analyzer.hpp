#ifndef _SEQUENCE_CONTEXT_BASED_ANALYZE_H_
#define _SEQUENCE_CONTEXT_BASED_ANALYZE_H_


#define AA_ALPHABET 1 // 1: all residues, 0: classes

#include <cctype>
#include <cstdlib>
#include <ctime>
#include "Parsing.h"

class Alphabet_as_map{

protected:
  std::map<char, int> char_to_int;

public:

  // construction from a serialized file
  Alphabet_as_map(std::string fname);
  
  unsigned get_card() const {return char_to_int.size();}
  
  int get_symbol_for(char c){
    std::map<char, int>::iterator it = char_to_int.find(c);
    if (it == char_to_int.end()){
      assert(0);
    }
    return (*it).second;
  }
};



template<class SeqSymbolTocodingSymbol>
class T_Sequence_context_based_analyzer{

protected:
  
  typedef std::pair<std::string, std::string> Sequence_type;
  std::vector<Sequence_type> sequences;  
  Alphabet_as_map aphabet;
  
public:
  void load_file();

};

void load_file(){

  Fasta_parser fp(filename);
  // header of the seq + seq itself

  unsigned long n = fp.get_all_entries(sequences);
  unsigned int discarded_sequences = 0;
  set<cxtstring, ltstr> auxSet;

 cout << "counting distinct keys (" << n << " in total) ..." << endl;
  unsigned long nkeys = n;
  cout<<"Number of distinct keys : "<< nkeys << endl;
  sts.init(nkeys);//let's create a hash table of this exact size
}

void check_alphabet(){

  if (AA_ALPHABET){    
    if ((positional_info && ALPHABET_CARD != 21) ||
	(!positional_info && ALPHABET_CARD != 20)){
      std::cerr << "Error: ALPHABET_CARD does not agree with complete Aa alphabet size."  
		<< std::endl;
      exit(EXIT_FAILURE);
    }
  }
  else{    
    if ((positional_info && ALPHABET_CARD != 7) ||
	(!positional_info && ALPHABET_CARD != 6)){
      std::cerr << "Error: ALPHABET_CARD does not agree with class Aa alphabet size."  
		<< std::endl;
      exit(EXIT_FAILURE);
    }
  }

}


void process_one_sequence(Sequence& seq){

    // parse all symbols
    for(int i = 0; i < cur_seq.length(); i++){
      cxtstring c;
      int current;
      if (AA_ALPHABET)
	current  = Aa_to_number(cur_seq[i]);
      else
	current = Aa_to_class(cur_seq[i]);
      if (!positional_info)
	current -= 1;

      current = alphabet.get_symbol_for(cur_seq[i]);

      // build the size k context
      for(int j = 1; j <= k; j++){
	int s;
	int abs_pos = i - j; 
	if (abs_pos < 0){
	  if (positional_info)
	    s = 0; // "outside of sequence" symbol
	  else
	    s = rand() % ALPHABET_CARD; // random symbol
	}
	else{
	  if (AA_ALPHABET)
	    s = Aa_to_number(cur_seq[abs_pos]);
	  else
	    s = Aa_to_class(cur_seq[abs_pos]);
	  if (!positional_info)
	    s -= 1;
	}//if
	c.set(j - 1, s);
      }
      sts.incr(c, current);
    }// end one seq
}


// int Aa_to_number(char c);
// int Aa_to_class(char c);
// bool sequence_ok(std::string seq);

// positional info means that we use an extra symbol to tell when the context is outside 
// of the sequences. This requires an alphabet size increased by 1. By convention , we set
// its numerical representation to 0

template <class Stats>
unsigned int readAndCollect(std::string filename, Stats & sts, unsigned k, bool positional_info){



  srand(time(NULL));

  std::cout << std::endl << "Counting symbols..." << std::endl;
  for (std::vector< std::pair<std::string, std::string> >::iterator it = sequences.begin();
       it != sequences.end(); ++it){
    std::string cur_seq = (*it).second;


    if (! alphabet.is_valid( cur_seq ) continue;
	
    if (! sequence_ok(cur_seq)){
      discarded_sequences++;
      std::cout << "Discarded: " + cur_seq << std::endl;
      continue;
    }
    process_one_sequence( *sequences );

  }
  std::cout << "   Done" << std::endl;
  return discarded_sequences;
}

bool sequence_ok(std::string seq){
  for(unsigned int i = 0; i < seq.length(); i++){
    int val = -1;
    if (AA_ALPHABET)
      val = Aa_to_number(seq[i]);
    else
      val = Aa_to_class(seq[i]);
    if (val == -1)
      return false;
  }
    return true;
}




#endif
