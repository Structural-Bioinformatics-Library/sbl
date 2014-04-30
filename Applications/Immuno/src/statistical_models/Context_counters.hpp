#ifndef _CONTEXT_COUNTERS_HPP_
#define _CONTEXT_COUNTERS_HPP_

#include <iostream>
#include <ostream>
#include <fstream> 

#include <string>
#include <set>

//i===============================================================================
// Alphabet
//i===============================================================================
template <class SymbolType>
class T_Alphabet_as_set{
public:
  typedef T_Alphabet_as_set<SymbolType>  Alphabet;

  typedef SymbolType Symbol;
  
protected:
  std::set<Symbol> symbols;

public:

  // construction from a serialized file
  T_Alphabet_as_set(std::string fname);
 
  unsigned get_card() const {return symbols.size();}
  bool is_valid(Symbol s) const {return symbols.find(s) != symbols.end();}
};



//i===============================================================================
// Mask: bit-string?
//i===============================================================================
class Mask{

};


//i===============================================================================
// A context: size???
// -- provides lexico comparison
//i===============================================================================
template<class Alphabet>
class T_Context_on_alphabet{
public:
  typedef T_Context_on_alphabet<Alphabet> Context;
  
  typedef typename Alphabet::Symbol Symbol;

protected:
  std::vector<Symbol> context;

public:
  T_Context_on_alphabet(unsigned size) {
    context.resize(size);
  }

  Symbol& operator[](unsigned pos) {
    assert(pos <= context.size());
    return context[pos];
  }

  Symbol operator[](unsigned pos) const {
    assert(pos <= context.size());
    return context[pos];
  }

  friend std::ostream& operator<< (std::ostream &out, const Context& c){
    for(int i = 0;  i< c.context.size(); i++) out<< c.context[i];
    out << "\n";
    return out;
  }

};

//i===============================================================================
// A class to count the number of occurences of each symbol
// Agnostic wrt the Sequence type
//i===============================================================================
template<class Alphabet>
class T_Symbol_counter{

public:
  typedef typename Alphabet::Symbol          Symbol;
  typedef std::map<Symbol, unsigned>         Symbol_counter;

protected:
  Alphabet alphabet; // provides a is_valid() method
  Symbol_counter counter;

public:
  // run is_valid() on the symbol and increment its counter
  void increment(Symbol s);

};

//i===============================================================================
// A class to count the number of occurences of each symbol
// 
// Option: template by a rep, which provides random access seq[i]
//i===============================================================================
template<class Alphabet>
class T_Sequence_on_alphabet{
public:
  typedef typename Alphabet::Symbol        Symbol;

  typedef T_Sequence_on_alphabet<Alphabet> Sequence;
  typedef T_Context_on_alphabet<Alphabet>  Context;
  
protected:
  std::vector<Symbol> seq;
  
public:
  T_Sequence_on_alphabet(unsigned size) {
    seq.resize(size);
  }
  
  Symbol& operator[](unsigned pos) {
    assert(pos <= seq.size());
    return seq[pos];
  }
  
  Symbol operator[](unsigned pos) const {
    assert(pos <= seq.size());
    return seq[pos];
  }

 // the previous k symbols
  Context get_width_k_context(unsigned size, unsigned pos) const{
    Context cont(size);
    assert(pos < seq.size());
    assert(pos-size >= 0);
    for(int i = 0; i< size; i++) 
      cont[i] = seq[pos-size+i];
    return cont;
  }

  // upon applying the mask
  Context get_width_k_context(unsigned pos, const Mask& mask) const;

  friend std::ostream& operator<< (std::ostream &out, const Sequence& s){
    for(int i = 0;  i< s.seq.size(); i++) out<< s.seq[i];
    return out;
  }

};




//i===============================================================================
// Context: statistics
//i===============================================================================
template<class Alphabet>
class T_Sequence_context_based_analyzer{

public:
  typedef T_Sequence_on_alphabet<Alphabet>        Sequence;
  typedef T_Context_on_alphabet<Alphabet>         Context;
  typedef T_Symbol_counter<Alphabet>              Symbol_counter;
  
protected:
  // context or contex*?
  std::map<Context, Symbol_counter> context_to_counter;

public:

  void process_one_sequence(Sequence& seq);

};



#endif

