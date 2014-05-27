#ifndef _CONTEXT_COUNTERS_HPP_
#define _CONTEXT_COUNTERS_HPP_

#include <iostream>
#include <ostream>
#include <fstream> 

#include <string>
#include <set>

#include <algorithm>    // std::lexicographical_compare

#include <boost/format.hpp>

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
  T_Alphabet_as_set() {}
  T_Alphabet_as_set(std::string fname){}
 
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
  
  typename std::vector<Symbol>::const_iterator iter_begin() const {return context.begin();}
  typename std::vector<Symbol>::const_iterator iter_end() const {return context.end();}
};

template<class Context>
class T_Context_lexico_less{
public:
  bool operator()(const Context& one, const Context& two) const{
    return std::lexicographical_compare(one.iter_begin(), one.iter_end(), two.iter_begin(), two.iter_end());
  }
};

//i===============================================================================
// A class to count the number of occurences of each symbol
// Agnostic wrt the Sequence type
//i===============================================================================
template<class Alphabet>
class T_Symbol_counter{

public:
  typedef T_Symbol_counter<Alphabet>         Symbol_counter;
  
  typedef typename Alphabet::Symbol          Symbol;
  typedef std::map<Symbol, unsigned>         Symbol_counter_map;

protected:
  Alphabet alphabet; // provides a is_valid() method
  Symbol_counter_map counter;

public:
  // run is_valid() on the symbol and increment its counter
  void increment(Symbol s) {counter[s]++;}
  
  friend std::ostream& operator<< (std::ostream &out, const Symbol_counter& c){
    typename Symbol_counter_map::const_iterator itb = c.counter.begin(), ite = c.counter.end();
    for(; itb != ite; itb++){
      out  << "[" << (*itb).first << "," << (*itb).second << "] ";
    }
    out << "\n";
    return out;
  }
  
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

  void resize(unsigned size) { seq.resize(size);}
  unsigned size() const {return seq.size();}
  
 // the previous k symbols
  Context get_width_k_context(unsigned size, unsigned pos) const{
    Context cont(size);
    assert(pos < seq.size());
    assert(pos-size >= 0);
    for(int i = 0; i < size; i++) 
      cont[i] = seq[pos-size+i];
    return cont;
  }

  // upon applying the mask
  Context get_width_k_context(unsigned pos, const Mask& mask) const;

  friend std::ostream& operator<< (std::ostream &out, const Sequence& s){
    for(int i = 0;  i < s.seq.size(); i++) 
      out << s.seq[i];
    return out;
  }

};

//i===============================================================================
// A functor to convert a seq on one alphabet into a seq with a second alphabet
//i===============================================================================

template<class SequenceOne, class SequenceTwo, class MapSymbolOneToSymbolTwo>
class T_Sequence_converter{

public:
  
  void operator()(const SequenceOne& one, SequenceTwo& two, const MapSymbolOneToSymbolTwo& map){
    two.resize( one.size() );
    
    for(int i = 0; i<one.size(); i++)  {
      assert(map.find(one[i]) != map.end());
      two[i] = map( one[i] );
    }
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
  
  typedef T_Context_lexico_less<Context>          Context_cmp;
  
  typedef std::map<Context, Symbol_counter*, Context_cmp> Context_to_counter;

protected:
  Context_to_counter context_to_counter;

public:
  T_Sequence_context_based_analyzer(){}
  ~T_Sequence_context_based_analyzer(){
    typename std::map<Context, Symbol_counter*>::iterator itb=context_to_counter.begin(), ite=context_to_counter.end();
    for(; itb != ite; itb++) delete (*itb).second;
  }

  Symbol_counter* get_counter(const Context& c);
  void process_one_sequence(unsigned size, Sequence& seq);
  
  void dump_statistics() const;
};

template<class Alphabet>

T_Symbol_counter<Alphabet>*
T_Sequence_context_based_analyzer<Alphabet>::get_counter(const Context& c)
{
  typename std::map<Context, Symbol_counter*>::iterator itf = context_to_counter.find(c);

  if (itf != context_to_counter.end()) 
    return (*itf).second;
  
  Symbol_counter* counter = new Symbol_counter;
  context_to_counter.insert( std::make_pair(c, counter) );
  return counter;
}

template<class Alphabet>
void T_Sequence_context_based_analyzer<Alphabet>::process_one_sequence(unsigned size, Sequence& seq){

  std::cout << "The contexts of size " << size << " are \n";

  for(int i = size; i < seq.size(); i++){
    Context c = seq.get_width_k_context(size, i);
    Symbol_counter* counter = get_counter(c);
    counter->increment(seq[i]);
    std::cout << c;
  }
  
  //this->dump_statistics();
}

template<class Alphabet>
void T_Sequence_context_based_analyzer<Alphabet>::dump_statistics() const
{

  typename Context_to_counter::const_iterator itb =  context_to_counter.begin(), ite =  context_to_counter.end();

  std::cout << "\nStatistics for all contexts found:\n";
  for(; itb != ite; itb++){
    Context context = (*itb).first;
    Symbol_counter* counter = (*itb).second;
    
    std::cout << context << *counter << "\n\n";
  }

}


#endif

