#ifndef _CONTEXT_COUNTERS_HPP_
#define _CONTEXT_COUNTERS_HPP_

#include <iostream>
#include <ostream>
#include <fstream> 

#include <cstdlib>
#include <ctime>

#include <string>
#include <set>
#include <map>

#include <algorithm>    // std::lexicographical_compare

#include <boost/format.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
//#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <boost/serialization/set.hpp>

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
  Symbol special_symbol;
  
public:
  T_Alphabet_as_set() {}
  // construction from a symbol set
  T_Alphabet_as_set(std::set<Symbol> s, Symbol special) {
    this->symbols = s;
    this->special_symbol = special;
    srand(time(NULL));
  }
  T_Alphabet_as_set(std::string& fname){
    std::ifstream ifs(fname.c_str());
    /*
    // DEBUG
    std::cerr << fname << std::endl;
    std::string line;
    while (!ifs.eof()){
      getline(ifs, line);
      std::cout << line << std::endl;
    }
    */
    boost::archive::xml_iarchive ia(ifs);
    assert(ifs.good());
    ia >> boost::serialization::make_nvp("symbols", this->symbols);
    ia >> boost::serialization::make_nvp("special_symbol", this->special_symbol);
    // DEBUG
    //std::cerr << "s: " << this->symbols.size() << std::endl;
    srand(time(NULL));
  }
  
  void save_to_xml(std::string fname){
    std::ofstream ofs(fname.c_str());
    boost::archive::xml_oarchive oa(ofs);
    assert(ofs.good());
    oa << boost::serialization::make_nvp("symbols", this->symbols);
    oa << boost::serialization::make_nvp("special_symbol", this->special_symbol);
  }

  unsigned get_card() const {return symbols.size();}
  bool is_valid(Symbol s) const {return symbols.find(s) != symbols.end();}
  Symbol get_random_symbol() const {
    typename std::set<Symbol>::const_iterator it(this->symbols.begin());
    unsigned pos = rand() % this->symbols.size();   
    advance(it, pos); 
    return *it;
  }
  Symbol get_special_symbol() const {return this->special_symbol;}
};

//i===============================================================================
// When the current position is outside of the sequence
//i===============================================================================
template <class Alphabet>
class T_Completion_functor{
public:

  typename Alphabet::Symbol operator()(const Alphabet& a, bool random_tf)
  {return random_tf ? a.get_random_symbol() : a.get_special_symbol(); }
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
    for(int i = 0;  i< c.context.size(); i++) 
      out << c.context[i];
    //out << "\n";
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
  // Alphabet alphabet; // provides a is_valid() method
  Symbol_counter_map counter;

public:
  // increment the symbols counter
  void increment(Symbol s) {
      counter[s]++;
  }
  
  friend std::ostream& operator<< (std::ostream &out, const Symbol_counter& c){
    typename Symbol_counter_map::const_iterator itb = c.counter.begin(), ite = c.counter.end();
    for(; itb != ite; itb++){
      out  << "[" << (*itb).first << "," << (*itb).second << "] ";
    }
    // out << "\n";
    return out;
  }
  
};

//i===============================================================================
// A class to count the number of occurences of each symbol
// 
// Option: template by a rep, which provides random access seq[i]
//i===============================================================================

template<class Alphabet, class CompletionFunctor>
class T_Sequence_on_alphabet{
public:
  typedef typename Alphabet::Symbol        Symbol;
  typedef CompletionFunctor                Completion_functor;

  typedef T_Sequence_on_alphabet<Alphabet, Completion_functor> Sequence;
  typedef T_Context_on_alphabet<Alphabet>  Context;
  
public:
  static Alphabet m_a;
  enum Symbol_completion_flag {RCF_undef, RCF_random_symbol, RCF_fixed_symbol};
  //static Symbol_completion_flag scf;

protected:  
  std::vector<Symbol> seq;
  Symbol_completion_flag symbol_completion_flag;

public:
  T_Sequence_on_alphabet(unsigned size) : symbol_completion_flag(RCF_undef) {
    seq.resize(size);
  }

  void set_completion_flag(Symbol_completion_flag f) {symbol_completion_flag = f;}
  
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
    assert(pos < seq.size());
    assert(symbol_completion_flag != RCF_undef);
    
    Context cont(size);

    //assert(pos-size >= 0);
    for(int i = 0; i < size; i++) {
      int indx = pos - size + i;
      if (indx < 0)
	cont[i] = Completion_functor()(m_a, symbol_completion_flag == RCF_random_symbol);

      else
	cont[i] = seq[indx];
      std::cerr << "indx: " << indx << std::endl;
      std::cerr << "cont[i]: " << cont[i] << std::endl;

    }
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

template<class Alphabet, class CompletionFunctor> 
Alphabet T_Sequence_on_alphabet<Alphabet,CompletionFunctor>::m_a;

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
template<class Alphabet, class CompletionFunctor>
class T_Sequence_context_based_analyzer{

public:
  typedef T_Sequence_on_alphabet<Alphabet, CompletionFunctor>        Sequence;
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
  bool process_one_sequence(unsigned size, Sequence& seq);
  
  void dump_statistics() const;
};

template<class Alphabet, class CompletionFunctor>

T_Symbol_counter<Alphabet>*
T_Sequence_context_based_analyzer<Alphabet,CompletionFunctor>::get_counter(const Context& c)
{
  typename std::map<Context, Symbol_counter*>::iterator itf = context_to_counter.find(c);

  if (itf != context_to_counter.end()) 
    return (*itf).second;
  
  Symbol_counter* counter = new Symbol_counter;
  context_to_counter.insert( std::make_pair(c, counter) );
  return counter;
}

template<class Alphabet, class CompletionFunctor>
bool T_Sequence_context_based_analyzer<Alphabet,CompletionFunctor>::
process_one_sequence(unsigned size, Sequence& seq){
  //std::cerr << "Discarded sequences:" << std::endl;
  for (unsigned int i = 0; i < seq.size(); i++)
    if (! Sequence::m_a.is_valid(seq[i])){
      return false;
    }
    
  // DEBUG
  // std::cout << "The contexts of size " << size << " are \n";
  //for(int i = size; i < seq.size(); i++){
  for(int i = 0; i < seq.size(); i++){
    Context c = seq.get_width_k_context(size, i);
    Symbol_counter* counter = get_counter(c);
    counter->increment(seq[i]);
  }
  // DEBUG
  //this->dump_statistics();
  return true;
}

template<class Alphabet, class CompletionFunctor>
void T_Sequence_context_based_analyzer<Alphabet, CompletionFunctor>::dump_statistics() const
{

  typename Context_to_counter::const_iterator itb =  context_to_counter.begin(), ite =  context_to_counter.end();

  std::cout << "\nStatistics for all contexts found:\n";
  for(; itb != ite; itb++){
    Context context = (*itb).first;
    Symbol_counter* counter = (*itb).second;
    
    std::cout << context << " : " << *counter << "\n";
  }
}

#endif

