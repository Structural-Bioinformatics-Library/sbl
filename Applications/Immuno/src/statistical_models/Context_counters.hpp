#ifndef _CONTEXT_COUNTERS_HPP_
#define _CONTEXT_COUNTERS_HPP_

// #define M_PI       3.14159265358979323846
#define M_LNPI log(M_PI)
// #define M_LN2 

#include <iostream>
#include <ostream>
#include <fstream> 

#include <cstdlib>
#include <ctime>

#include <string>
#include <vector>
#include <set>
#include <map>

#include <algorithm>    // std::lexicographical_compare

#include "gsl/gsl_sf_gamma.h"

#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/unordered_map.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/serialization/set.hpp>

/* Note: We use  boost::unordered_map (aka hash table) for the context counters
 * because of their large number. The access time of O(1) on average
 * makes a difference compared with the log(n) insert cost of the RB-tree in 
 * std::map on such large data. 
 * On the other hand we keep using std::map for the symbol counters because
 * it unlikely that the alphabet size will be large enough to make a difference
 * between constant time and log(n)
 */

// List of classes
template <class SymbolType> 
class T_Alphabet_as_set;

template <class Alphabet>
class T_Completion_functor;

class Mask;

class Masks_generator;

template<class Alphabet>
class T_Context_on_alphabet;

template<class Context>
class T_Context_lexico_less;

template<class Alphabet>
class T_Symbol_counter;

template<class Alphabet, class CompletionFunctor>
class T_Sequence_on_alphabet;

template<class SequenceOne, class SequenceTwo, class MapSymbolOneToSymbolTwo>
class T_Sequence_converter;

template<class Alphabet, class CompletionFunctor>
class T_Sequence_context_based_analyzer;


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
  T_Alphabet_as_set(std::set<Symbol>& s, Symbol& special) {
    this->symbols = s;
    this->special_symbol = special;
    srand(time(NULL));
  }
  T_Alphabet_as_set(std::string& fname){
    std::ifstream ifs(fname.c_str());
    // scope to close the archive before the file handle
    {
      assert(ifs.good());
      boost::archive::xml_iarchive ia(ifs);
      ia >> boost::serialization::make_nvp("symbols", this->symbols);
      ia >> boost::serialization::make_nvp("special_symbol", this->special_symbol);
      // DEBUG
      //std::cerr << "s: " << this->symbols.size() << std::endl;
    }
    ifs.close();
    srand(time(NULL));
  }
  
  void save_to_xml(std::string& fname){
    std::ofstream ofs(fname.c_str());
    assert(ofs.good());
    boost::archive::xml_oarchive oa(ofs);
    oa << boost::serialization::make_nvp("symbols", this->symbols);
    oa << boost::serialization::make_nvp("special_symbol", this->special_symbol);
  }
  unsigned get_card() const {return this->symbols.size();}
  bool is_valid(Symbol s) const {return this->symbols.find(s) != this->symbols.end();}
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
// Mask
//i===============================================================================
class Mask{

  friend class Masks_generator;

protected:
  std::vector<unsigned char> mask;

// xsm: ?
private:
  unsigned char& operator[] (unsigned pos){
    assert(pos < this->mask.size());
    return this->mask[pos];
  }

public:

  Mask():mask(std::vector<unsigned char>()){}
  
  Mask(std::vector<unsigned char>& m):
    mask(m.size())
  {
    //this->mask.resize(m.size());
    for (unsigned int i = 0; i < this->mask.size(); i++){
      assert(m[i] >= 0);
      assert(m[i] <= 1);
      this->mask[i] = m[i];
    }
  }
  
  unsigned int size() const{
    return this->mask.size();
  }
  
  // number of positions set to 1
  unsigned int order() const{
    unsigned int count = 0;
    for (unsigned int i = 0; i < this->mask.size(); i++)
      count += this->mask[i];
    return count;
  }

  unsigned char operator[] (unsigned pos) const{
    assert(pos < this->mask.size());
    return this->mask[pos];
  }

  friend std::ostream& operator<< (std::ostream &out, const Mask& m){
    for (unsigned int i = 0; i < m.size(); i++)
      out << (int)m[i];
    return out;
  }

};

//i===============================================================================
// Lexicographic generation of masks
//i===============================================================================

class Masks_generator{

private:
  Mask curr_mask;
  unsigned int size;
  int order;
  unsigned long mask_index;
  unsigned long max_index;
  boost::progress_display show_progress;

public:
  
  Masks_generator(unsigned int s, int ord = -1):
    size(s), 
    order(ord), 
    mask_index(0),
    max_index((1UL << s) - 1),
    show_progress(this->max_index)
  {
    if (order != -1){
      std::cerr << "Masks_generator::next(): "
		<< "Masks generation of specific order not implemented" 
		<< std::endl;
      exit(EXIT_FAILURE);
    }
    if (s >= 64){
      std::cerr << "Mask_generator::Mask_generator(): "
		<<" context size >= 64 will result in overflow" 
		<< std::endl;
      exit(EXIT_FAILURE);
    }
    curr_mask.mask.resize(s, 0);
  }

  // Next mask following the lexicographic order
  void next(){    
    for (unsigned int i = this->curr_mask.size(); i > 0; i--){
      unsigned int indx = i - 1;
      if (this->curr_mask[indx] == 0){
	this->curr_mask[indx] = 1;
	break;
      }      
      else
	this->curr_mask[indx] = 0;
    }
    this->mask_index++;
    ++this->show_progress;
  }
  
  Mask mask(){
    return this->curr_mask;
  }

  bool done(){
    return this->mask_index > max_index;
  }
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
  T_Context_on_alphabet(unsigned size):
    context(size)
  {
    // context.resize(size);
  }

  // upon applying a mask
  // note: positions not in the mask are removed
  Context apply_mask(const Mask& mask) const{
    assert(mask.size() == this->context.size());
    Context cont(mask.order());
    unsigned int curr_indx = 0;
    for (unsigned int i = 0; i < this->context.size(); i++){
      if (mask[i]){
	cont[curr_indx] = this->context[i];
	curr_indx++;
      }	
    }
    return cont;
  }

  bool operator==(Context other_context) const
  {
    unsigned int this_context_len = this->context.size();
    unsigned int other_context_len = other_context.length();
    if (this_context_len < other_context_len || 
	this_context_len > other_context_len)
      return false;
    else
      {
	for (unsigned int i = 0; i < this_context_len; i++){
	  if (other_context[i] != this->context[i])
	    return false;
	}
	return true;
      }
  }

  // For boost to hash this
  friend std::size_t hash_value(Context const& c)
    {
      boost::hash<std::vector<Symbol> > hasher;
      return hasher(c.context);
    }
  
  unsigned int length(void){
    return this->context.size();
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
  void increment(Symbol& s) {
      counter[s]++;
  }

  // adds all the counts from another counter
  void add(const Symbol_counter* const c){
    for (typename Symbol_counter_map::const_iterator i = c->iter_begin();
	 i != c->iter_end(); ++i)
      this->counter[i->first] += i->second;
  }

  friend std::ostream& operator<< (std::ostream &out, const Symbol_counter& c){
    typename Symbol_counter_map::const_iterator itb = c.counter.begin(), ite = c.counter.end();
    for(; itb != ite; itb++){
      out  << "[" << (*itb).first << "," << (*itb).second << "] ";
    }
    // out << "\n";
    return out;
  }

  typename Symbol_counter_map::const_iterator iter_begin() const {return this->counter.begin();}
  typename Symbol_counter_map::const_iterator iter_end() const {return this->counter.end();}
  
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
  T_Sequence_on_alphabet(unsigned size) : 
    symbol_completion_flag(RCF_undef), seq(size) {
    // seq.resize(size);
  }

  void set_completion_flag(Symbol_completion_flag f) {symbol_completion_flag = f;}
  
  Symbol& operator[](unsigned pos) {
    assert(pos < seq.size());
    return seq[pos];
  }
  
  Symbol operator[](unsigned pos) const {
    assert(pos < seq.size());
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
    }
    return cont;
  }

  friend std::ostream& operator << (std::ostream &out, const Sequence& s){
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
// Krichevsky–Trofimov estimation
//i===============================================================================
 
 template<class Alphabet>
class KT_estimator{

private:
  typedef T_Context_on_alphabet<Alphabet>         Context;
  typedef T_Symbol_counter<Alphabet>              Symbol_counter;
  typedef T_Context_lexico_less<Context>          Context_cmp;
   // typedef std::map<Context, Symbol_counter*, Context_cmp> Context_to_counter;
   typedef boost::unordered_map<Context, Symbol_counter*> Context_to_counter;

public:
  KT_estimator(){};

  double code_length_estimate(Context_to_counter& masked_context_counters, 
				 unsigned int alphabet_size){
    unsigned int total_counts = 0, nb_occurring_symbols = 0;
    double halpha = ((double)alphabet_size) / 2, acc_total = 0, acc = 0;
     
    // for all masked contexts
    for (typename Context_to_counter::const_iterator it = masked_context_counters.begin();
	 it != masked_context_counters.end(); ++it){
      acc = 0;
      nb_occurring_symbols = 0;
      total_counts = 0;
      // number of occurences of each symbol with the current masked context
      Symbol_counter* sc = it->second;
      // for each symbol
      for (typename Symbol_counter::Symbol_counter_map::const_iterator jt = sc->iter_begin(); 
	   jt != sc->iter_end(); ++jt){
	total_counts += jt->second;
	nb_occurring_symbols++;;
	acc -= lgamma(jt->second + 0.5);
      }
      acc -= (alphabet_size - nb_occurring_symbols) * 0.5 * M_LNPI
	+ lgamma(halpha) - lgamma(total_counts + halpha) - halpha * M_LNPI;
      // convert log from base e to base 2
      acc_total += acc / M_LN2;
    }
    return acc_total;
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
  
  // typedef std::map<Context, Symbol_counter*, Context_cmp> Context_to_counter;
  typedef boost::unordered_map<Context, Symbol_counter*> Context_to_counter;

private:
  unsigned int max_context_size;
  std::ofstream out_fs;

protected:
  Context_to_counter context_to_counter;

public:
  T_Sequence_context_based_analyzer():max_context_size(0), out_fs(){}
  T_Sequence_context_based_analyzer(unsigned int mcs, std::string& out_fname):
    max_context_size(mcs),
    out_fs(out_fname.c_str())
  {
  }
  
  ~T_Sequence_context_based_analyzer(){
    // typename std::map<Context, Symbol_counter*>::iterator itb=context_to_counter.begin(), ite=context_to_counter.end();
    typename boost::unordered_map<Context, Symbol_counter*>::iterator itb=context_to_counter.begin(), ite=context_to_counter.end();
    for(; itb != ite; itb++) 
      delete (*itb).second;
    this->out_fs.close();
  }

  void set_max_context_size(unsigned int s){this->max_context_size = s;}
  Symbol_counter* get_counter(Context_to_counter& c2c, const Context& c);
  bool process_one_sequence(Sequence& seq);
  
  void run_exhaustive_evaluation(unsigned int alphabet_size, unsigned int verbosity);
  void dump_statistics(void);
};

template<class Alphabet, class CompletionFunctor>
T_Symbol_counter<Alphabet>*
T_Sequence_context_based_analyzer<Alphabet,CompletionFunctor>::
get_counter(Context_to_counter& c2c, const Context& c)
{
  // typename std::map<Context, Symbol_counter*, Context_cmp>::const_iterator itf = c2c.find(c);
  typename boost::unordered_map<Context, Symbol_counter*>::const_iterator itf = c2c.find(c);

  if (itf != c2c.end()) 
    return (*itf).second;
  
  Symbol_counter* counter = new Symbol_counter;  
  c2c[c] = counter;
  return counter;
}

template<class Alphabet, class CompletionFunctor>
bool T_Sequence_context_based_analyzer<Alphabet,CompletionFunctor>::
process_one_sequence(Sequence& seq){
  
  for (unsigned int i = 0; i < seq.size(); i++)
    if (! Sequence::m_a.is_valid(seq[i])){
      return false;
    }
    
  for(unsigned int i = 0; i < seq.size(); i++){
    Context c = seq.get_width_k_context(this->max_context_size, i);
    Symbol_counter* counter = get_counter(this->context_to_counter, c);
    counter->increment(seq[i]);
  }
  return true;
}

template<class Alphabet, class CompletionFunctor>
void T_Sequence_context_based_analyzer<Alphabet,CompletionFunctor>::
  run_exhaustive_evaluation(unsigned int alphabet_size, unsigned int verbosity){
  // masks generated by lexicographic order
  Masks_generator mg(this->max_context_size);
  KT_estimator<Alphabet> estimator;
 
  // for all possible masks of maximum order this->max_context_size
  while(!mg.done()){
    // records the number of occurences of symbols with masked contexts
    Context_to_counter masked_context_to_counter;
    Mask mask = mg.mask();
    // all the contexts encountered in the data
    for (typename Context_to_counter::iterator i = context_to_counter.begin(); 
	 i != context_to_counter.end(); ++i){
      Context c = i->first;
      // number of occurrence symbols with context c
      Symbol_counter* sc = i->second;
      // take only the positions allowed by the mask
      Context key = c.apply_mask(mask);
      Symbol_counter* counter = get_counter(masked_context_to_counter, key);
      counter->add(sc);      
    }

    typename Context_to_counter::const_iterator mitb =  masked_context_to_counter.begin(), 
      mite =  masked_context_to_counter.end();
    if (verbosity > 1){
       this->out_fs << "Statistics for all masked contexts: " << std::endl;
      for(; mitb != mite; mitb++){
	Context context = mitb->first;
	Symbol_counter* counter = mitb->second;
	 this->out_fs << context << " : " << *counter << std::endl;
      }
    }
    
    // code length estimation of the current mask
    double code_length = estimator.code_length_estimate(masked_context_to_counter, alphabet_size);
     this->out_fs << mask << " " << code_length << std::endl;
    mg.next();
    // delete the hash table
    // for (typename std::map<Context, Symbol_counter*>::iterator it = masked_context_to_counter.begin(); 
    for (typename boost::unordered_map<Context, Symbol_counter*>::iterator it = masked_context_to_counter.begin(); 
	 it != masked_context_to_counter.end(); ++ it)
      delete it->second;
  }
}

template<class Alphabet, class CompletionFunctor>
void T_Sequence_context_based_analyzer<Alphabet, CompletionFunctor>::dump_statistics()
{
  typename Context_to_counter::const_iterator itb =  context_to_counter.begin(), ite =  context_to_counter.end();

   this->out_fs << "\nStatistics for all contexts found:\n";
  for(; itb != ite; itb++){
    Context context = (*itb).first;
    Symbol_counter* counter = (*itb).second;
    
     this->out_fs << context << " : " << *counter << "\n";
  }
}

#endif

