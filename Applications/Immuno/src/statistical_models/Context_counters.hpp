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

#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/unordered_map.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/serialization/set.hpp>

#include "gsl/gsl_sf_gamma.h"

/* 
 * Note: We use  boost::unordered_map (aka hash table) for the context counters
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

template<class Alphabet>
class KT_estimator;

template<class Alphabet, class CompletionFunctor>
class T_Sequence_context_based_analyzer;


//i===============================================================================
// Alphabet
//i===============================================================================
template <class SymbolType>
class T_Alphabet_as_set{
  /*
   * Represents an alphabet as a collection of symbols stored in an std::set
   * and an extra "special" symbol describing the event "out-of-sequence."
   * It can be saved to, and initialized from, a boost xml archive.
   */
public:
  typedef T_Alphabet_as_set<SymbolType>  Alphabet;
  typedef SymbolType                     Symbol;
  typedef std::set<Symbol>               Symbols_container;

private:
  Symbols_container m_symbols;
  Symbol m_special_symbol;
  
public:
  T_Alphabet_as_set(void){} 
  T_Alphabet_as_set(Symbols_container& s, Symbol& special);
  T_Alphabet_as_set(std::string& fname);
  void save_to_xml(std::string& fname)const;
  Symbol get_random_symbol(void) const;
 
  // out-of-sequence symbol
  Symbol  get_special_symbol(void) const 
  {
    return this->m_special_symbol;
  }

  // number of symbols (without the out-of-sequence symbol )
  unsigned get_size(void) const 
  {
    return this->m_symbols.size();
  }

  bool is_valid(SymbolType s) const 
  {
    return this->m_symbols.find(s) != this->m_symbols.end();
  }

  typename Symbols_container::const_iterator iter_begin(void){
    return (this->m_symbols.begin());
  }

  typename Symbols_container::const_iterator iter_end(void){
    return (this->m_symbols.end());
  }
};

// implementation

// construction from a symbol set
template <class Symbol>
T_Alphabet_as_set<Symbol>::
T_Alphabet_as_set(Symbols_container& s, Symbol& special)
{
  this->m_symbols = s;
  this->m_special_symbol = special;
  srand(time(NULL));
}
  
// construction from a boost xml archive
template <class Symbol>
T_Alphabet_as_set<Symbol>::
T_Alphabet_as_set(std::string& fname)
{
  std::ifstream ifs(fname.c_str());
  assert(ifs.good());
  // scope to close the archive before the file handle
  {
    boost::archive::xml_iarchive ia(ifs);
    ia >> boost::serialization::make_nvp("m_symbols", this->m_symbols);
    ia >> boost::serialization::make_nvp("m_special_symbol", this->m_special_symbol);
    // DEBUG
    //std::cerr << "s: " << this->m_symbols.size() << std::endl;
  }
  ifs.close();
  srand(time(NULL));
}

// save to a boost xml archive
template <class Symbol>
void
T_Alphabet_as_set<Symbol>::
save_to_xml(std::string& fname) const
{
  std::ofstream ofs(fname.c_str());
  assert(ofs.good());
  // scope to close the archive before the file handle
  {
    boost::archive::xml_oarchive oa(ofs);
    oa << boost::serialization::make_nvp("m_symbols", this->m_symbols);
    oa << boost::serialization::make_nvp("m_special_symbol", this->m_special_symbol);
  }
  ofs.close();
}

template <class Symbol>
Symbol
T_Alphabet_as_set<Symbol>::
get_random_symbol(void) const 
{
  typename Symbols_container::const_iterator it(this->m_symbols.begin());
  unsigned pos = rand() % this->m_symbols.size();   
  advance(it, pos); 
  return *it;
}


//i===============================================================================
// Action to perform when the current position is outside of the sequence
//i===============================================================================
template <class Alphabet>
class T_Completion_functor{
public:
  typename Alphabet::Symbol operator()(const Alphabet& a, bool random_tf)
  {
    return random_tf ? a.get_random_symbol() : a.get_special_symbol();
  }
};


//i===============================================================================
// Mask
//i===============================================================================
/*
 * Pattern of positions to be considered in a context, represented by a bit string.
 * For instance, (1,0,0,1,0,1) applied to DGTRCK results in DRK.
 */
class Mask{
  
  friend class Masks_generator;
  
private:
  std::vector<unsigned char> m_mask;
  
  unsigned char& operator[] (unsigned pos)
  {
    assert(pos < this->m_mask.size());
    return this->m_mask[pos];
  }
  
public:
  Mask(void):m_mask(std::vector<unsigned char>()){}
  Mask(std::vector<unsigned char>& m);
  unsigned order(void) const;
  unsigned width(void) const;
  
  unsigned size(void) const
  {
    return this->m_mask.size();
  }

  void resize(unsigned new_size)
  {
    this->m_mask.resize(new_size, 0);
  }

  unsigned char operator[] (unsigned pos) const
  {
    assert(pos < this->m_mask.size());
    return this->m_mask[pos];
  }

  friend std::ostream& operator<< (std::ostream &out, const Mask& m)
  {
    for (unsigned i = 0; i < m.size(); i++)
      out << (int)m[i];
    return out;
  }
};

// implementation

inline 
Mask::
Mask(std::vector<unsigned char>& m):
  m_mask(m.size())
{
  //this->m_mask.resize(m.size());
  for (unsigned i = 0; i < this->m_mask.size(); i++)
    {
      assert(m[i] == 0 || m[i] == 1);
      this->m_mask[i] = m[i];
    }
}
  
// number of positions set to 1
inline 
unsigned 
Mask::
order(void) const
{
  unsigned count = 0;
  for (unsigned i = 0; i < this->m_mask.size(); i++)
    count += this->m_mask[i];
  return count;
}

// distance from first to last 1
// by definition, 0 for the empty mask ( = 00...0)
inline 
unsigned 
Mask::
width(void) const
{
  int first = -1, last = -1;;
  for (unsigned i = 0; i < this->m_mask.size(); i++)
    if (this->m_mask[i])
      {
	if(first == -1)
	  first = i;
	last = i;
      }
  if (first == -1)
    return 0;
  else
    return last - first;
}


//i===============================================================================
// Lexicographic generation of masks
//i===============================================================================
// TODO: implement an efficient way to get all fixed-order masks
class Masks_generator
{
  /*
   * Generator for all possible masks (i.e. bit string) of length s.
   * Can be extended to handle generation of masks of a specific order
   * (number of bits equal to 1). 
   *
   * Note: for speed issues, is_done() does not compare the current mask
   * with the last possible  mask (11...1) but instead keeps
   * track of current mask index and compares it to the maximum index
   * which is 2^s - 1. This avoid O(s) comparisons at for each mask
   * but makes the generation of masks of length >= 64 impossible
   * because 2^64 cannot be hold by an unsigned long.
   */
  
private:
  Mask m_curr_mask;
  unsigned m_size;
  int m_order;
  unsigned long m_mask_index;
  unsigned long m_max_index;
  boost::progress_display *m_show_progress;
  bool m_is_quiet;

public:
  Masks_generator(unsigned s, int ord = -1, bool is_quiet = false);

  ~Masks_generator(void){
  if (! this->m_is_quiet)
    delete this->m_show_progress;
  }

  void next(void);

  Mask current_mask(void)
  {
    return this->m_curr_mask;
  }

  bool is_done(void)
  {
    return this->m_mask_index > this->m_max_index;
  }
};

// implementation

inline 
Masks_generator::
Masks_generator(unsigned s, int ord, bool is_quiet):
  m_size(s), 
  m_order(ord), 
  m_mask_index(0),
  m_max_index((1UL << s) - 1),
  m_is_quiet(is_quiet)
{
  if (! this->m_is_quiet)
    this->m_show_progress = new boost::progress_display(m_max_index + 1);

  if (this->m_order != -1)
    {
      std::cerr << "Masks_generator::next(): "
		<< "Masks generation of specific order not implemented" 
		<< std::endl;
      exit(EXIT_FAILURE);
  }
  if (s >= 64)
    {
      std::cerr << "Mask_generator::Mask_generator(): "
		<<" context size >= 64 will result in overflow" 
		<< std::endl;
    exit(EXIT_FAILURE);
    }
  this->m_curr_mask.resize(s);
}
		
// Next mask following the lexicographic order
inline 
void 
Masks_generator::
next(void)
{
  assert(this->m_mask_index <= this->m_max_index);
  for (unsigned i = this->m_curr_mask.size(); i > 0; i--)
    {
      unsigned indx = i - 1;
      if (this->m_curr_mask[indx] == 0)
	{
	  this->m_curr_mask[indx] = 1;
	  break;
	}      
      else
	this->m_curr_mask[indx] = 0;
    }
  this->m_mask_index++;
  if (!this->m_is_quiet)
    ++(*(this->m_show_progress));
}


//i===============================================================================
// A context
//i===============================================================================
template<class Alphabet>
class T_Context_on_alphabet
{
  /*
   * Represents a context as a collection of Symbols accessible by
   * index.
   * A Mask can be applied to a context to result in anoter context.
   */
public:
  typedef T_Context_on_alphabet<Alphabet> Context;
  typedef typename Alphabet::Symbol       Symbol;
  typedef std::vector<Symbol>             Symbols_container;

private:
  Symbols_container m_context;

public:
  T_Context_on_alphabet(unsigned size);
  Context apply_mask(const Mask& mask) const;
  bool operator==(Context other_context) const;

  unsigned length(void)
  {
    return this->m_context.size();
  }

  Symbol& operator[](unsigned pos) 
  {
    assert(pos <= this->m_context.size());
    return this->m_context[pos];
  }

  Symbol operator[](unsigned pos) const 
  {
    assert(pos <= this->m_context.size());
    return this->m_context[pos];
  }

  // For boost::hash
  friend std::size_t hash_value(Context const& c)
  {
    boost::hash<Symbols_container> hasher;
    return hasher(c.m_context);
  }
  
  typename Symbols_container::const_iterator iter_begin(void) const 
  {
    return this->m_context.begin();
  }
  
  typename Symbols_container::const_iterator iter_end(void) const 
  {
    return this->m_context.end();
  }

  friend std::ostream& operator<< (std::ostream &out, const Context& c)
  {
    for(int i = 0;  i< c.m_context.size(); i++) 
      out << c.m_context[i];
    return out;
  }
};

// implementation

template<class Alphabet>
T_Context_on_alphabet<Alphabet>::
T_Context_on_alphabet(unsigned size):m_context(size){}

// upon applying a mask
// note: positions set to 0 in the mask are removed in the new context
template<class Alphabet>
typename T_Context_on_alphabet<Alphabet>::Context 
T_Context_on_alphabet<Alphabet>::apply_mask(const Mask& mask) const
{
  assert(mask.size() == this->m_context.size());
  T_Context_on_alphabet<Alphabet>::Context cont(mask.order());
  unsigned curr_indx = 0;
  for (unsigned i = 0; i < this->m_context.size(); i++)
    {
      if (mask[i])
	{
	  cont[curr_indx] = this->m_context[i];
	  curr_indx++;
	}	
    }
  return cont;
}
  
// comparison operator for boost::hash
template<class Alphabet>
bool
T_Context_on_alphabet<Alphabet>::operator==(T_Context_on_alphabet<Alphabet>::Context other_context) const
{
  unsigned this_context_len = this->m_context.size();
  unsigned other_context_len = other_context.length();
  if (this_context_len < other_context_len || 
      this_context_len > other_context_len)
    return false;
  else
    {
      for (unsigned i = 0; i < this_context_len; i++)
	{
	  if (other_context[i] != this->m_context[i])
	    return false;
	}
      return true;
    }
}

// xsm: currently unused because std::map has been replaced by boost::unordered_map
//i===============================================================================
// Lexicographical comparison of context for std::map
//i===============================================================================
template<class Context>
class T_Context_lexico_less
{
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
class T_Symbol_counter
{
  /*
   * Simply record the number of times a symbol has been seen in a context
   * Currently implemented with a std::map since the size of the alphabet
   * should not be large enough to matter with its log(n) complexity.
   */
public:
  typedef T_Symbol_counter<Alphabet>         Symbol_counter;
  typedef typename Alphabet::Symbol          Symbol;
  typedef std::map<Symbol, unsigned long>    Symbol_counter_map;

private:
  Symbol_counter_map m_counter;

public:
  void add(const Symbol_counter* const c);

  // Increment the Symbol's counter
  void increment(Symbol& s) 
  {
    this->m_counter[s]++;
  }

  typename Symbol_counter_map::const_iterator iter_begin(void) const
  {
    return this->m_counter.begin();
  }

  typename Symbol_counter_map::const_iterator iter_end(void) const
  {
    return this->m_counter.end();
  }
  
  friend std::ostream& operator<< (std::ostream &out, const Symbol_counter& c)
  {
    typename Symbol_counter_map::const_iterator itb = c.m_counter.begin(), ite = c.m_counter.end();
    for(; itb != ite; itb++)
      {
	out  << "[" << (*itb).first << "," << (*itb).second << "] ";
      }
    // out << "\n";
    return out;
  }
};

// implementation

// Add all the counts from another counter. Used when combining the
// counters from two context that yield the same result when a mask is
// applied to them, e.g. SKLGRF and SKIHRH with mask 110010 (=> SKR).
template<class Alphabet>
void
T_Symbol_counter<Alphabet>::add(const Symbol_counter* const c)
{
  for (typename Symbol_counter_map::const_iterator i = c->iter_begin();
       i != c->iter_end(); ++i)
    this->m_counter[i->first] += i->second;
}


//i===============================================================================
// A sequence of Symbols
//i===============================================================================
template<class Alphabet, class CompletionFunctor>
class T_Sequence_on_alphabet
{
  /*
   * Can be accessed, mutated, sliced (get_width_k_context) and
   * resized. It also implements a strategy defining the action when
   * trying to slice out of bounds.
   */
public:
  typedef typename Alphabet::Symbol        Symbol;
  typedef CompletionFunctor                Completion_functor;
  typedef T_Sequence_on_alphabet<Alphabet, Completion_functor> Sequence;
  typedef T_Context_on_alphabet<Alphabet>  Context;
  
public:
  static Alphabet m_alphabet;
  enum Symbol_completion_flag {RCF_undef, RCF_random_symbol, RCF_fixed_symbol};

private:
  std::vector<Symbol> m_sequence;
  Symbol_completion_flag symbol_completion_flag;

public:

  T_Sequence_on_alphabet(unsigned size): 
    symbol_completion_flag(RCF_undef), m_sequence(size) {}
  Context get_width_k_context(unsigned size, unsigned pos) const;
  
  void set_completion_flag(Symbol_completion_flag f) 
  {
    symbol_completion_flag = f;
  }
  
   Symbol& operator[](unsigned pos) 
  {    
    assert(pos < this->m_sequence.size());
    return this->m_sequence[pos];
  }

  Symbol operator[](unsigned pos) const 
  {
    assert(pos < this->m_sequence.size());
    return this->m_sequence[pos];
  }

  void resize(unsigned size) 
  { 
    this->m_sequence.resize(size);
  }

  unsigned size(void) const 
  {
    return this->m_sequence.size();
  }

  friend std::ostream& operator <<(std::ostream &out, const Sequence& s)
  {
    for(int i = 0;  i < s.m_sequence.size(); i++) 
      out << s.m_sequence[i];
    return out;
  }
};

// implementation

template<class Alphabet, class CompletionFunctor> 
Alphabet T_Sequence_on_alphabet<Alphabet,CompletionFunctor>::m_alphabet;

// return the size symbols before pos as a Context
// Example: sequence: "abcdefghij", size=5, position=8
//                     0123456789
//                  => defgh
// Example: sequence: "abcdefghij", size=5, position=3
//                     0123456789
//                  => XXabc
template<class Alphabet, class CompletionFunctor>
typename T_Sequence_on_alphabet<Alphabet, CompletionFunctor>::Context
T_Sequence_on_alphabet<Alphabet, CompletionFunctor>::
get_width_k_context(unsigned size, unsigned pos) const
{
  assert(pos < this->m_sequence.size());
  assert(symbol_completion_flag != RCF_undef);
  T_Sequence_on_alphabet<Alphabet, CompletionFunctor>::Context cont(size);
  Completion_functor completion_ft;
  for(int i = 0; i < size; i++) 
    {
      int indx = pos - size + i;
      if (indx < 0)
	cont[i] = completion_ft(m_alphabet, symbol_completion_flag == RCF_random_symbol);
      else
	cont[i] = this->m_sequence[indx];
    }
  return cont;
}


//i===============================================================================
// A functor to convert a seq on one alphabet into a seq with a second alphabet
//i===============================================================================
template<class SequenceOne, class SequenceTwo, class MapSymbolOneToSymbolTwo>
class T_Sequence_converter
{
public:
  bool operator()(const SequenceOne& one, SequenceTwo& two, const MapSymbolOneToSymbolTwo& map)
  {
    two.resize(one.size());
    for(int i = 0; i < one.size(); i++)  
      {
	if (map.find(one[i]) == map.end())
	    return false;
	two[i] = map.find(one[i])->second;
      }
    return true;
  }
};


//i===============================================================================
// Krichevsky - Trofimov code length estimation
//i===============================================================================
template<class Alphabet>
class KT_estimator
{
  /*
   * Computes the Krichevsky–Trofimov estimate of the code length
   * needed to encode a sequence statistics given a set of Contexts
   * and their associated Symbol counters.  
   *
   * The statistics here * depend on the mask that has been applied
   * to the sequence.
   */
private:
  typedef T_Context_on_alphabet<Alphabet>         Context;
  typedef T_Symbol_counter<Alphabet>              Symbol_counter;
  typedef T_Context_lexico_less<Context>          Context_cmp;
  // typedef std::map<Context, Symbol_counter*, Context_cmp> Context_to_counter;
  typedef boost::unordered_map<Context, Symbol_counter*> Context_to_counter;

public:
  KT_estimator(void){};
  double code_length_estimate(Context_to_counter& masked_context_counters, 
			      unsigned alphabet_size);
};

// implementation

template<class Alphabet>
double 
KT_estimator<Alphabet>::code_length_estimate(Context_to_counter& masked_context_counters, 
		     unsigned alphabet_size)
{
  unsigned long total_counts = 0, nb_occurring_symbols = 0;
  double halpha = static_cast<double>(alphabet_size) / 2, acc_total = 0, acc = 0;
  
  // for all masked contexts
  for (typename Context_to_counter::const_iterator it = masked_context_counters.begin();
       it != masked_context_counters.end(); ++it)
    {
      acc = 0;
      nb_occurring_symbols = 0;
      total_counts = 0;
      // number of occurences of each symbol with the current masked context
      Symbol_counter* sc = it->second;
      // for each symbol
      for (typename Symbol_counter::Symbol_counter_map::const_iterator jt = sc->iter_begin(); 
	   jt != sc->iter_end(); ++jt)
	{
	  unsigned long current_counts = jt->second;
	  total_counts += current_counts;
	  nb_occurring_symbols++;
	  acc -= lgamma(current_counts + 0.5);
	}
      
      acc -= (alphabet_size - nb_occurring_symbols) * 0.5 * M_LNPI
	+ lgamma(halpha) - lgamma(total_counts + halpha) - halpha * M_LNPI;
      acc_total += acc;
    }
  // convert log from base e to base 2
  return acc_total / M_LN2;
}


//i===============================================================================
// Context: statistics
//i===============================================================================
template<class Alphabet, class CompletionFunctor>
class T_Sequence_context_based_analyzer
{
  /*
   * Main class for the analysis. Gathers sequence statistics
   * (Contexts and symbols occurences) and runs the code length
   * computation.
   */
public:
  typedef T_Sequence_on_alphabet<Alphabet, CompletionFunctor>        Sequence;
  typedef T_Context_on_alphabet<Alphabet>         Context;
  typedef T_Symbol_counter<Alphabet>              Symbol_counter;
  typedef T_Context_lexico_less<Context>          Context_cmp;  
  // typedef std::map<Context, Symbol_counter*, Context_cmp> Context_to_counter;
  typedef boost::unordered_map<Context, Symbol_counter*> Context_to_counter;

private:
  unsigned m_max_context_size;
  std::ofstream m_out_fs;
  Context_to_counter m_context_to_counter;
  Symbol_counter m_symbol_counter;
  unsigned long total_data_length;
  

public:
  T_Sequence_context_based_analyzer(void):
    m_max_context_size(0), 
    m_out_fs(), 
    m_context_to_counter(), 
    m_symbol_counter(), 
    total_data_length(0)
  {}
  
  T_Sequence_context_based_analyzer(unsigned mcs, std::string& out_fname):
    m_max_context_size(mcs),
    m_out_fs(out_fname.c_str()),
    m_context_to_counter(), 
    m_symbol_counter(), 
    total_data_length(0)
  {}
  
  ~T_Sequence_context_based_analyzer(void)
  {
    // typename std::map<Context, Symbol_counter*>::iterator itb = this->m_context_to_counter.begin(), ite = this->m_context_to_counter.end();
    // typename boost::unordered_map<Context, Symbol_counter*>::iterator itb = this->m_context_to_counter.begin(), ite = this->m_context_to_counter.end();
    typename Context_to_counter::iterator itb = this->m_context_to_counter.begin(), ite = this->m_context_to_counter.end();
    for(; itb != ite; itb++) 
      delete (*itb).second;
    this->m_out_fs.close();
  }

  Symbol_counter* get_counter(Context_to_counter& c2c, const Context& c);
  bool process_one_sequence(Sequence& seq);
  double get_minimal_code_length_from_frequencies(void);
  void run_exhaustive_evaluation(unsigned alphabet_size, unsigned verbosity,
				 bool is_quiet);
  void dump_statistics(void);
 
  void set_max_context_size(unsigned s)
  {
    this->m_max_context_size = s;
  }
};

// implementation

// Get the Symbol_counter associated to a given context
template<class Alphabet, class CompletionFunctor>
T_Symbol_counter<Alphabet>*
T_Sequence_context_based_analyzer<Alphabet,CompletionFunctor>::
get_counter(Context_to_counter& c2c, const Context& c)
{
  // typename std::map<Context, Symbol_counter*, Context_cmp>::const_iterator itf = c2c.find(c);
  // typename boost::unordered_map<Context, Symbol_counter*>::const_iterator itf = c2c.find(c);
  typename Context_to_counter::const_iterator itf = c2c.find(c);
  if (itf != c2c.end()) 
    return (*itf).second;  
  Symbol_counter* counter = new Symbol_counter;  
  c2c[c] = counter;
  return counter;
}

// Update the statistics for one sequence
template<class Alphabet, class CompletionFunctor>
bool 
T_Sequence_context_based_analyzer<Alphabet,CompletionFunctor>::
process_one_sequence(Sequence& seq)
{
  for (unsigned i = 0; i < seq.size(); i++)
    if (! Sequence::m_alphabet.is_valid(seq[i]))
      return false;
  for(unsigned i = 0; i < seq.size(); i++)
    {
      Context c = seq.get_width_k_context(this->m_max_context_size, i);
      Symbol_counter* counter = get_counter(this->m_context_to_counter, c);
      counter->increment(seq[i]);
      this->m_symbol_counter.increment(seq[i]);
      total_data_length++;
    }
  return true;
}


// Returns the minimum code length achievable with full knowledge of
// the characters frequencies adn assuming no masks have been
// used. Essentially, all masks with a code length below this value
// have picked up some information
template<class Alphabet, class CompletionFunctor>
double 
T_Sequence_context_based_analyzer<Alphabet,CompletionFunctor>::
get_minimal_code_length_from_frequencies(void)
{
  double acc = 0;
  for (typename Symbol_counter::Symbol_counter_map::const_iterator it = this->m_symbol_counter.iter_begin(); 
       it != this->m_symbol_counter.iter_end(); ++it)
    {
      double count = static_cast<double>(it->second);
      // -log(prod_i (p_i ^ n_i)) in log space. with p_i frequency of symbol i and
      // n_i number of occurences of symbol i
      acc -= log2(count / this->total_data_length) * count;
    }
  return(acc);
}


// Evaluate the code length needed to encode the sequence for every
// Mask.  this->m_context_to_counter must have been filled through
// prior calls to process_one_sequence()
template<class Alphabet, class CompletionFunctor>
void 
T_Sequence_context_based_analyzer<Alphabet,CompletionFunctor>::
run_exhaustive_evaluation(unsigned alphabet_size, unsigned verbosity,
			  bool is_quiet)
{
  // masks generated by lexicographic order
  Masks_generator mask_generator(this->m_max_context_size, -1, is_quiet);
  KT_estimator<Alphabet> estimator;
 
  // minimal code length
  this->m_out_fs << "Min" << " " 
		 << this->get_minimal_code_length_from_frequencies() << " " 
		 << "-1" << " " << "-1" 
		 << std::endl;

  // for all possible masks of maximum order this->m_max_context_size
  while(! mask_generator.is_done())
    {
      // records the number of occurences of symbols with masked contexts
      Context_to_counter masked_context_to_counter;
      // get the current mask
      Mask mask = mask_generator.current_mask();

      // all the contexts encountered in the data
      for (typename Context_to_counter::const_iterator i = this->m_context_to_counter.begin(); 
	   i != this->m_context_to_counter.end(); ++i)
	{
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
      if (verbosity > 1)
	{
	  this->m_out_fs << "Statistics for all masked contexts: " << std::endl;
	  for(; mitb != mite; mitb++)
	    {
	      Context context = mitb->first;
	      Symbol_counter* counter = mitb->second;
	      this->m_out_fs << context << " : " << *counter << std::endl;
	    }
	}
    
      // code length estimation of the current mask
      double code_length = estimator.code_length_estimate(masked_context_to_counter, alphabet_size);
      this->m_out_fs << mask << " " << code_length << " " 
		   << mask.order() << " " << mask.width() 
		   << std::endl;
      mask_generator.next();
    
      // delete the masked Context counter
      // for (typename std::map<Context, Symbol_counter*>::iterator it = masked_context_to_counter.begin(); 
      // for (typename boost::unordered_map<Context, Symbol_counter*>::iterator it = masked_context_to_counter.begin(); 
      for (typename Context_to_counter::iterator it = masked_context_to_counter.begin(); 
	   it != masked_context_to_counter.end(); ++ it)
	delete it->second;
    }
}

template<class Alphabet, class CompletionFunctor>
void 
T_Sequence_context_based_analyzer<Alphabet, CompletionFunctor>::
dump_statistics(void)
{
  typename Context_to_counter::const_iterator itb =  this->m_context_to_counter.begin(), ite =  this->m_context_to_counter.end();

  this->m_out_fs << "\nStatistics for all contexts found:\n";
  for(; itb != ite; itb++)
    {
      Context context = (*itb).first;
      Symbol_counter* counter = (*itb).second;
      
      this->m_out_fs << context << " : " << *counter << "\n";
    }
}

#endif

