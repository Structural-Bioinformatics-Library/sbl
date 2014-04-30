#ifndef _CONTEXT_COUNTERS_HPP_
#define _CONTEXT_COUNTERS_HPP_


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


};

//i===============================================================================
// A class to count the number of occurences of each symbol
// Agnostic wrt the Sequence type
//i===============================================================================
template<class Alphabet>
class T_Symbol_counter{

public:
  typedef typename Alphabet::Symbol_type     Symbol_type;
  typedef std::map<Symbol_type, unsigned>    Symbol_counter;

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
  typedef T_Context_on_alphabet<Alphabet>  Context;
  
protected:
  

public:
  // the previous k symbols
  Context get_width_k_context() const;

  // upon applying the mask
  Context get_width_k_context(const Mask& mask) const;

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
  std::map<Context_on_alphabet, Symbol_counter> context_to_counter;

public:

  void process_one_sequence(Sequence& seq);

};



#endif

