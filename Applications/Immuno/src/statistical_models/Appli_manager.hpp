#ifndef _APPLI_MANAGER_H_
#define _APPLI_MANAGER_H_

#include <boost/program_options.hpp>
#include <cstdlib>
#include <stdio.h>
#include <iostream>

#include "Context_counters.hpp"
#include "Parsing.hpp"

class Application_manager{

private:
  typedef T_Alphabet_as_set<char>               Alphabet_char;
  typedef T_Completion_functor<Alphabet_char>   Completion_functor;
  
  typedef T_Sequence_context_based_analyzer<Alphabet_char, Completion_functor> Sequence_analyzer;
  
  typedef typename Sequence_analyzer::Sequence             Sequence;
  typedef typename Sequence_analyzer::Context              Context;
  typedef typename Sequence_analyzer::Symbol_counter       Symbol_counter;
  typedef std::map<Sequence::Symbol, Sequence::Symbol>     Alphabet_map_char;
  typedef T_Sequence_converter<Sequence, Sequence, Alphabet_map_char> Sequence_converter_char;
  
private:
  boost::program_options::variables_map vm;
public:
  Application_manager(void) {}

  ~Application_manager(void) {}

  //read command line
  void parse_command_line(int argc, char*argv[]);

  //get a alphabet conversion map from a boost xml serialized file
  Alphabet_map_char get_map_from_file(std::string fname);
  
  //run the application
  void run_application(void);
};

#endif
