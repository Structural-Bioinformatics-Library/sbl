#ifndef _APPLI_MANAGER_HPP_
#define _APPLI_MANAGER_HPP_

#include <cstdlib>
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <map>

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/serialization/map.hpp>
#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>

#include "../parsing/Parsing.hpp"
#include "Context_counters.hpp"

class Application_manager{

private:
  typedef char                              Alphabet_type;
  typedef T_Alphabet_as_set<Alphabet_type>  Alphabet;
  typedef T_Completion_functor<Alphabet>    Completion_functor;
  typedef std::map<typename Alphabet::Symbol, typename Alphabet::Symbol>  Alphabet_map;
  
  typedef T_Sequence_context_based_analyzer<Alphabet, Completion_functor> Sequence_analyzer;
  
  typedef typename Sequence_analyzer::Sequence                            Sequence;
  typedef typename Sequence_analyzer::Context                             Context;
  typedef typename Sequence_analyzer::Symbol_counter                      Symbol_counter;
  typedef T_Sequence_converter<Sequence, Sequence, Alphabet_map>          Sequence_converter;

private:
  boost::program_options::variables_map vm;
    std::ofstream log_stream;

public:
  Application_manager(void) {}

  ~Application_manager(void) {}

  void parse_command_line(int argc, char*argv[]);

  //get an alphabet conversion map from a boost xml serialized file
  Alphabet_map get_map_from_file(std::string fname);
  
  void run_application(void);
};

#endif
