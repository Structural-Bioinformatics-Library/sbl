#ifndef _APPLI_MANAGER_BLIND_SHELLER_H_
#define _APPLI_MANAGER_BLIND_SHELLER_H_

#include <cstdlib>
#include <stdio.h>
#include <iostream>
#include <fstream>

#include <string>
#include <list>
#include <vector>

#include <sys/types.h>
#include <dirent.h>
#include <errno.h>

#include <boost/format.hpp>
#include <boost/progress.hpp>
#include <boost/program_options.hpp>
#include <boost/regex.hpp>

#include "wsheller.cpp"
using namespace std;


class Application_manager_blind_sheller{
  
protected:
  static int max_char_per_line;//to read inputfiles
  std::string ifname; //Input file
  
  int max_SO;// max SO allowed

public:  
  

 //read command line
  void parse_command_line(int argc, char*argv[]);

  // Molecular data  
  void load_pdb_conformation(std::string& input_file_name,Points_3& protein,Points_3& water);
  //run application
  void run_application();

};


#endif
