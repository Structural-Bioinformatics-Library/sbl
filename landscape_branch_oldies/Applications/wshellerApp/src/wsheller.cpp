//#include"Application_manager_blind_sheller.h"

#define NO_FILTER_AS
#define NO_ONE_ALPHA

// todolist:


// -- we need a default output name

// -- function from ESBTL for H atoms from atomname : mail to sebastien

// -- distances to shell one : to be consistent, use incident_edges

// remarks:
// - to get the min : std::min_element -> no need to sort
// - for the median : use std::nth_element()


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



namespace boost_po = boost::program_options;
using namespace std;

#include "wsheller_engine.cpp"


// Application manager: class declaration
//i===============================================================================
class Application_manager_blind_sheller{
  
protected:
  std::string ifname; //Input file
  std::string ofname; //output file
  
public:  
  Application_manager_blind_sheller()
  {}
  
 //read command line
  int parse_command_line(int argc, char*argv[]);

  // Molecular data  
  void load_pdb_conformation(std::string& input_file_name,Points_3& protein,Points_3& water);
  //run application
  void run_application();

};


// Application manager: implementation
//i===============================================================================

int Application_manager_blind_sheller::parse_command_line(int argc, char *argv[])
{
  try{
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce help message.")
      ("input_file,f", boost_po::value<std::string>(), "Input PDB file")
      ("shelling_order,s",boost_po::value<int>(), "Number of water shells (>0)")
      ("output_file,o", boost_po::value<std::string>(), "Name of the output pdb file")
      ("wradius,r",boost_po::value<double>(), "Water radius to define the Solvent Accessible Model. \
Default is 1.4A")
      ("SO_policy_AS,a",boost_po::value<bool>(), "Strategy to compute the shelling order: \n\
true: walk on edges of the 0-shape (default);\n\
false: walk on edges of the regular triangulation")
("occupancy_policy,p", boost_po::value<std::string>(), "Selecting policy to select atoms with occupancy not equal to 1.\nAllowed values are:\n\
 -p forbidden (default)\n\
 -p all\n -p none\n\
 -p max\n\
 -p min\n\
 -p \"list_of_atoms_serial_numbers\"")
      ;
    boost_po::variables_map vm;  
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 
    
    if (vm.count("help")) {
      std::cout << desc << "\n";
      return EXIT_FAILURE;
    }
    
    if(vm.count("input_file"))  this->ifname    = vm["input_file"].as<std::string>();    
    
    if(vm.count("shelling_order"))  {
      Water_shells_selector::max_SO = vm["shelling_order"].as<int>();
      if (Water_shells_selector::max_SO<=0) {
	std::cerr << "The number of water shells must be >= 1";
	return EXIT_FAILURE;
      }
    }
    if(vm.count("output_file"))  this->ofname    = vm["output_file"].as<std::string>();
    else { 
      size_t pdb_pos = this->ifname.find(".pdb");
      
      std::string str = this->ifname;
      str.replace(pdb_pos,pdb_pos+4,"");
      boost::format name("%s_layer_%s.pdb");
      name% str; name % Water_shells_selector::max_SO;
      this->ofname = name.str() ;
         }
    
    if(vm.count("wradius"))  {Water_shells_selector::wradius = vm["wradius"].as<double>();
      if (Water_shells_selector::wradius <= 0.){
	std::cerr << "The water radius used to define the SAS model must be >= 0.";
	return EXIT_FAILURE;
      }
    }
    if(vm.count("SO_policy_AS"))  Water_shells_selector::SO_policy_AS= vm["SO_policy_AS"].as<bool>();

    if (vm.count("occupancy_policy")) {
      std::string str=vm["occupancy_policy"].as<std::string>();
      if (str == "forbidden")   {Water_shells_selector::occupancy_mode=OP_FORBIDDEN; }
	else if (str == "all")  {Water_shells_selector::occupancy_mode=OP_ALL; }
	else if (str == "none") {Water_shells_selector::occupancy_mode=OP_NONE; }
	else if (str == "max")  {Water_shells_selector::occupancy_mode=OP_MAX;}
	else if (str == "min")  {Water_shells_selector::occupancy_mode=OP_MIN;}
	else{
	  assert(0);//xfc:plug the list, see AppliManager_intervor.cpp
	  /*
	  Water_shells_selector::occupancy_mode=OP_LIST;
	  try{
	    std::cout << str << "done\n";exit(0);
	    extract_unsigned_from_string(str,std::back_inserter(occupancy_selection));
	  }
	  catch(const boost::bad_lexical_cast&){
	    std::cerr << str << "\n";
	    std::cerr << "Fatal error: Unrecognized occupancy policy\n";
	    exit(EXIT_FAILURE);        
	  }
	  */
	}//end else
    }//end occupancy
  }
  catch(std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }
  return EXIT_SUCCESS;
}


void Application_manager_blind_sheller::run_application(){
  Water_shells_selector wls;
  wls.select_water_shells(ifname,ofname);
}


// Main
//i===============================================================================
/*!

Description: see web_wsheller/index.php

IMPLEMENTATION DETAILS

-- first, one computes the a-shape of the atoms. 

-- next, one walks on the incident atoms. That is, for a given vertex:

* collect the incident edges; consider en edge e

* for edge e, one walks along it provided that is it
* singular/regular/interior in the 0-shape 

Then the protein atoms and the oxygen atoms close up to the chosen
shelling order (layer) are written to the new pdb file together with
the hydrogen atoms retrieved by accessing from an index to atom map,
the two entries that follow an oxygen atom(index-wise)

**/

int main(int argc, char *argv[])
{

  Application_manager_blind_sheller app;
 
  if (app.parse_command_line(argc, argv) != EXIT_FAILURE){
      app.run_application();
      return EXIT_SUCCESS;
  }
  else return EXIT_FAILURE;
}
 
