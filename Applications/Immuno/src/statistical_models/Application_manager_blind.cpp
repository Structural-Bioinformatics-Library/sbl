//#include <boost/timer/timer.hpp>
#include <fstream>

#include "Application_manager_blind.h"

#include "stats.h"
#include "statmodel.h"
#include "DataReader.h"
#include "ExhaustiveEval.h"
//#include "ExhaustiveEval_multithreaded.h"

namespace boost_po = boost::program_options;

//================================================================================
// command line
//================================================================================
void Application_manager_blind::parse_command_line(int argc, char *argv[]){
  try{
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("input-file,i", boost_po::value<std::string>(), "Fasta file to be treated")
      ("context-length,k", boost_po::value<unsigned int>(), "Length of the context (maximum sequence length - 1)")
      ("output-file,o", boost_po::value<std::string>()->default_value("out.txt"), "Name of the output file")
      ("positional-info,p", "Uses a special symbol when the context is out of the sequence")
      ;
      
    //transfer command line to variable this->vm
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), this->vm);
    boost_po::notify(this->vm); 
    //pull back values into static class variables
    if (this->vm.count("help") || 
	!this->vm.count("input-file") ||
	!this->vm.count("context-length")){
      std::cerr << desc << std::endl; 
      exit(EXIT_FAILURE);
    }    
  }
  catch(std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }
  
  
}

void Application_manager_blind::run_application(){
  
  //TreeAlphabet::init(); //required for WLSTM (trees)

  std::string filename(this->vm["input-file"].as<std::string>());
  unsigned int k = this->vm["context-length"].as<unsigned int>();
  std::string file_name = this->vm["output-file"].as<std::string>();
  bool positional_info = (bool) this->vm.count("positional-info");
  std::ofstream ofs (file_name.c_str());
  unsigned int discarded_sequences = 0;
 
  cout <<  "File: " << filename << endl;
  cout << "Context size: " << k  <<endl;
  cout << "Positional information: " << (positional_info ? "Yes" : "No") << endl;  
  cout<<"HARD SETTINGS (sizebounds.h)"<<endl;
  cout<<"ALPHABET CARD "<<ALPHABET_CARD<<endl;
  cout<<"ALPHABET BITS "<<ALPHABET_BITS<<endl;
  cout<<"MAX_CXT (MUST BE GREATER THAN MACHINE WORD SIZE) "<<MAX_CXT<<endl;
  //cout<<"ULLONG_MAX for pruned states counting "<<ULLONG_MAX<<endl;
  cout<<"max hash table LOAD FACTOR: "<<1.0/FACTOR<<endl;
  
  stats<statmodel_hashed> sts;
  // unsigned k=23; //context size = L-1
  discarded_sequences = readAndCollect(filename, sts, k, positional_info);
  std::cout << "Discarded sequences: " <<  discarded_sequences << std::endl;
  //sts.print(STAT_VERBOSE);
  
  std::cout << "Starting evaluation..." << std::endl;
  exhaustiveEvaluation(sts.model(), k, ofs);
  ofs.close();
}
