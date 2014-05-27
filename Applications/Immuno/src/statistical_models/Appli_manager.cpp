#include <fstream>

#include "Appli_manager.hpp"


namespace boost_po = boost::program_options;

using namespace std;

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

#include "Context_counters.hpp"
#include "Parsing.hpp"

typedef T_Alphabet_as_set<char>                          Alphabet_char;
typedef T_Sequence_context_based_analyzer<Alphabet_char> Sequence_analyzer;

typedef typename Sequence_analyzer::Sequence             Sequence;
typedef typename Sequence_analyzer::Context              Context;
typedef typename Sequence_analyzer::Symbol_counter       Symbol_counter;

void Application_manager_blind::run_application(){
  std::string fn = "test.txt";
  Line_parser lp(fn);
  std::string line;
  Sequence_analyzer sana;
  while (lp.get_next_entry(line)){
    Sequence seq(line.length());
    for (int unsigned i = 0; i < line.length(); i++)
      seq[i] = line[i];
    std::cout << "Sequence:" << seq << std::endl;
    sana.process_one_sequence(3, seq);
  }
  sana.dump_statistics();
}
