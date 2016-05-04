#include "Appli_manager.hpp"

namespace boost_po = boost::program_options;

using namespace std;

//================================================================================
// command line
//================================================================================
void 
Application_manager::
parse_command_line(int argc, char *argv[])
{
  try {
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")

      ("input-file,i", boost_po::value<std::string>(), "Sequence file to be treated")

      ("fasta-format,f", boost_po::value<bool>()->default_value(false)->implicit_value(true),
       "The input file format is fasta")

      ("context-length,k", boost_po::value<unsigned int>(), "Length of the context (e.g. maximum sequence length - 1)")

      ("file-alphabet,a", boost_po::value<std::string>()->default_value("amino_acid_alphabet_symbols.xml"), 
           "Name of the file containing the alphabet used to read the sequences.")

      ("analysis-alphabet,b", boost_po::value<std::string>()->default_value("None"), 
           "Name of the file containing the alphabet used for analysis.")

      ("alphabet-conversion-map,m", boost_po::value<std::string>()->default_value("None"), 
           "Name of the file containing the map from file-alphabet to analysis-alphabet.")

      ("positional-info,p", boost_po::value<bool>()->default_value(false)->implicit_value(true),
           "Use a special symbol when the context is out of the sequence")

      ("verbose,v", boost_po::value<unsigned int>()->default_value(0), "Verbosity level in {0,1,2}")

      ("quiet,q", boost_po::value<bool>()->default_value(false)->implicit_value(true),
           "Don't show the progress bar for batch runs")
      ;
      
    //transfer command line arguments to variable this->vm
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), this->vm);
    boost_po::notify(this->vm); 
    if (this->vm.count("help") || 
	! this->vm.count("input-file") ||
	! this->vm.count("context-length"))
      {
	std::cerr << desc << std::endl; 
	exit(EXIT_FAILURE);
      }
    // if an alphabet for analysis is supplied, the map must be as well
    if (this->vm.count("analysis-alphabet") && ! this->vm.count("alphabet-conversion-map"))
      {
	std::cerr << "Please provided a map from file-alphabet to analysis-alphabet (-m)" << std::endl; 
	exit(EXIT_FAILURE);
      }
  }
  catch(std::exception& e) 
    {
      std::cerr << "Error: " << e.what() << "\n";
      std::exit(1);
    }  
}


Application_manager::Alphabet_map 
Application_manager::
get_map_from_file(std::string fname)
{
  Alphabet_map map; 
  std::ifstream ifs(fname.c_str());
  // scope to close the archive before the file handle
  {
    assert(ifs.good());
    boost::archive::xml_iarchive ia(ifs);
    ia >> boost::serialization::make_nvp("alphabet_map", map);
    // DEBUG
    // std::cerr << map.size() << std::endl;
  }
  ifs.close();
  return map;
}


void 
Application_manager::
run_application(void)
{
  // parameters
  std::string fpath(                            this->vm["input-file"].as<std::string>() );
  std::string fname =                           boost::filesystem::path(fpath).stem().string();
  bool is_fasta_format =                        this->vm["fasta-format"].as<bool>();
  std::string file_alphabet_fname(              this->vm["file-alphabet"].as<std::string>() );
  std::string analysis_alphabet_fname(          this->vm["analysis-alphabet"].as<std::string>() );
  std::string alphabet_map_fname(               this->vm["alphabet-conversion-map"].as<std::string>() );
  unsigned int max_context_len =                this->vm["context-length"].as<unsigned int>();
  bool special_out_of_sequence_symbol =         this->vm["positional-info"].as<bool>();
  unsigned int verbosity =                      this->vm["verbose"].as<unsigned int>();
  bool is_quiet =                               this->vm["quiet"].as<bool>();
  
  bool convert_alphabet = false;
  
  Sequence_parser *parser;
  std::string line;
  std::string outfile = fname;
  std::string log_fname = fname;

  if (is_fasta_format)
    parser = new Fasta_parser(fpath);
  else
    parser = new Line_parser(fpath);
  
  // take the alphabet_map and analysis_alphabet file names only if
  // there is an alternative alphabet for the analysis
  if(analysis_alphabet_fname != "None"){
    assert(alphabet_map_fname != "None");
    convert_alphabet = true;
  }
   
  // specify some parameters in the file name
  if (convert_alphabet)
    {
      std::string alpha_conv = "_alpha-conv";
      outfile += alpha_conv;
      log_fname += alpha_conv;
    }
  if (special_out_of_sequence_symbol)
    {
      outfile += "_pos.out";
      log_fname += "_pos_log.txt";
    }
  else
    {
      outfile += "_npos.out";
      log_fname += "_npos_log.txt";
    }

  this->log_stream.open(log_fname.c_str());
  assert(this->log_stream.good());

  this->log_stream << "Parameters:" << std::endl
		   << "    Processed file: " << fpath << std::endl
		   << "    Maximum context length: " << max_context_len << std::endl
		   << "    Use a special symbol if out of the sequence: "
		   << (special_out_of_sequence_symbol ? "yes" : "no") << std::endl
		   << "    Verbosity level: " << verbosity << std::endl
		   << "    File alphabet file name: " << file_alphabet_fname << std::endl
		   << "    Analysis alphabet file name: " << analysis_alphabet_fname << std::endl
		   << "    Alphabet conversion map file name: " << alphabet_map_fname << std::endl
		   << std::endl;

  
  Sequence_analyzer sana(max_context_len, outfile);
  Sequence_converter sequence_converter;
  
  /*
    Alphabet alphabet;
  // Create the alphabet archive. Just for testing purpose, should not 
  // be part of the actual code
  char amino[] = {'a','c','d','e','f','g','h','i','k','l','m','n','p','q','r','s','t','v','w','y'};
  char special = 'X';
  std::string alpha_fname("amino_acid_alphabet_symbols.xml");
  std::set<typename Alphabet::Symbol> a (amino, amino+20);
  alphabet = Alphabet(a, special);
  std::cerr << "HI" <<std::endl;
  alphabet.save_to_xml(alpha_fname);
  std::cerr << "there" <<std::endl;
  alphabet = Alphabet(alpha_fname);
  std::cerr << "you" <<std::endl;
  Sequence::m_alphabet = alphabet;
  */
  
  /*
  //:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
  // classes
  // h:small hydrophobic, H: large hydrophobic, P: polar, p:proline, a: acidic, b:basic
  Alphabet_map alphabet_map;
  alphabet_map['a'] = 'h';
  alphabet_map['c'] = 'h';
  alphabet_map['d'] = 'a';
  alphabet_map['e'] = 'a';
  alphabet_map['f'] = 'H';
  alphabet_map['g'] = 'h';
  alphabet_map['h'] = 'b';
  alphabet_map['i'] = 'h';
  alphabet_map['k'] = 'b';
  alphabet_map['l'] = 'h';
  alphabet_map['m'] = 'h';
  alphabet_map['n'] = 'P';
  alphabet_map['p'] = 'p';  
  alphabet_map['q'] = 'P';  
  alphabet_map['r'] = 'b';  
  alphabet_map['s'] = 'P';  
  alphabet_map['t'] = 'P';  
  alphabet_map['v'] = 'h';  
  alphabet_map['w'] = 'H';  
  alphabet_map['y'] = 'H';
  std::ofstream ofs("alphabet_conversion_map.xml");
  assert(ofs.good());
  boost::archive::xml_oarchive oa(ofs);
  oa << boost::serialization::make_nvp("alphabet_map", alphabet_map);
  ofs.close();
  exit(EXIT_SUCCESS);
  
  //:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
  */

  this->log_stream << "Building file alphabet from file " << file_alphabet_fname << " ..." << std::endl;
  Alphabet file_alphabet(file_alphabet_fname); // to read the file
  this->log_stream << "    File alphabet size: " << file_alphabet.get_size() << std::endl; 

  Alphabet analysis_alphabet;                  // for the analysis
  Alphabet_map alphabet_conversion_map;
  unsigned analysis_alphabet_size;             // also depends on special_out_of_sequence_symbol
  if (convert_alphabet)
    {
      this->log_stream << "Building analysis alphabet from file " << analysis_alphabet_fname << " ..." << std::endl;
      analysis_alphabet = Alphabet(analysis_alphabet_fname);
      alphabet_conversion_map = get_map_from_file(alphabet_map_fname);
    } 
  else 
    {
      analysis_alphabet = file_alphabet;
    }
  if (special_out_of_sequence_symbol)
    analysis_alphabet_size = analysis_alphabet.get_size() + 1;
  else
    analysis_alphabet_size = analysis_alphabet.get_size();
  this->log_stream << "    Analysis alphabet size: " << analysis_alphabet_size << std::endl;

  Sequence::m_alphabet = analysis_alphabet; // set the alphabet which will be used by the Sequence_analyzer

  this->log_stream << "Computing sequence statistics ..." << std::endl;
  while (parser->get_next_entry(line))
    {
      Sequence seq(line.length());
      if (special_out_of_sequence_symbol)
	seq.set_completion_flag(Sequence::RCF_fixed_symbol);
      else
	seq.set_completion_flag(Sequence::RCF_random_symbol);
      for (unsigned i = 0; i < line.length(); i++)
	seq[i] = line[i];
      // DEBUG
      // this->log_stream << "Sequence:" << seq << std::endl;
      bool is_valid_sequence = false;
      if (convert_alphabet)
	{
	  Sequence converted_sequence(seq);
	  is_valid_sequence = sequence_converter(seq, converted_sequence, alphabet_conversion_map);
	  // double check, probably paranoid
	  if(is_valid_sequence)
	    is_valid_sequence = sana.process_one_sequence(converted_sequence);
	}
      else 
	{
	  is_valid_sequence = sana.process_one_sequence(seq);
	}
      // invalid character in the sequence
      if (! is_valid_sequence)
	this->log_stream << "Discarded: " << seq << std::endl;
    }
  
  this->log_stream << "Evaluating masks ..." << std::endl << std::endl;
  sana.run_exhaustive_evaluation(analysis_alphabet_size, verbosity, is_quiet);
  
  if (verbosity > 0)
    sana.dump_statistics();

  this->log_stream << "Run Successfull" << std::endl;
  this->log_stream.close();
  delete parser;
}
