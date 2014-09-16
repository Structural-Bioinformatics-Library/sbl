#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <boost/assign/list_of.hpp>
#include <map>
#include <cstdlib>


#include <SBL/Models/PDB_file_loader.hpp>

// TODO: handle the case where the chain IDs do not exist
// TODO replace hardcoded Needle's parameters
// TODO report the matching of sequences onto the structures
// TODO: match the atoms of matched residues
// TODO: (Much) Later. Generalize to multiple alignments? 

class PDB_sequence_alignment{

private:
  typedef typename ESBTL::Molecular_system<ESBTL::Default_system_items, CGAL::Point_3<CGAL::Filtered_kernel<ESBTL::CGAL::Kernel_with_atom<double> > >  > molecular_system;
  SBL::Models::T_PDB_file_loader<> file_loader;
  std::vector<char> chain_ids;

private:
  float _get_identity(std::string& line);
  void _get_sequences(std::vector<std::string> &sequences);
  void _align(std::vector<std::string> &sequences, 
	      std::vector<std::string> &aligned_sequences, float* identity);
  
  class Three_letters_to_one_letter_aa_code
  {
  private:
    const static std::map<std::string, char> t_to_o;
  public:
    Three_letters_to_one_letter_aa_code(){}
    char operator()(std::string &tlc)
    {
      std::map<std::string, char>::const_iterator it = this->t_to_o.find(tlc);
      if (it == this->t_to_o.end())
	{
	  std::cerr << "Three_letters_to_one_letter_aa_code::operator() Error: Unknown residue: " 
		    << tlc << std::endl;
	  exit(EXIT_FAILURE);
	}
      return it->second;
    }  
  };

public:
  PDB_sequence_alignment():
    file_loader(SBL::Models::T_PDB_file_loader<>()),
    chain_ids(std::vector<char>())
  {}

  void parse_command_line(int argc, char **argv);
  void align(void);
  // match atoms()
 };

 const std::map<std::string, char> PDB_sequence_alignment::Three_letters_to_one_letter_aa_code::t_to_o = 
		       boost::assign::map_list_of("ALA",'A') ("CYS",'C') ("ASP",'D') 
		       ("GLU",'E') ("PHE",'F') ("GLY",'G') ("HIS",'H') ("ILE",'I') 
		       ("LYS",'K') ("LEU",'L') ("MET",'M') ("ASN",'N') ("PRO",'P') 
		       ("GLN",'Q') ("ARG",'R') ("SER",'S') ("THR",'T') ("VAL",'V') 
		       ("TRP",'W') ("TYR",'Y');

// get the identity value of the two equences. Assumes 
// the -aformat option was given the "markx10" value
// Example:
// # Identity:     116/330 (35.2%)
float PDB_sequence_alignment::_get_identity(std::string& line)
{
  std::istringstream iss(line);
  std::string dummy1, dummy2, dummy3, identity_str;
  float identity;
  iss >> dummy1 >> dummy2 >> dummy3 >> identity_str;
  // eliminate "(" and "%)"
  unsigned percent_sign_pos = identity_str.find('%');
  identity = atof(identity_str.substr(1, percent_sign_pos - 1).c_str());
  return identity;
}

void PDB_sequence_alignment::parse_command_line(int argc, char **argv)
{
  std::string error_msg;  

  // options from the file_loader
  boost::program_options::options_description desc = *(this->file_loader.get_options());
  // add extra options
  desc.add_options()
    ("help,h", "produce this help message")
    ("chain-id,c", boost::program_options::value<std::vector<char> >(&this->chain_ids)->composing(), "Chains to be aligned (one per PDB file)")
    ;
  
  // parse and store values
  boost::program_options::command_line_parser parser(argc, argv);
  boost::program_options::variables_map vm;
  parser.allow_unregistered().options(desc);
  boost::program_options::parsed_options parsed = parser.run();
  boost::program_options::store(parsed, vm); 
  boost::program_options::notify(vm); // recognized options
  std::vector<std::string> unknown_options = boost::program_options::collect_unrecognized(parsed.options, boost::program_options::include_positional);
  
  // Checks
  if (vm.count("help"))
    {
      std::cout << desc << std::endl;
      exit(EXIT_SUCCESS);
    }

  if (!this->file_loader.check_options(error_msg))
    {
      std::cerr << error_msg << std::endl;
      exit(EXIT_FAILURE);
    }

  if (!unknown_options.empty())
    {
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(), unknown_options.end(),
		std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
}

// extract the residue sequences from two PDB files
void  PDB_sequence_alignment::_get_sequences(std::vector<std::string> &sequences)
{  
  // checks
  if (this->file_loader.get_number_of_data() != 2)
    {
      std::cout << "error: two files should be provided" << std::endl;
      exit(EXIT_FAILURE);
    } 
  
  if (this->chain_ids.size() != 2)
    {
      std::cout << "error: two chains IDs should be provided" << std::endl;
      exit(EXIT_FAILURE);
    }  

  // for each (of the two mandatory) file(s)
  for (unsigned i = 0; i < this->file_loader.get_number_of_data(); i++)
    {
      std::stringstream ss;
      // get all data from the file
      molecular_system::Model mol_mod = this->file_loader.get_data(i).get_model(this->file_loader.get_model_number());
      // get the chain we are interested in
      molecular_system::Model::Chain mol_chain = mol_mod.get_chain(this->chain_ids[i]);
      // iterators on the residues of the chain
      ESBTL::Molecular_model<molecular_system>::Chain::Residues_iterator it = mol_chain.residues_begin(),
	end = mol_chain.residues_end();  
      Three_letters_to_one_letter_aa_code aa_converter;
      
      // convert and store the sequence
      for (; it != end; ++it)
	ss << aa_converter((*it).residue_name());
      sequences.push_back(ss.str());
    }
  
  // DEBUG
  //for (unsigned i = 0; i < sequences.size(); i++)
  //  std::cout << sequences[i] << std::endl;
}

// Create the files containing the sequences to be aligned
// Run Needle on those files
// parse the resulting file to extract the identity percentage and the matching between residues
void PDB_sequence_alignment::_align(std::vector<std::string> &sequences, 
				    std::vector<std::string> &aligned_sequences, float* identity)
{
  std::string exec("./EMBOSS-6.6.0/emboss/needle");
  std::string params(" -gapopen 10 -gapextend 0.5 -outfile alignment.txt -aformat_outfile markx10 -aglobal_outfile -datafile id_matrix.txt");
  std::string output_fname = "alignment.txt";
  std::string temp_file_prefix = "_tmp_sequence_file_", temp_file_suffix = ".fa";
  std::vector<std::string> temp_fnames;

  // create the sequence files
  for (unsigned i = 0; i < sequences.size(); i++)
    {
      std::stringstream ss;
      ss << temp_file_prefix << i << temp_file_suffix;
      std::string fname = ss.str();
      temp_fnames.push_back(fname);
      std::ofstream ofh(fname.c_str());
      ofh << "> sequence-" << i << std::endl << sequences[i];
      ofh.close();
    }

  // build the command line
  std::string command(exec + " -asequence " + temp_fnames[0] + 
		      " -bsequence " + temp_fnames[1] + params);
  // DEBUG
  std::cout << "Running: " << command << std::endl;
  // run the commands line
  system(command.c_str());


  // start reading the result
  // TODO: dedicated method?
  std::ifstream align_fs(output_fname.c_str());
  std::string line;
  std::string current_seq;
  int seq_indx = -1;

  while (!align_fs.eof())
    {
      std::getline(align_fs, line);      
      // we have reached a new sequence
      if (line.find(">sequence") == 0)
	{
	  // if this is not the first, push the last one
	  // in the container. It must be complete.
	  if (seq_indx > -1)
	    {
	      aligned_sequences.push_back(current_seq);
	      current_seq = "";
	    }
	  seq_indx++;
	}
      // we can get the identity percent from this line
      else if (line.find("# Identity:") == 0)
	{
	  *identity = this->_get_identity(line);
	}
      // this is the body of a sequence. Record it.
      else if (line[0] != '>' && line[0] != ';' 
	       && line[0] != '#' && line.size() != 0)
	{
	  current_seq += line;
	}
    }
  // push the last sequuence in the container
  aligned_sequences.push_back(current_seq);  
  align_fs.close();
}

// public interface
void PDB_sequence_alignment::align(void)
{
  this->file_loader.load();
  std::vector<std::string> sequences;
  std::vector<std::string> aligned_sequences;
  float identity;
  this->_get_sequences(sequences);
  this->_align(sequences, aligned_sequences, &identity);


  // DEBUG
  std::cout << "Identity: " << identity << "%" << std::endl;
  for (unsigned i = 0; i < aligned_sequences[0].size(); i++)
    {
      std::string sep;
      if (aligned_sequences[0][i] == aligned_sequences[1][i])
	sep = " <-> ";
      else
	sep = " !=! ";
      std::cout << aligned_sequences[0][i] << sep << aligned_sequences[1][i] << std::endl;
    } 
}


int main (int argc, char **argv)
{
  PDB_sequence_alignment alignment;
  alignment.parse_command_line(argc, argv);
  alignment.align();
  return 0;
}


/*
  void print_residues()
  {
  print_residues(file_loader.get_data().get_model(file_loader.get_model_number()).residues_begin(),
  file_loader.get_data().get_model(file_loader.get_model_number()).residues_end());
  }

  template <InputIterator>
  void print_residues(InputIterator begin, InputIterator end)
  {
  for(InputIterator it = begin; it != end; it++) 
  std::cout << (*it).residue_name() << ":" << print_atom_names((*it).atoms_begin(), (*it).atoms_end()) << std::endl;
  }

  template <InputIterator>
  void print_atom_names(InputIterator begin, InputIterator end)
  {
  for(InputIterator it = begin; it != end; it++) 
  std::cout << " " << (*it).atom_name();
  }
*/
