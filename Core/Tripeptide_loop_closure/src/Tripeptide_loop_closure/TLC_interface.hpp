#pragma once

#include <vector>

#include <SBL/CSB/Tripeptide_loop_closure_utilities.hpp>

namespace SBL
{
  namespace CSB
  {

// using namespace SBL::CSB;

class WordDelimitedBydash : public std::string
{};

std::istream& operator>>(std::istream& is, WordDelimitedBydash& output){
   std::getline(is, output, '-');
   return is;
}


// This class collects all options that need to be set in order to run  the TLC algorithm
//i===============================================================================
// What is needed to run TLC
template <class ProteinRepresentation>
class T_TLC_interface{
public:
  typedef T_TLC_interface<ProteinRepresentation>             TLC_interface;
  typedef ProteinRepresentation                              Protein_representation;
  typedef typename Protein_representation::Polypeptide_chain Polypeptide_chain;

public:
  std::string m_pdb_fpath = "";
  void set_pdb_fpath(std::string fpath) {m_pdb_fpath = fpath;}
  std::string get_pdb_fpath() const{ return m_pdb_fpath;}
  
  double m_precision_factor = 0.0; 
  void set_precision_factor(double pf) {m_precision_factor = pf;}
  double get_precision_factor() const {return m_precision_factor;}
  
  // xfc todo handle the other types of constraints defining TLC: IC from data / std values / from a user provided file
  TLC_constraints_type m_constraints_type = TLC_CONSTRAINTS_DATA;
  void set_constraints_type(TLC_constraints_type ct) { m_constraints_type = ct;}
  TLC_constraints_type get_constraints_type() const {return  m_constraints_type;}
  
  // fpath for the user provided IC
  std::string m_IC_fpath = "";
  std::string& get_IC_fpath(){return m_IC_fpath;}
  
  // using anchors: specifying new coordinates for the two legs of the tripeptide
  bool m_anchor_or_not; 
  std::string m_anchors_fpath="";
  std::string& get_anchors_fpath(){return m_anchors_fpath;}
  


  // chain processed from the PDB file loaded
  char m_chainid = ' ';
  void set_chainid(char c) { m_chainid = c;}
  char get_chainid() const{ return m_chainid;}

  // the 3 residues defining the TLC problem
  std::vector<std::string> m_resids;
  void set_resids(std::string resids){
      std::istringstream iss(resids);
      // m_resids = std::vector<std::string> resids((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      m_resids = std::vector<std::string>((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      if(m_resids.size()!=3){
	std::cerr << m_resids.size() <<" provide 3 residue ids seperated by - (option -r)" << std::endl;
	assert(0);
      }
  }
  std::vector<std::string>& get_resids() {return m_resids;}
  const std::vector<std::string>& get_resids() const {return m_resids;}
  
  // options to dump or not regions outside TLC
  bool m_show_side_chains = false;
  void set_show_side_chains(bool b)   {m_show_side_chains=b;}
  bool show_side_chains() const{return m_show_side_chains;}
  
  bool m_show_whole_protein = false;
  void set_show_whole_protein(bool b) {m_show_whole_protein=b;}
  bool show_whole_protein() const{ return m_show_whole_protein;}

  std::string m_output_prefix = "";
  void set_output_prefix(std::string op) {m_output_prefix = op;}
  std::string get_output_prefix() const{ return m_output_prefix;}

  std::string m_odir="";
  void set_output_directory(std::string od) {m_odir = od;}
  std::string get_output_directory() const{ return m_odir;}
  
  Protein_representation* m_prot = NULL;
  Polypeptide_chain* m_pcrep=NULL;
  
  void set_protein_and_pcrep(Protein_representation* prot) {
    m_prot = prot;

    for(typename Protein_representation::Polypeptide_chains_iterator it = m_prot->chains_begin(); it != m_prot->chains_end(); it++){
      Polypeptide_chain* P =& it->second;
      // Covalent_structure S=P->get_covalent_structure();
      assert(m_chainid != ' ');
      if(P->get_chain_id()!=m_chainid) continue;
      m_pcrep = P;
    }
    assert(m_pcrep != NULL);
  }
  Protein_representation* get_protein() {return m_prot;}
  Polypeptide_chain* get_pcrep() {return m_pcrep;}

  bool m_verbose = false;
  void set_verbose(bool b){m_verbose=b;}

  static void parse_command_line(int argc, char *argv[],
			boost::program_options::options_description& description, boost::program_options::variables_map& vm,  
			TLC_interface& interf);
};


template <class ProteinRepresentation>
void T_TLC_interface<ProteinRepresentation>::
parse_command_line(int argc, char *argv[],
		   boost::program_options::options_description& description, boost::program_options::variables_map& vm,  
		   TLC_interface& interf)

{
  bool help = false;
  
  // Step 1: options
  // NB: these options mirror the data members from the class TLC_interface
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=

  description.add_options()("filename,f", boost::program_options::value<boost::filesystem::path>(), "Input pdb file(must have .pdb suffix).")
    ("standard-internals,s", boost::program_options::bool_switch()->default_value(false),  "Use standard internal values")
    ("user-defined-internals,i", boost::program_options::value<boost::filesystem::path>(),  "specify internal values using a file")
    ("anchor-positions-file", boost::program_options::value<boost::filesystem::path>(),  "specify anchor positions using a file")
    ("chainid", boost::program_options::value<char>(), "id of the chain in which the loop is found")
    ("resids", boost::program_options::value<std::string>(), "resids(idn) concateneted with eventual insertion codes(cn) in the format id1c1-id2c2-id3c3")
    ("precision-factor,p", boost::program_options::value<double>(), "Allocated space to the mantissa is multiplied by this factor")
    ("show-whole-protein", boost::program_options::bool_switch()->default_value(false),  "add all atom lines outside the concerned segment to output")
    ("show-side-chains", boost::program_options::bool_switch()->default_value(false),  "rotate gap residues in between selected residues together with their side chain and add their side chain to output")
    // ("odir", boost::program_options::value<std::string>(), "Output directory")
    ("odir", boost::program_options::value<std::string>()->default_value("."), "Output directory")
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");
  
  // add options to vm
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);
  
  if(argc == 1 || help) {
    std::cout << description << std::endl;
    exit(EXIT_FAILURE);
  }
  
  // Step 2: load-info into TLC_interface
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  assert(vm.count("filename"));
  interf.set_pdb_fpath( vm["filename"].as<boost::filesystem::path>().string() );
  
  assert(vm.count("chainid"));
  interf.set_chainid( vm["chainid"].as<char>() );
  
  // set resids
  assert(vm.count("resids"));
  interf.set_resids( vm["resids"].as<std::string>() );

  // precision factor ???
  double pf = vm.count("anchor-positions-file")!=0 ? vm["precision-factor"].as<double>() : 1;
  interf.set_precision_factor(pf);
  
  // NB: default mode is interf.m_constraints_type = TLC_CONSTRAINTS_DATA
  if(vm["standard-internals"].as<bool>())
    interf.set_constraints_type( TLC_CONSTRAINTS_STD );
  else if(vm.count("user-defined-internals")!=0){
    interf.get_IC_fpath() = vm["user-defined-internals"].as<boost::filesystem::path>().string();
    interf.set_constraints_type( TLC_CONSTRAINTS_FILE_IC );
  }
  
  if(vm.count("anchor-positions-file")!=0)
    interf.get_anchors_fpath() +=vm["anchor-positions-file"].as<boost::filesystem::path>().string(); // xfc2 += ???
  

  interf.set_show_side_chains( vm["show-side-chains"].as<bool>() );
  interf.set_show_whole_protein( vm["show-whole-protein"].as<bool>() );

  // ??? ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_prefix()=""; // xfc ???
  interf.set_output_directory( vm["odir"].as<std::string>() );
  if(vm.count("output-prefix")!=0)
    interf.set_output_prefix(          vm["output-prefix"].as<std::string>() );

  std::string od = vm.count("directory-output")!=0 ? vm["directory-output"].as<std::string>() : "";
  interf.set_output_directory( od );
}

}
}
