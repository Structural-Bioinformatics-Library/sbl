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



#define mDECLARE_SET_AND_ACCESS_TNV(TYPE,NAME,VALUE) \
  private:                            \
  TYPE m_##NAME = VALUE;               \
public:                               \
/*!                                   \
 * \brief Get the value of NAME       \
 * \return The value of NAME          \
 */                                   \
const TYPE& NAME() const{             \
  return m_##NAME;                     \
}                                     \
/*!                                   \
 * \brief Set the value of NAME       \
 * \param value The new value of NAME \
 */                                   \
TYPE& NAME(){                    \
  return m_##NAME;                     \
}


// no default value here
#define mDECLARE_SET_AND_ACCESS_TNNV(TYPE,NAME) \
  private:                            \
  TYPE m_##NAME;                      \
public:                               \
/*!                                   \
 * \brief Get the value of NAME       \
 * \return The value of NAME          \
 */                                   \
const TYPE& NAME() const{             \
  return m_##NAME;                     \
}                                     \
/*!                                   \
 * \brief Set the value of NAME       \
 * \param value The new value of NAME \
 */                                   \
TYPE& NAME(){                    \
  return m_##NAME;                     \
}


// This class collects all options that need to be set in order to run  the TLC algorithm
//i===============================================================================
// What is needed to run TLC
template <class ProteinRepresentation>
class T_TLC_options{
public:
  typedef T_TLC_options<ProteinRepresentation>             TLC_options;
  typedef ProteinRepresentation                              Protein_representation;
  typedef typename Protein_representation::Polypeptide_chain Polypeptide_chain;

public:
  mDECLARE_SET_AND_ACCESS_TNV(std::string, pdb_fpath, "");
  mDECLARE_SET_AND_ACCESS_TNV(double, precision_factor, 0.0);
  
  // xfc todo handle the other types of constraints defining TLC: IC from data / std values / from a user provided file
  mDECLARE_SET_AND_ACCESS_TNV(TLC_constraints_type, constraints_type, TLC_CONSTRAINTS_DATA);
  
  // fpath for the user provided IC
  mDECLARE_SET_AND_ACCESS_TNV(std::string,  IC_fpath, "");
  
  // using anchors: specifying new coordinates for the two legs of the tripeptide
  mDECLARE_SET_AND_ACCESS_TNV(bool, anchor_or_not, false); 
  mDECLARE_SET_AND_ACCESS_TNV(std::string, anchors_fpath, "");
  
  // chain processed from the PDB file loaded
  mDECLARE_SET_AND_ACCESS_TNV(char, chainid, ' ');

  // the 3 residues defining the TLC problem
  mDECLARE_SET_AND_ACCESS_TNNV(std::vector<std::string>, resids);

  // options to dump or not regions outside TLC
  mDECLARE_SET_AND_ACCESS_TNV(bool, show_side_chains, false);
  
  mDECLARE_SET_AND_ACCESS_TNV(bool, show_whole_protein, false);

  mDECLARE_SET_AND_ACCESS_TNV(std::string, output_prefix, "");

  mDECLARE_SET_AND_ACCESS_TNV(std::string, output_directory, "");
  mDECLARE_SET_AND_ACCESS_TNV(Protein_representation*, protein, NULL);
  mDECLARE_SET_AND_ACCESS_TNV(Polypeptide_chain*, pcrep, NULL);
  mDECLARE_SET_AND_ACCESS_TNV(bool, verbose, false);

  void set_resids(std::string resids){
      std::istringstream iss(resids);
      // m_resids = std::vector<std::string> resids((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      m_resids = std::vector<std::string>((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      if(m_resids.size()!=3){
	std::cerr << m_resids.size() <<" provide 3 residue ids seperated by - (option -r)" << std::endl;
	assert(0);
      }
  }

  void set_protein_and_pcrep(Protein_representation* prot) {
    m_protein = prot;

    for(typename Protein_representation::Polypeptide_chains_iterator it = m_protein->chains_begin(); it != m_protein->chains_end(); it++){
      Polypeptide_chain* P =& it->second;
      // Covalent_structure S=P->get_covalent_structure();
      assert(m_chainid != ' ');
      if(P->get_chain_id()!=m_chainid) continue;
      m_pcrep = P;
    }
    assert(m_pcrep != NULL);
  }


  static void parse_command_line(int argc, char *argv[],
			boost::program_options::options_description& description, boost::program_options::variables_map& vm,  
			TLC_options& interf);
};


template <class ProteinRepresentation>
void T_TLC_options<ProteinRepresentation>::
parse_command_line(int argc, char *argv[],
		   boost::program_options::options_description& description, boost::program_options::variables_map& vm,  
		   TLC_options& interf)

{
  bool help = false;
  
  // Step 1: options
  // NB: these options mirror the data members from the class TLC_options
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
  
  // Step 2: load-info into TLC_options
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  assert(vm.count("filename"));
  interf.pdb_fpath() = vm["filename"].as<boost::filesystem::path>().string();
  
  assert(vm.count("chainid"));
  interf.chainid()  =  vm["chainid"].as<char>();
  
  // set resids
  assert(vm.count("resids"));
  interf.set_resids( vm["resids"].as<std::string>() );

  // precision factor ???
  double pf = vm.count("anchor-positions-file")!=0 ? vm["precision-factor"].as<double>() : 1;
  interf.precision_factor() = pf;
  
  // NB: default mode is interf.m_constraints_type = TLC_CONSTRAINTS_DATA
  if(vm["standard-internals"].as<bool>())
    interf.constraints_type() = TLC_CONSTRAINTS_STD;
  else if(vm.count("user-defined-internals")!=0){
    interf.IC_fpath() = vm["user-defined-internals"].as<boost::filesystem::path>().string();
    interf.constraints_type() = TLC_CONSTRAINTS_FILE_IC;
  }
  
  if(vm.count("anchor-positions-file")!=0)
    interf.anchors_fpath() +=vm["anchor-positions-file"].as<boost::filesystem::path>().string(); // xfc2 += ???
  
  interf.show_side_chains() = vm["show-side-chains"].as<bool>();
  interf.show_whole_protein() = vm["show-whole-protein"].as<bool>();
  
  // ??? ((SBL::Modules::Tripeptide_loop_closure_module&)get_module(v)).get_prefix()=""; // xfc ???
  interf.output_directory() = vm["odir"].as<std::string>();
  if(vm.count("output-prefix")!=0)
    interf.output_prefix() = vm["output-prefix"].as<std::string>();

  std::string od = vm.count("directory-output")!=0 ? vm["directory-output"].as<std::string>() : "";
  interf.output_directory() = od;
}

}
}
