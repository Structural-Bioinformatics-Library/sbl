//! \sbl_add_program_to_Core{sbl-match-PDB-residues-and-atoms.exe, Matches two sequences of residues\, then matches the atoms of each matched residues, Alignment_engines}

#include <iostream>
#include <string>
#include <boost/algorithm/string.hpp>
#include <boost/program_options.hpp>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>


class Nucleotide_code
{
  public :
    typedef char Unit;
    inline static const std::regex m_rgx = std::regex("([\\w\\-])");
    static Unit to_unit(std::string s){
      char c = s[0];
      switch (c){
            case 'A':
            case 'a':
                return 'A';
                break;
            case 'C':
            case 'c':
                return 'C';
                break;
            case 'T':
            case 't':
                return 'T';
                break;
            case 'G':
            case 'g':
                return 'G';
            case '-':
              return '-';
            default :
              std::cout << "Unrecognized character while parsing";
              return '?';
        }
    }
};

class Residue_one_letter_code
{
  public :
    typedef char Unit;
    inline static const std::regex m_rgx = std::regex("([\\w\\-])");
    static Unit to_unit(std::string s){
      return s[0];
    }
};

class Residue_three_letter_code
{
  public :
    typedef char Unit;
    inline static const std::regex m_rgx = std::regex("([\\w]{3}|\\-)");
    static Unit to_unit(std::string s){
      if (s[0] == '-') return '-';
      return three_letter_code_to_one_letter_code.at(boost::to_upper_copy<std::string>(s));
    }
  
  private :
    inline static const std::map<std::string, char> three_letter_code_to_one_letter_code {{"CYS",'C'},{"ASP",'D'},{"SER",'S'},{"GLN",'Q'},{"LYS",'K'},{"ILE",'I'},{"PRO",'P'},{"THR",'T'},{"PHE",'F'},{"ASN",'N'},{"GLY",'G'},{"HIS",'H'},{"LEU",'L'},{"ARG",'R'},{"TRP",'W'},{"ALA",'A'},{"VAL",'V'},{"GLU",'E'},{"TYR",'Y'},{"MET",'M'}};
};

typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, Nucleotide_code, float> MSA_Nucl;
typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, Residue_one_letter_code, float> MSA_one_letter_code;
typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, Residue_three_letter_code, float> MSA_type_three_letter_code;

int main (int argc, char **argv)
{
  
  MSA_one_letter_code msa;

  std::cout << argc;

  if (argc == 4){
    msa = MSA_one_letter_code(std::stoi(std::string(argv[2])), std::stoi(std::string(argv[3])));
  }
  else if (argc == 2){
        msa = MSA_one_letter_code();
  }
  else {
    std::cout << "Incorrect number of argument\n";
    exit(0);
  }

  std::cout << argv[1]<<"\n\n\n";

  if (msa.load(std::string(argv[1]))) {
    msa.print();
  }

/*
  PDB_residues_and_atoms_matching matcher;
  matcher.parse_command_line(argc, argv);
  matcher.align();
*/
  return 0;
}
