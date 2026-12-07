//Example call :

#include <iostream>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>

typedef std::string SeqName;
typedef double Score;

enum class Nucleotide_Enum {A,C,T,G};
class Nucleotide
{
  public :
    Nucleotide(char& c){
        switch (c){
            case 'A':
            case 'a'
                n = Nucleotide_Enum::A;
                break;
            case 'C':
            case 'c':
                n = Nucleotide_Enum::C;
                break;
            case 'T':
            case 't':
                n = Nucleotide_Enum::T;
                break;
            case 'G':
            case 'g':
                n = Nucleotide_Enum::G;
        }
    }

  private :
    Nucleotide_Enum n;

}

typedef SBL::CSB::T_Multiple_sequence_alignment_DS<SeqName, Nucleotide, Score>  Multiple_sequence_alignment;

int main(int argc, char *argv[])
{
  if(argc != 1)
    return -1;

  Multiple_sequence_alignment MSA(3,7);
  std::string fname(argv[0]);
  MSA.load(fname);
}
