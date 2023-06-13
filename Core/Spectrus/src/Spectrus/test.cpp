#include<SBL/CSB/Multiple_sequence_alignment_polypeptide_representation.hpp>
#include<SBL/CSB/Spectrus.hpp>

int main(int argv, char **argc)
{
    Multiple_sequence_alignment_polypeptide_representation msa_pcr;
    msa_pcr.load(argc[1]);
    msa_pcr.print();
}