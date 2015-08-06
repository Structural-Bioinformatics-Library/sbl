#include <SBL/CADS/Union_find.hpp>
#include <iostream>
#include <algorithm>
#include <string>
#include <fstream>
#include <sstream>

//Data structure representing a protein
class Protein_base
{
  std::string m_name;
public:
  Protein_base(const std::string& name = "noname"):m_name(name){}
  friend std::ostream& operator<<(std::ostream& out, const Protein_base& P)
  {out << P.m_name; return out;}
  friend bool operator<(const Protein_base& p_1, const Protein_base& p_2)
  {return p_1.m_name < p_2.m_name;}
};

//A UF vertec contains a const reference to a protein.
typedef SBL::CADS::T_Union_find_contains_with_map<Protein_base*> Union_find;
typedef Union_find::Vertex                          Vertex;

int main(int argc, char *argv[])
{
  Union_find UF;

  //n: number of proteins; 
  unsigned n = 4;
  if(argc > 1)
    n = atoi(argv[1]);

  //Create the proteins.
  std::vector<Protein_base*> proteins;
  for(unsigned i = 0; i < n; i++){
    std::ostringstream oss; oss << "P" << i;
    proteins.push_back(new Protein_base(oss.str()));
  }

  //Fill the Union-Find structure with the proteins.
  for(unsigned i = 0; i < proteins.size(); i++)
    UF.make_set(proteins[i]);

  //Link the the first and the last vertices.
  UF.union_sets(proteins.front(), proteins.back());
  std::cout << "Number of protein complexes after first unions: " 
	    << UF.get_number_of_independent_sets() << std::endl;

  //Rewind the UF structure before the last inserted vertex.
  UF.rewind_to_last_make_set();
  std::cout << "Number of protein complexes after rewind: " 
	    << UF.get_number_of_independent_sets() << std::endl;

  for(unsigned i = 0; i < n; i++)
    delete proteins[i];
  return 0;
}
