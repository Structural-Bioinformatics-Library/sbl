#include <iostream>
#include <fstream>
#include <sstream>
#include <stdlib.h> 
#include <algorithm> 

#include <SBL/CADS/Union_find.hpp>

//Base data structure representing a protein
class Protein_base
{
  std::string m_name;
public:
  Protein_base(const std::string& name = "noname"):m_name(name) {}
  void set_name(const std::string& name){this->m_name = name;}
  friend std::ostream& operator<<(std::ostream& out, const Protein_base* P)
  {out << P->m_name; return out;}
};

//The vertex data structure inherits from Protein_base
typedef SBL::CADS::T_Union_find_specializes<Protein_base>  Union_find;
typedef Union_find::Vertex                            Protein;

void delete_protein(Protein* p){delete p;}

int main(int argc, char *argv[])
{
  // Destruction of UF (Union_find object) cannot occur properly if the proteins have been destroyed beforehand, since its destruction require vertices (Proteins in the current case) to be initialized.
  // To ensure proper clearing of the memory, the Union_find is instanciated on the heap to control its destruction (scoping could have held similar results)
  Union_find* UF = new Union_find();

  //n: number of proteins; 
  unsigned n = 10;
  if(argc > 1) { n = atoi(argv[1]); }

  // Create the n protein instances, and insert them in the UF engine.
  std::vector<Protein*> proteins;
  for (unsigned i = 0; i < n; i++) {
    std::ostringstream oss;
    oss << "P" << i;
    proteins.push_back(new Protein());
    proteins.back()->set_name(oss.str());
    UF->make_set(proteins.back());
  }

  //Create the contacts (1 here between the first and the last proteins)
  std::list<std::pair<Protein*, Protein*> > contacts;
  contacts.push_back(std::make_pair(proteins.front(), proteins.back()));
  
  //Link them using Union-Find algorithm.
  UF->union_from_edges(contacts.begin(), contacts.end());

  //Check that the first and the last proteins are in the same set.
  std::cout << proteins.front() << " and " << proteins.back();
  if(UF->find_set(proteins.front()) == UF->find_set(proteins.back())) {
    std::cout << " are in same set" << std::endl;
  } else {
    std::cout << " are in different sets" << std::endl;
  }

  // deleting UF won't get rid of the Protein objects instanciated on the heap
  delete UF;

  // call the desctructor on each protein instance
  std::for_each(proteins.begin(), proteins.end(), delete_protein);

  return 0;
}
