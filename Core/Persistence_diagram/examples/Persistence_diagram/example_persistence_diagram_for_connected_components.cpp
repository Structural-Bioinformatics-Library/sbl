#include <iostream>
#include <algorithm>
#include <string>
#include <fstream>
#include <sstream>
#include <SBL/GT/Persistence_diagram_for_connected_components.hpp>
#include <SBL/IO/Persistence_diagram_drawer_eps.hpp>

//Data structure representing a protein
struct Protein_base
{
  std::string m_name;
  unsigned    m_index;
  unsigned    m_height;
  static unsigned s_count;
  Protein_base(const std::string& name, unsigned i):m_name(name), m_index(i)
  {
    if(s_count <= i) s_count= i+1;
    switch(i)
      {
      case 0: m_height = 4; break;
      case 1: m_height = 4; break;
      case 2: m_height = 1; break;
      case 3: m_height = 3; break;
      case 4: m_height = 0; break;
      }
  }
  friend bool operator<(const Protein_base& P, const Protein_base& Q)
  {return P.m_index < Q.m_index;}
  friend std::ostream& operator<<(std::ostream& out, const Protein_base& P)
  {out << P.m_name; return out;}
};
unsigned Protein_base::s_count = 0;

typedef SBL::CADS::T_Union_find_contains_with_map<Protein_base>    Union_find;
typedef Union_find::Vertex                                         Vertex;

struct Get_birth_date
{
  typedef unsigned FT;
  FT operator()(const Vertex* u)const
  {return u->data().m_height;}
};

//A UF vertec contains a const reference to a protein.
typedef SBL::GT::T_Persistence_diagram_for_connected_components<Get_birth_date, Union_find> Persistence_diagram;

int main(int argc, char *argv[])
{

  std::cout << "Landscape is: " << std::endl;
  std::cout << "\\     _" << std::endl;
  std::cout << " \\   / \\   _             _" << std::endl;
  std::cout << "  \\_/   \\_/ \\       _   / \\ " << std::endl;
  std::cout << "             \\     / \\_/   \\ " << std::endl;
  std::cout << "              \\   /         \\ " << std::endl;
  std::cout << "               \\_/           \\ " << std::endl;
  std::cout << "                              \\_/ " << std::endl;

  std::cout << "  P0    P1     P2    P3       P4" << std::endl;

  Persistence_diagram pd;

  //Create the proteins.
  std::vector<Protein_base> proteins;
  for(unsigned i = 0; i < 5; i++){
    std::ostringstream oss; oss << "P" << i;
    proteins.push_back(Protein_base(oss.str(), i));
    pd.make_new_connected_component(proteins.back());
  }

  pd.merge_connected_components(proteins[2], proteins[3], 4);
  pd.merge_connected_components(proteins[3], proteins[4], 5);
  pd.merge_connected_components(proteins[1], proteins[2], 5);
  pd.merge_connected_components(proteins[0], proteins[1], 6);

  std::list<std::pair<Persistence_diagram::FT, Persistence_diagram::FT> > persistences;
  pd.get_finite_persistence_intervals(std::back_inserter(persistences));

  std::list<Persistence_diagram::Vertex*> connected_component;
  pd.get_connected_component(proteins.front(), std::back_inserter(connected_component));

  SBL::IO::Persistence_diagram_drawer_eps drawer;
  std::ofstream out("persistence-diagram.eps");
  drawer(persistences.begin(), persistences.end(), out);
  out.close();
  return 0;
}
