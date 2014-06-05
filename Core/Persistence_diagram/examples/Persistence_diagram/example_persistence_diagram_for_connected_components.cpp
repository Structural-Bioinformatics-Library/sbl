#include <iostream>
#include <algorithm>
#include <string>
#include <fstream>
#include <sstream>
#include <SBL/GT/Persistence_diagram_for_connected_components.hpp>
#include <SBL/IO/Persistence_diagram_drawer_eps.hpp>

//Point_2 structure 
struct Point_2
{
  unsigned    m_x;
  unsigned    m_y;
  friend bool operator<(const Point_2& P, const Point_2& Q)
  {return P.m_x < Q.m_y;}
};

typedef SBL::CADS::T_Union_find_specializes<Point_2>       Union_find;
typedef Union_find::Vertex                                 Vertex;

struct Get_birth_date
{
  typedef unsigned FT;
  FT operator()(const Point_2* u)const
  {return u->m_y;}
};

//A UF vertex specializes a Point_2 a const reference to a protein.
typedef SBL::GT::T_Persistence_diagram_for_connected_components<Get_birth_date, Union_find> Persistence_diagram;

int main(int argc, char *argv[])
{

  std::cout << "Example landscape: " << std::endl;
  std::cout << "\\     _" << std::endl;
  std::cout << " \\   / \\   _             _" << std::endl;
  std::cout << "  \\_/   \\_/ \\       _   / \\ " << std::endl;
  std::cout << "             \\     / \\_/   \\ " << std::endl;
  std::cout << "              \\   /         \\ " << std::endl;
  std::cout << "               \\_/           \\ " << std::endl;
  std::cout << "                              \\_/ " << std::endl;

  std::cout << "  P0    P1     P2    P3       P4" << std::endl;
  std::cout << "NB: saddle ordinates are, from left to right: 6 5 4 5-epsilon\n" << std::endl;

  Persistence_diagram pd;

  //Create the proteins.
  std::vector<Vertex*> minima;
  for(unsigned i = 0; i < 5; i++){
    minima.push_back(new Vertex());
    minima.back()->m_x = i;
    switch(i)
      {
      case 0: minima.back()->m_y = 4; break;
      case 1: minima.back()->m_y = 4; break;
      case 2: minima.back()->m_y = 1; break;
      case 3: minima.back()->m_y = 3; break;
      case 4: minima.back()->m_y = 0; break;
      }
    pd.make_new_connected_component(minima.back());
  }

  pd.merge_connected_components(minima[2], minima[3], 4);
  pd.merge_connected_components(minima[3], minima[4], 5);
  pd.merge_connected_components(minima[1], minima[2], 5);
  pd.merge_connected_components(minima[0], minima[1], 6);

  std::list<std::pair<Persistence_diagram::FT, Persistence_diagram::FT> > persistences;
  pd.get_finite_persistence_intervals(std::back_inserter(persistences));

  std::list<Persistence_diagram::Vertex*> connected_component;
  pd.get_connected_component(minima.front(), std::back_inserter(connected_component));

  SBL::IO::Persistence_diagram_drawer_eps drawer;
  std::ofstream out("persistence-diagram.eps");
  drawer(persistences.begin(), persistences.end(), out);
  out.close();
  return 0;
}
