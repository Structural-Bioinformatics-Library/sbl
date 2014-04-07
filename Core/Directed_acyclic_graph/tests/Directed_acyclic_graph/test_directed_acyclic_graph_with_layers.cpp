#include "ABS-core/CADS/Directed_acyclic_graph_with_layers.hpp"
#include <iostream>

struct Set
{
  typedef std::set<unsigned>::const_iterator const_iterator;
  std::set<unsigned> elements;
  unsigned size()const{return elements.size();}
  const_iterator begin()const{return elements.begin();}
  const_iterator end()const{return elements.end();}
  void insert(unsigned i){elements.insert(i);}
  
  friend std::ostream& operator<<(std::ostream& out, const Set& S)
  {
    const_iterator it = S.begin();
    out << "{" << *it;
    it++;
    for(; it != S.end(); it++)
      out << ", " << *it;
    out << "}";
    return out;
  }
};

struct Is_included
{
  bool operator()(const Set& S_1, const Set& S_2)const
  {
    return S_1.size() < S_2.size() &&
			std::includes(S_2.begin(), S_2.end(), 
				      S_1.begin(), S_1.end());
  }
};

typedef CADS::T_Directed_acyclic_graph_with_layers<Set > DAG;

int main(){

  
  std::vector<std::pair<unsigned, Set > >sets;
  sets.reserve(5);
  sets.resize(5);
  sets[0].second.insert(0);
  sets[0].first = 0;
  sets[1].second.insert(1);
  sets[1].first = 0;
  sets[2].second.insert(2);
  sets[2].first = 0;
  sets[3].second.insert(0);
  sets[3].second.insert(1);
  sets[3].first = 1;
  sets[4].second.insert(0);
  sets[4].second.insert(1);
  sets[4].second.insert(2);
  sets[4].first = 2;

  DAG H(DAG::MINIMAL_ROOT_ORIENTATION);
  H.build_from_partially_ordered_set(sets.begin(), sets.end(), Is_included());

  std::vector<DAG::Vertex> mins;
  H.get_minimal_elements_from(*(H.vertices_begin()), std::back_inserter(mins));
  std::cout << "Number of minimal elements of the first inserted vertex: " << mins.size() << std::endl;

  std::cout << "DAG in the dot format: "  << std::endl;
  H.print_in_dot_format();

  return 0;
}
