#include <SBL/CADS/Directed_acyclic_graph.hpp>
#include <iostream>
#include <fstream>

//Partially ordered set.
class Is_included
{
public:
  bool operator()(const std::set<std::string>& S_1, const std::set<std::string>& S_2)const
  {return std::includes(S_2.begin(), S_2.end(), S_1.begin(), S_1.end());}
};

//Representation of the DAG, and data structure for the output in DOT format.
typedef SBL::CADS::T_Directed_acyclic_graph<std::set<std::string> >    DAG;

int main(int argv, char* argc[])
{
  if(argv < 2) return -1;

  std::ifstream in(argc[1]);
  std::vector<std::set<std::string> > sets;
  while(!in.eof())
    {
      unsigned n; in >> n;
      if(in.eof()) continue;
      std::set<std::string> strs;
      for(unsigned i = 0; i < n; i++){std::string str; in >> str; strs.insert(str);}
      //do not insert if duplicated
      bool is_duplicated = false;
      for(unsigned i = 0; i < sets.size(); i++)
	if(Is_included()(sets[i], strs) && Is_included()(strs, sets[i])) is_duplicated = true;
      if(!is_duplicated) sets.push_back(strs);
    }
  in.close();
  
  //Instantiate a DAG where the maximal elements are the roots of the DAG.
  DAG H(DAG::MAXIMAL_ROOT_ORIENTATION);

  //Fill the DAG with the sets using the partial order Is_included.
  H.build_from_partially_ordered_set(sets.begin(), sets.end(), Is_included());

  //Store the minimal elements lower than the first vertex in the DAG and count them.
  std::vector<DAG::Vertex> mins;
  H.get_minimal_elements_from(*(H.vertices_begin()), std::back_inserter(mins));
  std::cout << "Number of minimal elements of the first inserted vertex: " << mins.size() << std::endl;

  return 0;
}
