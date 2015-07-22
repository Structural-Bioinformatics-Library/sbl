//Output
#include <iostream>
#include <fstream>

#include <SBL/CADS/Greedy_selection_incremental.hpp>

typedef std::string    Cell;
typedef std::set<Cell> Arrangement;

//Selection
class Get_overlap
{
public:
  std::set<Arrangement> m_arrangements;
  template <class InputIterator>
  inline Get_overlap(InputIterator begin, InputIterator end)
    : m_arrangements(begin, end){}

  template <class OutputIterator>
  inline OutputIterator operator()(OutputIterator out)const
  {return std::copy(this->m_arrangements.begin(), this->m_arrangements.end(), out);}
  template <class OutputIterator>
  inline OutputIterator operator()(const Arrangement& A, OutputIterator out)const
  { 
    for(std::set<Arrangement>::const_iterator it = this->m_arrangements.begin(); it != this->m_arrangements.end(); it++)
      {
	std::list<Cell> intersection;
	std::set_intersection(it->begin(), it->end(), A.begin(), A.end(), std::back_inserter(intersection));
	if(!intersection.empty())
	  *out = *it;
      }
    return out;
  }
};//end Get_overlap

class Get_weight
{
public:
  typedef unsigned  FT;
  inline FT operator()(const Arrangement& A)const{return A.size();}
  template <class InputIterator>
  inline FT operator()(InputIterator begin, InputIterator end)const
  {
    std::set<Cell> unions;
    for(InputIterator it = begin; it != end; it++)
      std::copy(it->begin(), it->end(), std::inserter(unions, unions.begin()));
    return unions.size();
  }
};//end Get_weight

typedef SBL::CADS::T_Greedy_selection_incremental<Arrangement, Get_weight, Get_overlap> Greedy_selection;

int main(int argv, char *argc[])
{
  if(argv < 2) return -1;

  std::ifstream in(argc[1]);
  std::vector<Arrangement> arrangements;
  while(!in.eof())
    {
      unsigned n; in >> n;
      if(in.eof()) continue;
      Arrangement A;
      for(unsigned i = 0; i < n; i++){Cell c; in >> c; A.insert(c);}
      //do not insert if duplicated
      bool is_duplicated = false;
      for(unsigned i = 0; i < arrangements.size(); i++)
	if(std::includes(A.begin(), A.end(), arrangements[i].begin(), arrangements[i].end()) &&
	   std::includes(arrangements[i].begin(), arrangements[i].end(), A.begin(), A.end())) 
	  is_duplicated = true;
      if(!is_duplicated) arrangements.push_back(A);
    }
  in.close();
  Get_weight get_weight;
  Get_overlap get_overlap(arrangements.begin(), arrangements.end());
  Greedy_selection selector(arrangements.begin(), arrangements.end(), &get_weight, &get_overlap);

  long unsigned n = arrangements.size();
  if(argv > 2) 
    n = std::min((long unsigned)atol(argc[2]), (long unsigned)arrangements.size());
  std::cout << "Total weight: " << get_weight(arrangements.begin(), arrangements.end()) << std::endl;
  for(long unsigned i = 0; i < n; i++)
    {
      Arrangement A = selector();
      std::cout << selector.weight_of_selection() << ": ";
      for(Arrangement::const_iterator it = A.begin(); it != A.end(); it++)
	std::cout << *it << " ";
      std::cout << std::endl;
    }
  return 0;
}
