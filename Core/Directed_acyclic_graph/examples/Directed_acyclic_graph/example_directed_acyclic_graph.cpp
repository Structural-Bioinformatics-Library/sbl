#include <SBL/CADS/Directed_acyclic_graph.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <iostream>
#include <fstream>

//Representation of a set with an output stream operator.
struct Set_with_output : public std::set<unsigned>
{  
  friend std::ostream& operator<<(std::ostream& out, const Set_with_output& S)
  {
    const_iterator it = S.begin();
    out << "{" << *it;
    it++;
    for(; it != S.end(); it++) out << ", " << *it;
    out << "}";
    return out;
  }
  
public:
  
  friend class access;
  
  template<class Archive> inline void save(Archive& ar, const unsigned version)const
  {
    int size = this->size();
    ar <<  boost::serialization::make_nvp("size", size);
    for(const_iterator it = this->begin(); it != this->end(); it++)
      {
	unsigned name = *it;
	ar <<  boost::serialization::make_nvp("name", name);
      }
  }
      
  template<class Archive> inline void load(Archive& ar, const unsigned version)
  {
    int size;
    ar >> boost::serialization::make_nvp("size", size);
    for(unsigned i = 0; i < size; i++)
      {
	unsigned name;
	ar >>  boost::serialization::make_nvp("name", name);
	this->insert(name);
      }
  }
  
  BOOST_SERIALIZATION_SPLIT_MEMBER();
};

//Partial order between sets represented by a functor.
struct Is_included
{
  bool operator()(const Set_with_output& S_1, const Set_with_output& S_2)const
  {
    return std::includes(S_2.begin(), S_2.end(), 
			 S_1.begin(), S_1.end());
  }
};

//Representation of the DAG, and data structure for the output in DOT format.
typedef SBL::CADS::T_Directed_acyclic_graph<Set_with_output>            DAG;

int main(){
  //Instantiate a DAG where the maximal elements are the roots of the DAG.
  DAG H(DAG::MAXIMAL_ROOT_ORIENTATION);
  //create a family of 5 sets: {0}, {1}, {2}, {0, 1} and {0, 1, 2}
  std::vector<Set_with_output> sets;

  sets.reserve(5);
  sets.resize(5);
  sets[0].insert(0);
  sets[1].insert(1);
  sets[2].insert(2);
  sets[3].insert(0);sets[3].insert(1);
  sets[4].insert(0);sets[4].insert(1);sets[4].insert(2);

  //Fill the DAG with the sets using the partial order Is_included.
  H.build_from_partially_ordered_set(sets.begin(), sets.end(), Is_included());

  //Store the minimal elements lower than the first vertex in the DAG and count them.
  std::vector<DAG::Vertex> mins;
  H.get_minimal_elements_from(*(H.vertices_begin()), std::back_inserter(mins));
  std::cout << "Number of minimal elements of the first inserted vertex: " << mins.size() << std::endl;

  //Print the DAG in Dot format
  H.print_in_dot_format();

  std::ofstream out("dag.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  *xml << boost::serialization::make_nvp("dag", H);
  delete xml;
  out.close();

  DAG T;
  std::ifstream in("dag.xml");
  boost::archive::xml_iarchive* xml_in = new boost::archive::xml_iarchive(in);
  *xml_in >> boost::serialization::make_nvp("dag", T);
  delete xml_in;
  in.close();

  //Print the DAG in Dot format
  T.print_in_dot_format();
  return 0;
}
