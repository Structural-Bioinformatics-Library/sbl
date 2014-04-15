#include <SBL/CADS/Directed_acyclic_graph.hpp>
#include <SBL/IO/Directed_acyclic_graph_serialize.hpp>
//#include <SBL/IO/Directed_acyclic_graph_dot.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/serialization/set.hpp>
#include <iostream>
#include <fstream>

//typedef std::set<unsigned> Set;

struct Set : public std::set<unsigned>
{
  inline void save_dot(std::ostream& out)const
  {
    Set::const_iterator it = this->begin();
    out << "label=\"{" << *it;
    it++;
    for(; it != this->end(); it++) out << ", " << *it;
    out << "}\"";
  }
};

template <class Archive>
inline void boost::serialization::serialize(Archive& ar, Set& S, const unsigned int version)
{
  ar & boost::serialization::make_nvp("base", 
				      boost::serialization::base_object<std::set<unsigned> >(S));
}

//Partial order between sets represented by a functor.
struct Is_included
{
  bool operator()(const Set& S_1, const Set& S_2)const
  {
    return std::includes(S_2.begin(), S_2.end(), 
			 S_1.begin(), S_1.end());
  }
};

//Representation of the DAG, and data structure for the output in DOT format.
typedef SBL::CADS::T_Directed_acyclic_graph<Set>            DAG;

int main(){
  //Instantiate a DAG where the maximal elements are the roots of the DAG.
  DAG H(DAG::MAXIMAL_ROOT_ORIENTATION);
  //create a family of 5 sets: {0}, {1}, {2}, {0, 1} and {0, 1, 2}
  std::vector<Set> sets;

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
  H.save_dot(std::cout);

  std::ofstream out("dag.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  *xml << boost::serialization::make_nvp("dag", H);
  delete xml;
  out.close();

  DAG T(DAG::MAXIMAL_ROOT_ORIENTATION);
  std::ifstream in("dag.xml");
  boost::archive::xml_iarchive* xml_in = new boost::archive::xml_iarchive(in);
  *xml_in >> boost::serialization::make_nvp("dag", T);
  delete xml_in;
  in.close();

  //Print the DAG in Dot format
  T.save_dot(std::cout);
  return 0;
}
