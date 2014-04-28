#include <boost/serialization/list.hpp>
#include <SBL/IO/Hierarchical_archive.hpp>
#include <iostream>
#include <fstream>
#include <map>

template <class Dummy = void>
struct Item
{
  int index;
 static int count;

  Item():index(count++) {}
  ~Item(){count--;}

  friend inline bool operator<(const Item<Dummy>& u, const Item<Dummy>& v)
  {
    return u.index < v.index;
  }
};

template <class Dummy>
int Item<Dummy>::count = 0;

namespace boost {
  namespace serialization {

    template<class Archive, class Dummy>
    void serialize(Archive& ar, Item<Dummy>& item, const unsigned BOOST_PFTO int version)
    {
      if(!SBL::IO::is_hierarchical_archive(ar))
	ar & boost::serialization::make_nvp("index", item.index);
    }    
        
  } // namespace serialization
} // namespace boost



int main()
{
  std::list<Item<>* > items;
  
  std::ifstream in("test_h.xml");
  SBL::IO::T_Hierarchical_iarchive<Item<> >* xml = new SBL::IO::T_Hierarchical_iarchive<Item<> >("test.bin", in);
  *xml >> boost::serialization::make_nvp("list", items);
  std::cout << "show" << std::endl;
  delete xml;
  in.close();
  std::cout << items.size() << std::endl;
  return 0;
}
