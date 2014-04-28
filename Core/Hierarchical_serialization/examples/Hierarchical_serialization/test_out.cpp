#include <boost/serialization/list.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <iostream>
#include <fstream>
#include <map>

template <class Dummy = void>
struct Item
{
  int index;
 static int count;

  Item():index(count++) {}

  friend inline bool operator<(const Item<Dummy>& u, const Item<Dummy>& v)
  {
    return u.index < v.index;
  }
};

template <class Dummy = void>
struct Items
{
  Item<Dummy>* item_1;
  Item<Dummy>* item_2;

  Items() : item_1(new Item<Dummy>()), item_2(new Item<Dummy>()) {}

  ~Items() {delete item_1; delete item_2;}

};

// template <class Dummy = void>
// struct Items
// {
//   Item<Dummy> item_1;
//   Item<Dummy> item_2;
// };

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

    template<class Archive, class Dummy>
    void serialize(Archive& ar, Items<Dummy>& items, const unsigned BOOST_PFTO int version)
    {
	ar & boost::serialization::make_nvp("item_1", items.item_1);
	ar & boost::serialization::make_nvp("item_2", items.item_2);
    }    
        
  } // namespace serialization
} // namespace boost

BOOST_CLASS_IS_WRAPPER(Item<>) 
  
int main()
{
  Items<> items;
  
  std::ofstream out("test.xml");
  std::ofstream sec_out("test.txt");
  SBL::IO::T_Hierarchical_serialization_xml_oarchive<Item<> >* xml = new SBL::IO::T_Hierarchical_serialization_xml_oarchive<Item<> >(out, sec_out);
  xml->serialize_data(items.item_1);
  xml->serialize_data(items.item_2);
  *xml << boost::serialization::make_nvp("items", items);
  delete xml;
  out.close();

  return 0;
}
