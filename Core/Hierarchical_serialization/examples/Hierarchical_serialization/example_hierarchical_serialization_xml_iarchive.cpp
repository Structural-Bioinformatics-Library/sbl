#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <iostream>
#include <fstream>
#include <boost/serialization/list.hpp>

//Simple structure with an index.
struct Item
{
  int index;
 static int count;

  Item():index(count++) {}

  friend inline bool operator<(const Item& u, const Item& v)
  {
    return u.index < v.index;
  }
};//end struct Item

int Item::count = 0;

//Wrapper taking two items.
struct Items
{
  std::map<Item, unsigned> list;

};//end struct Items

namespace boost {
  namespace serialization {

    // Serialization of Item: if the archive is hierarchical, we do not serialize the index.
    template<class Archive>
    void serialize(Archive& ar, Item& item, const unsigned BOOST_PFTO int version)
    {
      if(!SBL::IO::is_hierarchical_archive(ar))
	ar & boost::serialization::make_nvp("index", item.index);
    }    

    // Serialization of Items.
    template<class Archive>
    void serialize(Archive& ar, Items& items, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("list", items.list);
    }    
        
  } // namespace serialization
} // namespace boost

int main()
{
  //Items to load from the xml.
  Items items;
  
  // Open the files for the archive and the secondary archive (not mandatory).
  std::ifstream in("archive.xml");
  std::ifstream sec_in("secondary_archive.txt");

  // Open the hierarchical archive.
  SBL::IO::T_Hierarchical_serialization_xml_iarchive<Item>*
    xml = new SBL::IO::T_Hierarchical_serialization_xml_iarchive<Item>(in, sec_in);

  // Load the items from the xml.
  *xml >> boost::serialization::make_nvp("items", items);

  for(std::map<Item, unsigned>::const_iterator it = items.list.begin(); it != items.list.end(); it++)
    std::cout << "Item : " << (*it).first.index << std::endl;

  // Close the archives and the files.
  delete xml;
  in.close();
  sec_in.close();

  return 0;
}
