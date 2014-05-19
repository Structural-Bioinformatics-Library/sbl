#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <iostream>
#include <fstream>

//Simple structure with an index.
struct Item
{
  int index;
  static int count;

  Item():index(count++) {}

  //Necessary ordering over the items for sorting them in the hierarchical output xml archive.
  friend inline bool operator<(const Item& u, const Item& v)
  {
    return u.index < v.index;
  }
};//end struct Item

int Item::count = 0;

//Wrapper taking a list of items.
struct Items
{
  std::list<Item> list;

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
  // Items to serialize
  Items items;
  items.list.push_back(Item());
  items.list.push_back(Item());
  items.list.push_back(Item());
  
  // Open the files for the archive and the secondary archive (secondary is not mandatory).
  std::ofstream out("archive.xml");
  std::ofstream sec_out("secondary_archive.txt");

  // Open the hierarchical archive.
  SBL::IO::T_Hierarchical_serialization_xml_oarchive<Item> xml(out, sec_out);

  // Register the items in the internal map (and in the secondary archive, if any).
  // for(std::list<Item>::const_iterator it = items.list.begin(); it != items.list.end(); it++)
  //   xml->store_data(*it);

  // Serialize the items in the xml.
  xml << boost::serialization::make_nvp("items", items);


  // // Open the hierarchical archive.
  // SBL::IO::T_Hierarchical_serialization_xml_oarchive<Item>*
  //   xml = new SBL::IO::T_Hierarchical_serialization_xml_oarchive<Item>(out, sec_out);

  // // Register the items in the internal map (and in the secondary archive, if any).
  // // for(std::list<Item>::const_iterator it = items.list.begin(); it != items.list.end(); it++)
  // //   xml->store_data(*it);

  // // Serialize the items in the xml.
  // *xml << boost::serialization::make_nvp("items", items);

  // // Close the archives and the files.
  // delete xml;
  // out.close();
  // sec_out.close();

  return 0;
}
