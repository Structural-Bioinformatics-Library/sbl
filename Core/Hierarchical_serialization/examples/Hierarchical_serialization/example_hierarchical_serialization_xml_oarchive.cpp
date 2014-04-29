#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <iostream>
#include <fstream>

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

// // //! We need to say to boost that this class is a wrapper, allowing to serialize it properly.
// BOOST_CLASS_IS_WRAPPER(Item) 

//Wrapper taking two items.
struct Items
{
  Item item_1;
  Item item_2;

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
	ar & boost::serialization::make_nvp("item_1", items.item_1);
	ar & boost::serialization::make_nvp("item_2", items.item_2);
    }    
        
  } // namespace serialization
} // namespace boost
  
int main()
{
  // Items to serialize
  Items items;
  
  // Open the files for the archive and the secondary archive (not mandatory).
  std::ofstream out("archive.xml");
  std::ofstream sec_out("secondary_archive.txt");

  // Open the hierarchical archive.
  SBL::IO::T_Hierarchical_serialization_xml_oarchive<Item>*
    xml = new SBL::IO::T_Hierarchical_serialization_xml_oarchive<Item>(out, sec_out);

  // Register the items in the internal map (and in the secondary archive, if any).
  xml->store_data(items.item_1);
  xml->store_data(items.item_2);

  // Serialize the items in the xml.
  *xml << boost::serialization::make_nvp("items", items);

  // Close the archives and the files.
  delete xml;
  out.close();
  sec_out.close();

  return 0;
}
