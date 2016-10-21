#include <SBL/IO/Multiple_archives_serialization_xml_iarchive.hpp>
#include <iostream>
#include <fstream>
#include <boost/serialization/list.hpp>

//Simple structure with an index.
struct Item
{
  int index;
 static int count;

  Item():index(count++) {}

};//end struct Item

int Item::count = 0;

//Wrapper taking a list of items.
struct Items
{
  std::list<Item> list;

};//end struct Items

namespace boost {
  namespace serialization {

    // Serialization of Item: if the archive is the main one, we do not serialize the index.
    template<class Archive>
    void serialize(Archive& ar, Item& item, const unsigned BOOST_PFTO int version)
    {
      if(!SBL::IO::is_main_archive(ar))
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

  // Open the main archive.
  SBL::IO::T_Multiple_archives_serialization_xml_iarchive<Item>*
    xml = new SBL::IO::T_Multiple_archives_serialization_xml_iarchive<Item>(in, sec_in);

  // Load the items from the xml.
  *xml >> boost::serialization::make_nvp("items", items);

  for(std::list<Item>::const_iterator it = items.list.begin(); it != items.list.end(); it++)
    std::cout << "Item : " << (*it).index << std::endl;

  // Close the archives and the files.
  delete xml;
  in.close();
  sec_in.close();

  return 0;
}
