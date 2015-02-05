#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <iostream>
#include <fstream>
#include <boost/serialization/list.hpp>

//Simple structure with an index.
class Item
{
public:
  int index;
 static int count;

  Item():index(count++) {}

};//end class Item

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

typedef SBL::IO::T_Hierarchical_serialization_xml_iarchive<Item> Archive;

// #include <boost/archive/impl/basic_xml_iarchive.ipp>
// #include <boost/archive/impl/xml_iarchive_impl.ipp>
// #include <boost/archive/impl/archive_serializer_map.ipp>

// namespace boost
// {
//   namespace archive
//   {
//     template class basic_xml_iarchive<Archive>;
//     template class xml_iarchive_impl<Archive>;
//     template class detail::archive_serializer_map<Archive>;
//   }
// }

// BOOST_SERIALIZATION_REGISTER_ARCHIVE(Archive) 

int main()
{
  //Items to load from the xml.
  Items items;
  
  // Open the files for the archive and the secondary archive (not mandatory).
  std::ifstream in("archive.xml");
  std::ifstream sec_in("secondary_archive.txt");

  // Open the hierarchical archive.
  Archive* xml = new Archive(in, sec_in);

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
