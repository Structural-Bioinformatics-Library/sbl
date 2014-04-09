#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/serialization/list.hpp>
#include <iostream>
#include <fstream>
#include <map>

template <class Dummy = void>
struct Item
{
  static std::map<int, Item<Dummy>*> items;
  int index;
  static int count;

  Item():index(count++){}
  ~Item(){count--;}
};

//si je serialize des pointeurs, je vais automatiquement creer la structure

//non intrusive template serialization (youpi)
//on va tout passer en non intrusif

//maintenant, pour serializer partiellement, on peut utiliser le non
//intrusif: 
namespace boost {
  namespace serialization {

    //partial serialization for xml. The partial serialization assume that:
    //-- for loading, the item exists already somewhere 
    //-- for saving, the item has a special index identifying it
    template<class Dummy>
    void serialize(boost::archive::xml_oarchive& ar, Item<Dummy>* item, const unsigned int version)
    {
      //here, the item has a serialization index set, we just dump this index
      ar & boost::serialization::make_nvp("serialization_index", item->index);
    }

    template<class Dummy>
    void serialize(boost::archive::xml_iarchive& ar, Item<Dummy>* item, const unsigned int version)
    {
      //here, the item has no serialization index, and we do not want to copy the object since it exists somewhere
      unsigned n;
      ar & boost::serialization::make_nvp("serialization_index", n);
      delete item;
      item = Item<Dummy>::items.find(n)->second;
    }

    //total serialization in general
    template<class Archive, class Dummy>
    void serialize(Archive & ar, Item<Dummy>& item, const unsigned int version)
    {
      ar & boost::serialization::make_nvp("index", item.index);
      ar & boost::serialization::make_nvp("serialization_index", item.index);
      if(Item<Dummy>::items.find(item.index) == Item<Dummy>::items.end())
	Item<Dummy>::items.insert(std::make_pair(item.index, &item));
    }
        
  } // namespace serialization
} // namespace boost

template <class Dummy>
int Item<Dummy>::count = 0;
template <class Dummy>
std::map<int, Item<Dummy>*> Item<Dummy>::items;

int main()
{
  std::list<Item<>*> first_items;
  std::list<Item<>*> second_items;

  for(unsigned i = 0; i < 10; i++)
    {
      Item<>* item = new Item<>();
      first_items.push_back(item);
      second_items.push_back(item);
    }
  
  std::ofstream out_bin_f("test.bin");
  boost::archive::binary_oarchive* out_bin = new boost::archive::binary_oarchive(out_bin_f);
  *out_bin << boost::serialization::make_nvp("list", first_items);
  
  std::ofstream out_xml_f("test.xml");
  boost::archive::xml_oarchive* out_xml = new boost::archive::xml_oarchive(out_xml_f);
  *out_xml << boost::serialization::make_nvp("list", second_items);
  delete out_bin;
  delete out_xml;

  out_bin_f.close();
  out_xml_f.close();

  std::cout << "Saved items: " << Item<>::count << std::endl;

  return 0;
}
