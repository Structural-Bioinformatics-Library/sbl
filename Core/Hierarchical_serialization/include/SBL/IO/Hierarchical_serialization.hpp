#ifndef _IO_HIERARCHICAL_SERIALIZATION_HPP_
#define _IO_HIERARCHICAL_SERIALIZATION_HPP_

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

//the idea is the following:
//I want to serialize on two times:

//-- first, in a part of the code, I will load or save some objects

//--second, in another part of the code, I will load or save a data structure referring to those objects

//I need a data structure allowing to link both serialization

//We cannot assume that the objects are saved in a particular order
//(for example, they are saved from a list, but in the data structure,
//they are sorted, so the original order is not preserved) Hence, we
//need to map the objects to an index (the serialization index, or
//handle)

//Note that pointers are not duplicated

namespace IO
{

  //List of classes
  template <class Archive, class SerializedItem, class IsLowerItem>
  class T_Hierarchical_serialization;

  template <class Archive, class SerializedItem, class IsLowerItem = std::less<SerializedItem> >
  class T_Hierarchical_serialization
  {

  public:

    typedef T_Hierarchical_serialization<Archive,
					 SerializedItem, 
					 IsLowerItem>                 Self;

    typedef std::map<SerializedItem, unsigned, IsLowerItem>           Item_to_index_map;

    typedef std::vector<SerializedItem>                               Index_to_item_map;

  private:
    
    Archive*          m_archive;

    Item_to_index_map m_item_to_index;

    Index_to_item_map m_index_to_item;

  public:

    inline T_Hierarchical_serialization(Archive* archive);

    inline unsigned save_item(SerializedItem item);

    inline std::pair<unsigned, SerializedItem> load_next_item(void);

    inline unsigned get_index_of(SerializedItem item);

    inline SerializedItem get_item_of(unsigned index);

  };//end class T_Hierarchical_serialization

  template <class Archive, class SerializedItem, class IsLowerItem>
  T_Hierarchical_serialization<Archive, SerializedItem, IsLowerItem>::
  T_Hierarchical_serialization(Archive* archive)
    : m_archive(archive)
  {
  }

  template <class Archive, class SerializedItem, class IsLowerItem>
  unsigned 
  T_Hierarchical_serialization<Archive, SerializedItem, IsLowerItem>::
  save_item(SerializedItem item)
  {
    typename Item_to_index_map::const_iterator 
      find = this->m_item_to_index.find(*it);
    if(find != this->m_item_to_index.end())
      return find->second;
	
    unsigned serialization_index = this->m_index_to_item.size();
    *this->m_archive << boost::serialization::make_nvp("item", *it);
    this->m_item_to_index.insert(std::make_pair(*it, seialization_index));
    this->m_index_to_item.push_back(*it);
    
    return serialization_index;
  }

  template <class Archive, class SerializedItem, class IsLowerItem>
  std::pair<unsigned, SerializedItem>
  T_Hierarchical_serialization<Archive, SerializedItem, IsLowerItem>::
  load_next_item(void)
  {
    SerializedItem item;
    this->m_archive* >> boost::serialization::make_nvp("item", item);
    typename Item_to_index_map::const_iterator 
      find = this->m_item_to_index.find(item);
    if(find != this->m_item_to_index.end())
      return std::make_pair(find->second, find->first);
	
    unsigned serialization_index = this->m_index_to_item.size();
    this->m_item_to_index.insert(std::make_pair(*it, serialization_index));
    this->m_index_to_item.push_back(*it);
    
    return std::make_pair(serialization_index, item);
  }

  template <class Archive, class SerializedItem, class IsLowerItem>
  unsigned 
  T_Hierarchical_serialization<Archive, SerializedItem, IsLowerItem>::
  get_index_of(SerializedItem item)
  {
    return this->save_item(item);
  }

  template <class Archive, class SerializedItem, class IsLowerItem>
  SerializedItem
  T_Hierarchical_serialization<Archive, SerializedItem, IsLowerItem>::
  get_item_of(unsigned index)
  {
    std::pair<unsigned, SerializedItem> p;
    while(index >= this->m_index_to_item.size())
      p = this->load_next_item();
    return this->m_index_to_item[index];
  }

};//end namespace IO


#endif
