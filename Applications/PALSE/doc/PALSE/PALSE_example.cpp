//nvp for name-value-pair: allows to attribute a name to a
//serializable value. In this context, it is used for decomposing the
//serialization of a data structure
#include <boost/serialization/nvp.hpp>

//type of the archive file of the serialization: here, it is an output
//xml file (we will save the serialization in this file) 
#include <boost/archive/xml_oarchive.hpp>

#include <fstream> 
#include <iostream>

//Small data structure that we want to serialize
struct Data_type
{
  int index;
};

//Definition of the serialize method for our small data structure. It
//takes an archive and load or save the serializable fields of the data
//structure, as described in the method. The symbol "&" means that the
//operation is the same for loading or saving the data structure. 
namespace boost
{
  namespace serialization
  {
    template <class Archive>
    void serialize(Archive& ar, Data_type& data, const unsigned int version)
    {
      ar & boost::serialization::make_nvp("index", data.index);
    }
  }
}

//The main method creates an object of type Data_type, and then save
//it in a serialized xml archive.
int main() 
{ 

  Data_type data; data.index = 1;

  //first, open the file, then open the file as an output xml archive.
  std::ofstream out("test.xml");
  boost::archive::xml_oarchive* ar = new boost::archive::xml_oarchive(out);

  //save the data in the archive
  *ar << boost::serialization::make_nvp("data", data);

  //first close the archive, then close the file (the order is
  //important, since some additional information are dumped in the file
  //when closing the archive)

  delete ar;
  out.close();

  return 0;
}
//protein contact history::

//make the alpha shape

//sort the edges of the graph of residues, i.e make a map from vertex handle to res id, and sort pairs of vertices 
