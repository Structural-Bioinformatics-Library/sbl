#ifndef _SBL_POLYPEPTIDE_CHAIN_CONTACT_MAP_HPP
#define _SBL_POLYPEPTIDE_CHAIN_CONTACT_MAP_HPP
 
#include <set>
#include <map>

// symmetric in i,j
class canonical_NNtoN_encoder{
  public:
  unsigned operator()(unsigned i, unsigned j) {
    unsigned ii = std::min(i, j), jj = std::max(i, j);
    return (ii+jj)*(ii+jj+1)/2+jj;
  }
};

// xfc check numerics
// return the pair encoded by ij
// suggestion: make the decoder canonical ie in the pair (smaller, larger)
class NtoNN_decoder{
  public:
  std::pair<unsigned, unsigned> operator()(unsigned ij) {
    unsigned m = floor((sqrt(8.*ij + 1.) - 1.)/2.);
    unsigned j = ij - int((m*(m+1))/2);
    unsigned i = m-j;
    return std::make_pair(i, j); 
  }
};


// A generic contact map, which can be used for whaterver (cov, non cov, etc)
//i===============================================================================
class Contact_map{
public:
  typedef std::set<unsigned> Contacts_set; // for one atom/particle
  typedef std::set<std::pair<unsigned, unsigned>> Ext_contacts_set;

private:
  std::string m_name;
  Contacts_set m_contacts;

public:
  Contact_map(std::string name) : m_name(name) {}

  // xfc: find a way to use a transform iterator
  Contacts_set::iterator contacts_begin() {return m_contacts.begin(); }
  Contacts_set::iterator contacts_end() {return m_contacts.end(); }
  
  inline void add_contact(unsigned i, unsigned j){
    m_contacts.insert(canonical_NNtoN_encoder()(i, j));
  }

  // todo xfc: return pairs
  // How to do these with transform iterators??
  Ext_contacts_set get_all_contacts(){
    Contacts_set::iterator itb = m_contacts.begin();
    Contacts_set::iterator ite = m_contacts.end();
    Ext_contacts_set ext_cset;
    for (; itb != ite; itb++) {
      ext_cset.insert(NtoNN_decoder()(*itb));
    }
    return ext_cset;
  }

  Ext_contacts_set get_contacts(unsigned i){
    Contacts_set::iterator itb = m_contacts.begin();
    Contacts_set::iterator ite = m_contacts.end();
    Ext_contacts_set ext_cset;
    for (; itb != ite; itb++) {
      std::pair<unsigned, unsigned> pair = NtoNN_decoder()(*itb);
      if (pair.first == i || pair.second == i) {
        ext_cset.insert(NtoNN_decoder()(*itb));
      }
    }
    return ext_cset;
  }  
};
  
// The class containing all pairs of contacts, covalent and non covalent
// Set by the Atoms_contacts_finder; used by the Elastic_network_model
//i===============================================================================
enum PC_contact_type {CT_COV, CT_NCOV, CT_HBOND, CT_SALTB, CT_SS};//indexed from 0 to N-1


class Pairwise_contacts_for_polypeptide_chain{
public:
  typedef std::set<unsigned> Contacts_set; // for one atom/particle
  // std::string: 
  typedef std::map<std::string, Contacts_set* > Contacts_map; // whole structure


private:
// todo: to make the maps symmetric: use the classical bijection N x N -> N
// https://math.stackexchange.com/questions/2781594/bijective-function-from-n-to-n-x-n

  Contact_map *m_cov_cmap;  // for covalent contacts
  Contact_map *m_ncov_cmap; // for non covalent contacts
  Contact_map *m_hbond_cmap; // for hydrogen bonds
  Contact_map *m_saltb_cmap; // for salt bridges
  Contact_map *m_disul_cmap; // for disulphide bridges
  
  std::vector<Contact_map*> m_maps;

public:
  // Constructor
  Pairwise_contacts_for_polypeptide_chain() {
    m_cov_cmap = new Contact_map("covalent_cmap");
    m_ncov_cmap = new Contact_map("non_covalent_cmap");
    m_hbond_cmap = new Contact_map("hydrogen_bond_cmap");
    m_saltb_cmap = new Contact_map("salt_bridges_cmap");
    m_disul_cmap = new Contact_map("disulphide_bridges_cmap");
    
    // maps to be accessd using the entries of the enum
    // xfc todo improve
    m_maps.push_back(m_cov_cmap);
    m_maps.push_back(m_ncov_cmap);
    m_maps.push_back(m_hbond_cmap);
    m_maps.push_back(m_saltb_cmap);
    m_maps.push_back(m_disul_cmap);
}

  // Destructor: now empty?
  ~Pairwise_contacts_for_polypeptide_chain(){
    delete m_cov_cmap;  // for covalent contacts
    delete m_ncov_cmap; // for non covalent contacts
    delete m_hbond_cmap; // for hydrogen bonds
    delete m_saltb_cmap; // for salt bridges
    delete m_disul_cmap; //
  }

  const Contact_map& get_cov_contacts_map() const {return *m_cov_cmap;}
  
  // todo edo
  // pick the right map and add the (i, j) contact
  void add_contact(PC_contact_type ct, unsigned i, unsigned j){
    m_maps[ct]->add_contact(i,j);
  }
  /* this function processes a generic map of type AMap
     todo: in the function: process amap
  template <class AMap>   void _dump_contacts(const AMap& amap, Archive& ar) const
  for (auto it = m_contacts_map.begin();
         it != m_contacts_map.end();
         it++) {
  
        // Key is integer
        ar & boost::serialization::make_nvp("Contact type", it->first);
  
        // Value is a set of int
        Pairwise_contacts_for_polypeptide_chain::Contacts_set contact_pairs = it->second;
        ar & BOOST_SERIALIZATION_NVP(contact_pairs);
    }
  */

  //todo edo
  template<class Archive>  void dump_contacts(Archive& ar) const{
  /*
  _dump_contacts<Contact_map>(*m_cov_cmap, ar);
   _dump_contacts<Contact_map>(*m_ncov_cmap, ar);
   // etc
  */
  }
};



/*
  // todo

    // Using iterator to access
    // key, value pairs present
    // inside the map
    
    for (auto it = contact_map.begin();
         it != contact_map.end();
         it++) {
  
        // Key is integer
        std::cout << it->first << " => ";
  
        // Value is a set of int
        std::set<int> st = it->second;
  
        // Ints will be printed
        // in sorted order as set
        // maintains the order
        for (auto it = st.begin();
             it != st.end(); it++) {
            std::cout << (*it) << ' ';
        }
        std::cout << '\n';
    }

    for (auto it = covalent_contact_map.begin();
         it != covalent_contact_map.end();
         it++) {
  
        // Key is integer
        std::cout << it->first << " => ";
  
        // Value is a set of int
        std::set<int> st = it->second;
  
        // Ints will be printed
        // in sorted order as set
        // maintains the order
        for (auto it = st.begin();
             it != st.end(); it++) {
            std::cout << (*it) << ' ';
        }
        std::cout << '\n';
    }
};
*/

#endif
