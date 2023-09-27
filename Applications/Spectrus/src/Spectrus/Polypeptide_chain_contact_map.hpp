#ifndef _SBL_POLYPEPTIDE_CHAIN_CONTACT_MAP_HPP
#define _SBL_POLYPEPTIDE_CHAIN_CONTACT_MAP_HPP

#include <set>
#include <map>

namespace SBL
{
  namespace CSB
  {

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
	assert( i <= j);//encoder codes as (min(), max())
    return std::make_pair(i, j);
  }
};

enum PC_contact_type {CT_COV, CT_NCOV, CT_HBOND, CT_SB, CT_SS};//indexed from 0 to N-1
const char* PC_contact_type_str[] = {"CT_COV", "CT_NCOV", "CT_HBOND", "CT_SB", "CT_SS"};

// A generic contact map, which can be used for whaterver (cov, non cov, etc)
//i===============================================================================
class Contact_map_for_one_ctype{
public:
  typedef std::set<unsigned> Contacts_set; // for one atom/particle
  typedef std::set<std::pair<unsigned, unsigned>> Ext_contacts_set;

private:
  PC_contact_type m_ctype;
  Contacts_set m_contacts;

public:
  Contact_map_for_one_ctype(PC_contact_type ctype) : m_ctype(ctype) {}

  // xfc: find a way to use a transform iterator
  Contacts_set::iterator contacts_begin() {return m_contacts.begin(); }
  Contacts_set::iterator contacts_end() {return m_contacts.end(); }
  // const iterators
  Contacts_set::const_iterator contacts_cbegin() const {return m_contacts.cbegin(); }
  Contacts_set::const_iterator contacts_cend() const {return m_contacts.cend(); }


  inline void add_contact(unsigned i, unsigned j){
    m_contacts.insert(canonical_NNtoN_encoder()(i, j));
  }

  // todo xfc: return pairs
  // How to do these with transform iterators??
  Ext_contacts_set get_all_contacts() const {
    Contacts_set::iterator itb = m_contacts.begin();
    Contacts_set::iterator ite = m_contacts.end();
    Ext_contacts_set ext_cset;
    for (; itb != ite; itb++) {
      ext_cset.insert(NtoNN_decoder()(*itb));
    }
    return ext_cset;
  }

  Ext_contacts_set get_contacts(unsigned i)const {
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

  PC_contact_type get_ctype() const {return m_ctype; }
  const unsigned size() const {return m_contacts.size(); }
};

// The class containing all pairs of contacts, covalent and non covalent
// Set by the Atoms_contacts_finder; used by the Elastic_network_model
//i===============================================================================



class Pairwise_contacts_for_polypeptide_chain{
public:
  typedef std::set<unsigned> Contacts_set;
  typedef std::set<std::pair<unsigned, unsigned>> Ext_contacts_set; // needed for dumper

private:
// todo: to make the maps symmetric: use the classical bijection N x N -> N
// https://math.stackexchange.com/questions/2781594/bijective-function-from-n-to-n-x-n

  Contact_map_for_one_ctype *m_cov_cmap;  // for covalent contacts
  Contact_map_for_one_ctype *m_ncov_cmap; // for non covalent contacts
  Contact_map_for_one_ctype *m_hbond_cmap; // for hydrogen bonds
  Contact_map_for_one_ctype *m_saltb_cmap; // for salt bridges
  Contact_map_for_one_ctype *m_disul_cmap; // for disulphide bonds

  std::map<PC_contact_type, Contact_map_for_one_ctype*> m_maps;

public:
  // Constructor
  Pairwise_contacts_for_polypeptide_chain() {
    m_cov_cmap = new Contact_map_for_one_ctype(CT_COV);
    m_ncov_cmap = new Contact_map_for_one_ctype(CT_NCOV);
    m_hbond_cmap = new Contact_map_for_one_ctype(CT_HBOND);
    m_saltb_cmap = new Contact_map_for_one_ctype(CT_SB);
    m_disul_cmap = new Contact_map_for_one_ctype(CT_SS);

    // maps to be accessd using the entries of the enum
    // MUST be in tha same order of enum !
    // xfc todo improve
    m_maps.insert( std::make_pair(CT_COV, m_cov_cmap) );
    m_maps.insert( std::make_pair(CT_NCOV, m_ncov_cmap) );
    m_maps.insert( std::make_pair(CT_HBOND, m_hbond_cmap) );

    m_maps.insert( std::make_pair(CT_SS, m_disul_cmap) );
    m_maps.insert( std::make_pair(CT_SB, m_saltb_cmap) );
}

  // Destructor: now empty?
  ~Pairwise_contacts_for_polypeptide_chain(){
    delete m_cov_cmap;  // for covalent contacts
    delete m_ncov_cmap; // for non covalent contacts
    delete m_hbond_cmap; // for hydrogen bonds
    delete m_saltb_cmap; // for salt bridges
    delete m_disul_cmap; // for disulphide bonds
  }

  const Contact_map_for_one_ctype& get_cov_contact_map() const {return *m_cov_cmap;}
  const Contact_map_for_one_ctype& get_ncov_contact_map() const {return *m_ncov_cmap;}
  const Contact_map_for_one_ctype& get_hbond_contact_map() const {return *m_hbond_cmap;}
  const Contact_map_for_one_ctype& get_saltb_contact_map() const {return *m_saltb_cmap;}
  const Contact_map_for_one_ctype& get_disul_contact_map() const {return *m_disul_cmap;}

  const Contact_map_for_one_ctype& get_contact_map(PC_contact_type ctype) const {
    switch  (ctype) {
    case CT_COV: return *m_cov_cmap; break;
    case CT_SS: return *m_disul_cmap; break;
    case CT_HBOND: return *m_hbond_cmap; break;
    case CT_SB:  return *m_saltb_cmap; break;
    case CT_NCOV: return *m_ncov_cmap; break;
    default : { std::cerr << "ERROR unknown contact type" << std::endl; exit(EXIT_FAILURE);};
    }
  }


  // pick the right map and add the (i, j) contact
  void add_contact(PC_contact_type ct, unsigned i, unsigned j){
    m_maps[ct]->add_contact(i,j);
  }

  // PC_contact_type {CT_COV, CT_NCOV, CT_HBOND, CT_SB, CT_SS}
  unsigned get_num_contacts(PC_contact_type ctype)  const{
    return m_maps.at(ctype)->size();
  }

  // this function processes a generic map of type AMap
  //   todo: in the function: process amap
  template <class AMap, class Archive>
  void _dump_contacts(const AMap& amap, Archive& ar) const {
    ar & BOOST_SERIALIZATION_NVP(amap->get_all_contacts());
  }

  template<class Archive>
  void dump_contacts(Archive& ar) const{
  _dump_contacts<Contact_map_for_one_ctype>(*m_cov_cmap, ar);
  _dump_contacts<Contact_map_for_one_ctype>(*m_ncov_cmap, ar);
  _dump_contacts<Contact_map_for_one_ctype>(*m_hbond_cmap, ar);
  _dump_contacts<Contact_map_for_one_ctype>(*m_saltb_cmap, ar);
  _dump_contacts<Contact_map_for_one_ctype>(*m_disul_cmap, ar);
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

  }//end namespace GT
}//end namespace CSB


#endif
