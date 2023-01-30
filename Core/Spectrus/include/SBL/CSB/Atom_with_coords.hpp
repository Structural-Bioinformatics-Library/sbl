#ifndef _SBL_ATOM_WITH_COORDS_HPP_
#define _SBL_ATOM_WITH_COORDS_HPP_
 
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

// Define a custom Point type for the Kd_tree used to find neighboring residues
template <class AtomType>
class T_Point_xyz_with_atom{
public:
  typedef AtomType Atom_type;
  
public:
    double vec[3];
    Atom_type* m_atom;// Atom from the PCRep
    
public:
    T_Point_xyz_with_atom() { vec[0]= vec[1] = vec[2] = 0; m_atom=NULL;}
    T_Point_xyz_with_atom(double x, double y, double z, Atom_type* p) 
    { vec[0]=x; vec[1]=y; vec[2]=z;  m_atom = p;}

    double x() const { return vec[ 0 ]; }
    double y() const { return vec[ 1 ]; }
    double z() const { return vec[ 2 ]; }
    double& x() { return vec[ 0 ]; }
    double& y() { return vec[ 1 ]; }
    double& z() { return vec[ 2 ]; }
    bool operator==(const T_Point_xyz_with_atom<Atom_type>& p) const{
      return (x() == p.x()) && (y() == p.y()) && (z() == p.z())  ;
    }
    bool  operator!=(const T_Point_xyz_with_atom<Atom_type>& p) const { return ! (*this == p); }

    Atom_type* get_atom() {return m_atom;}
  }; //end of class

  template <class AtomType>
  struct Construct_coord_iterator {
    typedef  const double* result_type;
    const double* operator()(const T_Point_xyz_with_atom<AtomType>& p) const
    { return static_cast<const double*>(p.vec); }
    const double* operator()(const T_Point_xyz_with_atom<AtomType>& p, int)  const
    { return static_cast<const double*>(p.vec+3); }
  };
  
// The class containing all pairs of contacts, covalent and non covalent
// Set by the Atoms_contacts_finder; used by the Elastic_network_model
class Pairwise_contacts_for_polypeptide_chain{
public:
  typedef std::set<unsigned> Contacts_set;
  typedef std::map<std::string, Contacts_set* > Contacts_map;

private:
// todo: to make the maps symmetric: use the classical bijection N x N -> N
// https://math.stackexchange.com/questions/2781594/bijective-function-from-n-to-n-x-n

  Contacts_map m_contacts_map;
  Contacts_set output_contacts_set;
  Contacts_map output_contacts_map;

public:
  // Constructor
  Pairwise_contacts_for_polypeptide_chain(){}

  // Destructor: de-allocate the individual sets
  ~Pairwise_contacts_for_polypeptide_chain(){
    Contacts_map::iterator c_itb = m_contacts_map.begin(), 
      c_ite = m_contacts_map.end();
    for(; c_itb != c_ite; c_itb++)
      delete c_itb->second;
  }

  // 
  inline void add_contact(unsigned i, unsigned j, std::string contact_type){
    if (m_contacts_map.count(contact_type) == 0) {
      m_contacts_map[contact_type] = new Contacts_set;
    }

    m_contacts_map[i]->insert(canonical_NNtoN_encoder(i, j));
  }

  const Contacts_set get_contacts_set(std::string contact_type) const {
    output_contacts_set.clear()
    if (m_contacts_map.count(contact_type) == 0) {
      return output_contacts_set;
    }
    else {
      Contacts_set::iterator c_itb = m_contacts_map[contact_type].begin(), 
      c_ite = m_contacts_map[contact_type].end();
      for(; c_itb != c_ite; c_itb++) {
        output_contacts_set.insert(NtoNN_decoder(c_itb));
      }
      return output_contacts_set;
    }
    return }

  const Contacts_map get_contacts_map() const {
    output_contacts_map.clear()
    Contacts_map::iterator c_itb = m_contacts_map.begin(), 
      c_ite = m_contacts_map.end();
    for(; c_itb != c_ite; c_itb++) {
      output_contacts_map[c_itb->first] = get_contacts_set(c_itb->first);
    }

    return output_contacts_map
  }
  
  // direct dump into a stream
  template <class Archive> inline void dumper_contacts (Archive& ar, std::string contact_type) const;
  // is it worth serializing all contacts ... xml file
  //void serialize(bla bla) { make_nvp("pairwise_contacts", m_contact_map_covalent);}
};

template <class Archive>
void Pairwise_contacts_for_polypeptide_chain::dumper_contacts(Archive& ar) const {
  for (auto it = m_contacts_map.begin();
         it != m_contacts_map.end();
         it++) {
  
        // Key is integer
        ar & boost::serialization::make_nvp("Contact type", it->first);
  
        // Value is a set of int
        Pairwise_contacts_for_polypeptide_chain::Contacts_set contact_pairs = it->second;
        ar & BOOST_SERIALIZATION_NVP(contact_pairs);
    }
}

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
