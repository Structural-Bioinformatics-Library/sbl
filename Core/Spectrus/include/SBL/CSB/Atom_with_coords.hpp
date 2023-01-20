#ifndef _SBL_ATOM_WITH_COORDS_HPP_
#define _SBL_ATOM_WITH_COORDS_HPP_
 
#include <set>
#include <map>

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
  typedef std::map<unsigned, Contacts_set* > Contact_map_non_covalent;
  typedef std::map<unsigned, Contacts_set* > Contact_map_covalent;
  
  typedef std::set<unsigned> Contacts_non_covalent_set;
  typedef std::set<unsigned> Contacts_covalent_set;

private:
// todo: to make the maps symmetric: use the classical bijection N x N -> N
 https://math.stackexchange.com/questions/2781594/bijective-function-from-n-to-n-x-n

  Contacts_non_covalent_set m_non_covalent_contacts;
  Contacts_covalent_set    m_covalent_contacts;

public:
  // Constructor
  Pairwise_contacts_for_polypeptide_chain(){}

  // Destructor: de-allocate the individual sets
  ~Pairwise_contacts_for_polypeptide_chain(){
    Contact_map_covalent::iterator c_itb = m_contact_map_covalent.begin(), 
      c_ite = m_contact_map_covalent.end();
    for(; c_itb != c_ite; c_itb++)
      delete c_itb->second;

    Contact_map_non_covalent::iterator nc_itb = m_contact_map_covalent.begin(), 
      nc_ite = m_contact_map_covalent.end();
    for(; nc_itb != nc_ite; nc_itb++)
      delete nc_itb->second;
  }

  // 
  inline void add_covalent_contact(unsigned i, unsigned j){
    // Q: should this be symmetrical in i,j??
    // If key i is not in map yet, allocate space for set
    if (m_contact_map_covalent.count(i) == 0) {
      m_contact_map_covalent[i] = new Contacts_set;
    }
    // In any case, insert element j in set of element i
    m_contact_map_covalent[i]->insert(j);
  }

  inline void add_non_covalent_contact(unsigned i, unsigned j){
    // Q: should this be symmetrical in i,j??
    if (m_contact_map_non_covalent.count(i) == 0) {
      m_contact_map_non_covalent[i] = new Contacts_set;
    }
    m_contact_map_non_covalent[i]->insert(j);
  }

  const Contact_map_covalent& get_contact_map_covalent() const {return m_contact_map_covalent;}
  const Contact_map_non_covalent& get_contact_map_non_covalent() const {return m_contact_map_non_covalent;}
  
  // direct dump into a stream
  void covalent_contacts_dumper(std::ostream& os) const;
  // is it worth serializing all contacts ... xml file
  //void serialize(bla bla) { make_nvp("pairwise_contacts", m_contact_map_covalent);}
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
