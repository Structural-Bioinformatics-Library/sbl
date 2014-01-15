#ifndef _RNA_CONFORMATION_HPP_
#define _RNA_CONFORMATION_HPP_

#include "RNA_decoder.hpp"
template <class Dummy = void>
class T_RNA_conformation
{
  
  
protected:

  //! the sequence A/C/G/T/U

  static std::string s_sequence;
  static RNA_decoder s_decoder;

  //! the dot-bracket structure
  std::string m_structure;
  
  //! the permutation form 
  std::vector<unsigned> m_perm_structure;
  

public:
  T_RNA_conformation(){}
  T_RNA_conformation(const std::string& structure) : m_structure(structure){
    s_decoder.transform_dot_bracket_to_vector_of_coords(m_structure,m_perm_structure);
  }
  
  static void set_sequence(std::string& sequence){
    s_sequence =  sequence;
  }
  const std::string& get_sequence()const{
    return s_sequence;
  }
 
  void set_structure(std::string& structure){
    m_structure = structure;
  }
  const std::string& get_structure()const{
    return m_structure;
  }
  const std::vector<unsigned>& get_perm_structure()const{
    return m_perm_structure;
  }

  unsigned dimension(void)const{
    return m_perm_structure.size();
  }
  friend inline std::ostream& operator <<(std::ostream& out, const T_RNA_conformation<Dummy>& s){
    out<<" "<< s.get_structure();
    
    return out; 
  }
 
  friend class access;
      
  template<class Archive>
  void save(Archive& ar, const unsigned version)const
  {
    unsigned d = this->dimension();
    ar << boost::serialization::make_nvp("dimension", d);
    ar << boost::serialization::make_nvp("coordinates", get_sequence());
  }
      
  template<class Archive> 
  void load(Archive& ar, const unsigned version)
  {
    unsigned d;
    std::string structure;
    ar >> boost::serialization::make_nvp("dimension", d);
    ar >> boost::serialization::make_nvp("coordinates", structure);
    m_structure =  structure;
    s_decoder.transform_dot_bracket_to_vector_of_coords(m_structure,m_perm_structure);

  }
};

template <class Dummy>
std::string T_RNA_conformation<Dummy>::s_sequence="";

template <class Dummy>
RNA_decoder T_RNA_conformation<Dummy>::s_decoder;

struct RNA_conformation : public T_RNA_conformation<> {RNA_conformation(): T_RNA_conformation<>(){}RNA_conformation(const std::string& structure): T_RNA_conformation<>(structure){}};

#endif
