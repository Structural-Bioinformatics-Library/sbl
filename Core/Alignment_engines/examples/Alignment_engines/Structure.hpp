#include "residue_to_one_letter_code.hpp"

#include <SBL/IO/ESBTL_residue_view.hpp>

template <class ResidueBase>
class T_Residue
{
public:
  typedef char Residue_name;
private:
  ResidueBase* m_res;
  double       m_x;
  double       m_y;
  double       m_z;

public:

  inline T_Residue(ResidueBase& res)
    : m_res(&res),
      m_x(0),
      m_y(0),
      m_z(0)
  {
    this->set_coordinates(this->m_res->atoms_begin(), this->m_res->atoms_end());
  }
private:
  template <class InputIterator>
  inline void set_coordinates(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      if((*it).atom_name().compare("CA") == 0)
	{
	  this->m_x = (*it).x();
	  this->m_y = (*it).y();
	  this->m_z = (*it).z();
	  break;
	}
  }
public:
  inline int residue_sequence_number(void)const{return this->m_res->residue_sequence_number();}
  inline const ResidueBase& residue(void)const{return *this->m_res;}
  inline Residue_name get_name(void)const{return residue_to_one_letter_code(*this->m_res);}
  inline double x(void)const{return this->m_x;}
  inline double y(void)const{return this->m_y;}
  inline double z(void)const{return this->m_z;}

  //VMD and PyMOL drawing
  template <class MolecularViewer>
  static void Molecular_view(MolecularViewer& viewer, const T_Residue<ResidueBase>& res)
  {
    viewer << *res.m_res;
  }
};
  
template <class ResidueBase>
class T_Structure : public std::vector<T_Residue<ResidueBase> >
{
public:
  typedef T_Residue<ResidueBase>         Residue;
  typedef Residue                        Alignment_unit;
  typedef typename Residue::Residue_name Alignment_unit_name;
  typedef int                            Alignment_unit_rep;
  template <class InputIterator>
  inline T_Structure(InputIterator begin, InputIterator end)
  {
    std::copy(begin, end, std::back_inserter(*this));
  }
};


// //Specialization of the structure to access in Apurva:
// //-- the residue sequence number
// //-- the sse starts and ends residue sequence numbers
// template <class ResidueBase>
// class T_Specialized_structure_accessor<T_Structure<ResidueBase> >
// {
// public:
//   typedef T_Structure<ResidueBase>                   Structure;
//   typedef typename Structure::Alignment_unit_rep     Residue_rep;
//   typedef typename Structure::Alignment_unit_rep     Residue_index;
//   typedef typename ResidueBase::Chain::Model::System System;;
// private:
//   const Structure* m_structure;
// public:
//   inline T_Specialized_structure_accessor(const Structure& structure): m_structure(&structure) {}
//   template <class OutputIterator>
//   inline OutputIterator sse_resid_starts(OutputIterator out)const
//   {
//     const System& s = this->m_structure->front().residue().chain().model().system();
//     for(typename System::Helices_const_iterator it = s.helices_begin(); it != s.helices_end(); it++)
//       *out = (*it).initial_residue_sequence_number();
//     for(typename System::Sheet_identifiers_iterator it = s.sheet_identifiers_begin(); it != s.sheet_identifiers_end(); it++)
//       for(typename System::Sheet_const_iterator jt = s.sheet_begin(*it); jt != s.sheet_end(*it); jt++)
// 	*out = (*jt).initial_residue_sequence_number();
//     return out;
//   }
//   template <class OutputIterator>
//   inline OutputIterator sse_resid_ends(OutputIterator out)const
//   {
//     const System& s = this->m_structure->front().residue().chain().model().system();
//     for(typename System::Helices_const_iterator it = s.helices_begin(); it != s.helices_end(); it++)
//       *out = (*it).terminal_residue_sequence_number();
//     for(typename System::Sheet_identifiers_iterator it = s.sheet_identifiers_begin(); it != s.sheet_identifiers_end(); it++)
//       for(typename System::Sheet_const_iterator jt = s.sheet_begin(*it); jt != s.sheet_end(*it); jt++)
// 	*out = (*jt).terminal_residue_sequence_number();
//     return out;
//   }
//   inline Residue_index index(Residue_rep rep)const{return (*this->m_structure)[rep].residue().residue_sequence_number();}
// };
