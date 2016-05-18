#include "residue_to_one_letter_code.hpp"

#include <SBL/IO/ESBTL_residue_view.hpp>

template<class ResidueBase>
class T_Residue
{
public:
  typedef char Residue_name;
private:
  ResidueBase* m_res;
public:
  inline T_Residue(ResidueBase& res)
  : m_res(&res)
  {
  }
  inline Residue_name get_name(void)const{return residue_to_one_letter_code(*this->m_res);}
  
  //VMD and PyMOL drawing
  template <class MolecularViewer>
  static void Molecular_view(MolecularViewer& viewer, const T_Residue<ResidueBase>& res)
  {
    viewer << *res.m_res;
  }
};
  
template<class ResidueBase>
class T_Sequence : public std::vector<T_Residue<ResidueBase> >
{
public:
  typedef T_Residue<ResidueBase>         Residue;
  typedef Residue                        Alignment_unit;
  typedef typename Residue::Residue_name Alignment_unit_name;
  typedef int                            Alignment_unit_rep;
  template <class InputIterator>
  inline T_Sequence(InputIterator begin, InputIterator end)
  {
    std::copy(begin, end, std::back_inserter(*this));
  }
};
