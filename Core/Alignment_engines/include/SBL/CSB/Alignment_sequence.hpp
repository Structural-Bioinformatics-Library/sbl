// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//                
//
#ifndef _SBL_CSB_ALIGNMENT_SEQUENCE_HPP_
#define _SBL_CSB_ALIGNMENT_SEQUENCE_HPP_

/**
   \file Alignment_sequence.hpp
   \brief Data structure representing a sequence of residues in the alignement engine
   \author Frederic Cazals and Tom Dreyfus and Romain Tetley
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _SBL_SCB_RESIDUE_TO_ONE_LETTER_CODE_HPP_
#include <SBL/CSB/residue_to_one_letter_code.hpp>
#endif

#include <SBL/IO/Residue_view.hpp>

namespace SBL
{
  namespace CSB
  {
    //List of classes
    template <class ResidueBase>  class T_Alignment_residue;
    template <class ResidueBase>  class T_Alignment_sequence;


    /**
       \sbl_add_package_internal_class{Alignment_engines,T_Alignment_residue,
       Representation of a residue in the alignement engines,
       Representation of a residue in the alignement engines
       \details Representation of a residue in the alignement engines.

       \tparam ResidueBase Base representation of a residue\, e.g from PDB / mmCIF format
       }
    */
    template<class ResidueBase>
    class T_Alignment_residue
    {

      //Types
  
    public:

      typedef T_Alignment_residue<ResidueBase> Self;
  
      //! 1 letter code representation of a residue name.
      typedef char                              Residue_name;
  
      //! \name Attributes
      //! @{
  
    private:
  
      ResidueBase* m_res;
      
      double       m_x;
      
      double       m_y;
      
      double       m_z;
  
      //! @}
      //! \name Constructors
      //! @{
  
    public:

      //! Init this residue with a base residue.
      inline T_Alignment_residue(ResidueBase& res)
	: m_res(&res), m_x(0), m_y(0), m_z(0)
      {
	this->set_coordinates(this->m_res->atoms_begin(), this->m_res->atoms_end());
      }
  
      //! @}
      //! \name Accessors
      //! @{
  
    public:
      
      //! Sequence number of the underlying residue.
      inline int residue_sequence_number(void)const
      {
	return this->m_res->residue_sequence_number();
      }

      //! Chain identifier of the underlying residue.
      inline char chain_identifier(void)const
      {
	return this->m_res->chain_identifier();
      }
      
      //! Base residue wrapped by this DS.
      inline const ResidueBase& residue(void)const
      {
	return *this->m_res;
      }
      
      //! One letter code of this residue.
      inline Residue_name get_name(void)const
      {
	return residue_to_one_letter_code(*this->m_res);
      }
      
      //! X coordinate of the C-alpha.
      inline double x(void)const
      {
	return this->m_x;
      }
      
      //! Y coordinate of the C-alpha.
      inline double y(void)const
      {
	return this->m_y;
      }
      
      //! Z coordinate of the C-alpha.
      inline double z(void)const
      {
	return this->m_z;
      }
  
      //! @}
      //! \name I/O
      //! @{
  
    public:
  
      //! VMD and PyMOL drawing
      template <class MolecularViewer>
      static void Molecular_view(MolecularViewer& viewer, const T_Alignment_residue<ResidueBase>& res)
      {
	viewer << *res.m_res;
      }
  
      //! @}
      //! \name Internal
      //! @{
  
    private:
      
      //! Set coordinates as C-alpha coordinates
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
  
      //! @}
    };// end class Alignment_residue
    
    /**
       \sbl_add_package_internal_class{Alignment_engines,T_Alignment_sequence,
       Representation of a sequence of residues in the alignement engines,
       Representation of a sequence of residues in the alignement engines
       \details Representation of a sequence of residues in the alignement engines.
       \tparam ResidueBase Base representation of a residue\, e.g from PDB / mmCIF formats
       }
    */
    template<class ResidueBase>
    class T_Alignment_sequence : public std::vector<T_Alignment_residue<ResidueBase> >
    {

      //Types
      
    public:
      
      typedef T_Alignment_sequence<ResidueBase> Self;

      //! Representation of a residue in the sequence.
      typedef T_Alignment_residue<ResidueBase>  Residue;

      //! Representation of the unit to align, here a residue.
      typedef Residue                            Alignment_unit;
      
      //! Name used for representing the unit to align, here the one letter code of a residue.
      typedef typename Residue::Residue_name     Alignment_unit_name;
      
      //! Identifier of the unit to align, here the residue sequence number of the residue.
      typedef int                                Alignment_unit_rep;

      //! \name Constructors
      //! @{
      
    public:

      //! Init a sequence from a range of base residues.
      template <class InputIterator>
      inline T_Alignment_sequence(InputIterator begin, InputIterator end)
      {
	std::copy(begin, end, std::back_inserter(*this));
      }
      
      //! @}
      
    };// end class T_Alignment_sequence

  } // end namespace CSB
} // end namespace SBL

#endif
