// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Simon Marillet
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_HPP_
#define _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_HPP_

/**
   \file Alignment_engine_structures.hpp
   \brief Base engine for making alignments between structures.
   \author Frederic Cazals and Tom Dreyfus and Simon Marillet and Romain Tetley
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_HPP_
#include <SBL/CSB/Alignment_engine.hpp>
#endif

#ifndef _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#include <SBL/Models/Conformation_traits_point_d.hpp>

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class StructureType, class AlignerAlgorithm, class FT, class MolecularDistance>
    class T_Alignment_engine_structures;

    /**
       \sbl_add_package_main_class{Alignment_engines,T_Alignment_engine_structures,
       Base engine for making alignments between structures.,
       Base engine for making alignments between structures
       \details 
       It inherits from the generic interface for all alignments and
       provide its base functionality. It also implements
       functionality specific to structural alignments\, in particular
       for anaylzing and comparing alignments. The specific functionality concerns:

       <ul>
       <li> the molecular distance between the two aligned structures (e.g the lRMSD)\,</li>
       <li> the Distance Difference Matrix (DDM)\,</li>
       <li> the dRMSD of the alignment.</li>
       </ul>

       Due to geometric nature of the structural alignment\, the
       structure type requires that its units define 3D
       coordinates\, i.e the Alignment_unit defines methods x()\, y()
       and z().

       \tparam StructureType Representation of a structure : it requires in particular to define the type Alignment_unit for the geometric representation of a unit to align (e.g a residue or a nucleotid with associated 3D coordinates)\, the type Alignment_unit indexing the units in the structure\, the method size() to return the length of the sequence\, and the operator [Alignment_unit_rep] for accessing to the corresponding unit of the structure.

       \tparam AlignerAlgorithm Base functor for the algorithm that makes the alignment between the two input structures : it requires to define a type Score_type for the score (e.g a double\, or a pair of doubles if two scores are required)\, to take two input structures and an output iterator over pairs of Alignment_unit_rep for the output alignment\, and to return the score of the algorithm

       \tparam FT Number type representation used for all statistics except the algorithm score.

       \tparam MolecularDistance Distance functor between two molecular structures (default is lRMSD).
       }
    */
    template <class StructureType, class AlignerAlgorithm, class FT = double, class MolecularDistance = T_Least_RMSD_cartesian<typename CGAL::Cartesian_d<FT>::Point_d> >
    class T_Alignment_engine_structures : public T_Alignment_engine<StructureType, AlignerAlgorithm, FT>
    {

      //Types

    public:

      typedef T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance> Self;

      typedef T_Alignment_engine<StructureType, AlignerAlgorithm, FT>            Base;

      //! \copydoc T_Alignment_engine::Alignment_unit
      typedef typename Base::Alignment_unit                                      Alignment_unit;

      //! \copydoc T_Alignment_engine::Alignment_unit_rep
      typedef typename Base::Alignment_unit_rep                                  Alignment_unit_rep;

      //! \copydoc T_Alignment_engine::Alignment_unit_name
      typedef typename Base::Alignment_unit_name                                 Alignment_unit_name;

      //! \copydoc T_Alignment_engine::Score_type
      typedef typename Base::Score_type                                         Score_type;

      //! \copydoc T_Alignment_engine::Aligned_pair
     typedef typename Base::Aligned_pair                                        Aligned_pair;

      //! \copydoc T_Alignment_engine::Alignment_type
     typedef typename Base::Alignment_type                                      Alignment_type;
      
      //! \copydoc T_Alignment_engine::Substitution_matrix
      typedef typename Base::Substitution_matrix                                Substitution_matrix;

      //! \copydoc T_Alignment_engine::Matrix_function
      typedef typename Base::Matrix_function                                    Matrix_function;

      //! \copydoc T_Alignment_engine::Sequence_length_type
      typedef typename Base::Sequence_length_type                               Sequence_length_type;

      //! DDM for computing the dRMSD.
      typedef std::vector<std::vector<FT> >                                     Distance_difference_matrix;

      //! Data type representing a conformation used in the lRMSD computation (constructor takes (dimension, begin_coordinates, end_coordinates)).
      typedef typename CGAL::Cartesian_d<FT>::Point_d                           Conformation;
      
      //! \name Attributes
      //! @{

    private:
      
      //Analysis

      //! The ddm is empty and filled when it is required, either for the ddm itself, either for the dRMSD.
      Distance_difference_matrix m_ddm;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      //!Constructor initializing the input structures and possibly the aligner algorithm.
      inline T_Alignment_engine_structures(const StructureType& struct_1, const StructureType& struct_2, const AlignerAlgorithm& aligner = AlignerAlgorithm());
    
      //! @}
      //! \name Overloaded Algorithm
      //! @{

    public:

      inline void align(void);

      inline void align(unsigned verbose, std::ostream& out);

      //! @}
      //! \name Structures Analysis
      //! @{

    public:

      inline const Distance_difference_matrix& get_distance_difference_matrix(void);

      inline FT get_dRMSD(void);

      inline FT get_lRMSD(void);

      inline void statistics(std::ostream& out, Sequence_length_type type);

    private:

      inline void compute_distance_difference_matrix(void);

      //! @}

    };//end class T_Alignment_engine_structures

    //Implementation

    template <class StructureType, class AlignerAlgorithm, class FT, class MolecularDistance>
    T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance>::T_Alignment_engine_structures(const StructureType& struct_1, const StructureType& struct_2, const AlignerAlgorithm& aligner)
      : Base(struct_1, struct_2, aligner),
	m_ddm()
    {
    }

    template <class StructureType, class AlignerAlgorithm, class FT, class MolecularDistance>
    void
    T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance>::
    align(void)
    {
      Base::align();
      this->m_ddm.clear();
    }

    template <class StructureType, class AlignerAlgorithm, class FT, class MolecularDistance>
    void
    T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance>::
    align(unsigned verbose, std::ostream& out)
    {
      Base::align(verbose, out);
      this->m_ddm.clear();
    }

    template <class StructureType, class AlignerAlgorithm, class FT, class MolecularDistance>
    const typename T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance>::Distance_difference_matrix&
    T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance>::
    get_distance_difference_matrix(void)
    {
      if(this->m_ddm.empty())
        this->compute_distance_difference_matrix();
      return this->m_ddm;
    }
    
    template <class StructureType, class AlignerAlgorithm, class FT, class MolecularDistance>
    FT
    T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance>::
    get_dRMSD(void)
    {
      //This first call to the accessor allows to compute the ddm if
      //it has never been called.
      std::size_t n = this->get_distance_difference_matrix().size();
      
      if(n == 0)
        return 0;
      
      //This is the number of distances under the diagonal in the ddm.
      n = n*(n - 1)/2;
      
      FT d = 0;
      for(std::size_t i = 0; i < this->get_alignment().size(); i++)
        for(std::size_t j = i+1; j < this->get_alignment().size(); j++)
          d += this->m_ddm[i][j]*this->m_ddm[i][j];
      
      
      return CGAL::sqrt(d/n);
    }
    
    template <class StructureType, class AlignerAlgorithm, class FT, class MolecularDistance>
    FT
    T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance>::
    get_lRMSD(void)
    {
      std::vector<FT> coords_1;
      std::vector<FT> coords_2;
      for(unsigned i = 0; i < this->get_alignment().size(); i++)
        {
          if((this->get_alignment()[i].first < 0) || (this->get_alignment()[i].second < 0))
            continue;
          coords_1.push_back(this->get_first_sos()[this->get_alignment()[i].first].x());
          coords_1.push_back(this->get_first_sos()[this->get_alignment()[i].first].y());
          coords_1.push_back(this->get_first_sos()[this->get_alignment()[i].first].z());
          coords_2.push_back(this->get_second_sos()[this->get_alignment()[i].second].x());
          coords_2.push_back(this->get_second_sos()[this->get_alignment()[i].second].y());
          coords_2.push_back(this->get_second_sos()[this->get_alignment()[i].second].z());
        }

      if(this->get_alignment().empty())
        return 0;
      
      Conformation align_1(coords_1.size(), coords_1.begin(), coords_1.end());
      Conformation align_2(coords_2.size(), coords_2.begin(), coords_2.end());
      return MolecularDistance()(align_1, align_2);
    }
    
    
    template <class StructureType, class AlignerAlgorithm, class FT, class MolecularDistance>
    void
    T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance>::
    statistics(std::ostream& out, Sequence_length_type type)
    {
      Base::statistics(out, type);
      out << "Alignment lRMSD : " << this->get_lRMSD() << std::endl;
      out << "Alignment dRMSD : " << this->get_dRMSD() << std::endl;
    }
    
    template <class StructureType, class AlignerAlgorithm, class FT, class MolecularDistance>
    void
    T_Alignment_engine_structures<StructureType, AlignerAlgorithm, FT, MolecularDistance>::
    compute_distance_difference_matrix(void)
    {
      this->m_ddm.clear();
      
      this->m_ddm.resize(this->get_alignment().size());
      for(std::size_t i = 0; i < this->get_alignment().size(); i++)
        this->m_ddm[i].resize(this->get_alignment().size(), 0);
      
      for(std::size_t i = 0; i < this->get_alignment().size(); i++)
        {
          const Alignment_unit& p1 = this->get_first_sos()[this->get_alignment()[i].first];
          const Alignment_unit& p2 = this->get_second_sos()[this->get_alignment()[i].second];
          for(std::size_t j = i+1; j < this->get_alignment().size(); j++)
            {
              const Alignment_unit& q1 = this->get_first_sos()[this->get_alignment()[j].first];
              const Alignment_unit& q2 = this->get_second_sos()[this->get_alignment()[j].second];
              FT d1 = CGAL::sqrt(
                                 (q1.x() - p1.x())*(q1.x() - p1.x()) +
                                 (q1.y() - p1.y())*(q1.y() - p1.y()) +
                                 (q1.z() - p1.z())*(q1.z() - p1.z())
                                 );
              FT d2 = CGAL::sqrt(
                                 (q2.x() - p2.x())*(q2.x() - p2.x()) +
                                 (q2.y() - p2.y())*(q2.y() - p2.y()) +
                                 (q2.z() - p2.z())*(q2.z() - p2.z())
                                 );
              FT d = CGAL::abs(d1 - d2);
              this->m_ddm[i][j] = d;
              this->m_ddm[j][i] = d;
            }
        }
      
    }   
    
  }//end namespace CSB
  
}//end namespace SBL

#endif
