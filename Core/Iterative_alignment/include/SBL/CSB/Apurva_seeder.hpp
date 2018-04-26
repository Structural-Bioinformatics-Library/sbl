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
#ifndef _SBL_CSB_APURVA_SEEDER_HPP_
#define _SBL_CSB_APURVA_SEEDER_HPP_

/** \file Apurva_seeder.hpp
    \brief Given two structures, align them using Apurva and return the alignment as a seed.  
   \author F. Cazals and T. Dreyfus and R. Tetley
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None

*/

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_
#include <SBL/CSB/Alignment_engine_structures_apurva.hpp>
#endif

namespace SBL
{
  namespace CSB
  {

    template <class StructureType>
    class T_Apurva_seeder;


    /**
       \sbl_add_package_main_class{Apurva_seeder, T_Apurva_seeder,

       \details Given two structures, align them using Apurva and use the alignment as a seed,
       }
    */

    template <class StructureType>
    class T_Apurva_seeder 
    {

    public:

      typedef StructureType                                 Structure_type;

      typedef double                                        Score_type;

      typedef typename SBL::CSB::T_Alignment_engine_structures_apurva<StructureType> Alignment_engine;

      typedef typename Alignment_engine::Alignment_type     Alignment_type;

      typedef typename Alignment_engine::Aligned_pair       Aligned_pair;

      typedef std::pair<Score_type, Aligned_pair>           Seed_pair;

      typedef std::vector<Seed_pair>                        Seed_type;

      typedef typename std::vector<Seed_type>::iterator     Seed_iterator;

    private:

      //! The seeds
      std::vector<Seed_type> m_seeds;

      //Use pdb SSE or templates to infer SSE type


      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor
      inline T_Apurva_seeder() {};

      //! @}
      //! \name Internal public methods
      //! @{

    public:

      inline Score_type operator()(const Structure_type& struct_1, const Structure_type& struct_2);

      static inline void add_options(boost::program_options::options_description& options);

      inline Seed_iterator seeds_begin() {return this->m_seeds.begin(); };

      inline Seed_iterator seeds_end() {return this->m_seeds.end(); };

      inline std::size_t get_num_seeds() {return this->m_seeds.size(); };

      //! @}
      //! \name Internal private methods
      //! @{

    private:

      //! @}

    }; //end class T_Apurva_seeder

    template <class StructureType>
    void
    T_Apurva_seeder<StructureType>::
    add_options(boost::program_options::options_description& options)
    {
    }

    

    template <class StructureType>
    typename T_Apurva_seeder<StructureType>::
    Score_type
    T_Apurva_seeder<StructureType>::
    operator()(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      Alignment_engine engine(struct_1, struct_2);
      engine.align();
      this->m_seeds.push_back(Seed_type());
      for(typename Alignment_type::iterator it = engine.get_alignment().begin();
          it != engine.get_alignment().end();
          it++)
        this->m_seeds.back().push_back(std::make_pair(1.0, *it));

      return engine.get_score();
    }


  }//end namespace CSB

}//end namespace SBL

#endif
