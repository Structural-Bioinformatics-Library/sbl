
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
#ifndef _SBL_CSB_SEEDER_BASIC_HPP_
#define _SBL_CSB_SEEDER_BASIC_HPP_

/** \file Seeder_basic.hpp
    \brief A basic seeder for the iterative alignment: the seeds have to be provided manually. 
    \author F. Cazals and T. Dreyfus and R. Tetley
    \details 
    <b>Namespace</b>: None\n
    
    <b>Dependency level</b>: 0\n
    
    <b>Dependency list</b>: None\n
    
    <b>External Dependency list</b> :  None
*/


namespace SBL
{
  namespace CSB
  {

    template <class StructureType>
    class T_Seeder_basic;


    /**
       \sbl_add_package_main_class{Iterative_alignment, T_Seeder_basic,
       Given two structures\, align them using Kpax_seeder,
       \details Given two structures\, align them using Kpax_seeder.
       }
    */

    template <class StructureType>
    class T_Seeder_basic
    {

    public:

      typedef StructureType                                 Structure_type;

      typedef T_Seeder_basic<Structure_type>                Self;

      typedef typename Structure_type::value_type           Residue;

      typedef std::pair<int, int>                           Aligned_pair;

      typedef double                                        Score_type;

      typedef std::pair<Score_type, Aligned_pair>           Seed_pair;

      typedef std::vector<Seed_pair>                        Seed_type;

      typedef typename std::vector<Seed_type>::iterator     Seed_iterator;

    private:
      //! \name Attributes
      //! @{

      //! The seeds
      std::vector<Seed_type> m_seeds;

      //! Alignment file
      static std::string s_align_filename;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor
      inline T_Seeder_basic() {};

      //! @}
      //! \name Internal public methods
      //! @{

    public:

      inline Score_type operator()(const Structure_type& struct_1, const Structure_type& struct_2);

      static inline void add_options(boost::program_options::options_description& options);

      inline void add_seed(Seed_type seed) {this->m_seeds.push_back(seed); };

      inline std::vector<Seed_type>& get_seeds(){return this->m_seeds; };

      inline Seed_iterator seeds_begin() {return this->m_seeds.begin(); };

      inline Seed_iterator seeds_end() {return this->m_seeds.end(); };

      inline std::size_t get_num_seeds() {return this->m_seeds.size(); };

      //! @}
      //! \name Internal private methods
      //! @{

    private:

      inline void load_seed_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment);

      //! @}

    }; //end class T_Seeder_basic

    template <class StructureType>
    std::string
    T_Seeder_basic<StructureType>::s_align_filename = "";


    template <class StructureType>
    void
    T_Seeder_basic<StructureType>::
    add_options(boost::program_options::options_description& options)
    {
      options.add_options()
        ("seed-alignment", boost::program_options::value<std::string>(&s_align_filename)->default_value(""), "Alignment file");
    }

    template <class StructureType>
    void
    T_Seeder_basic<StructureType>::
    load_seed_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment)
    {

      assert(this->s_align_filename.compare("") != 0);

      std::map<unsigned, unsigned> res_id_to_index_map_one;
      std::map<unsigned, unsigned> res_id_to_index_map_two;

      for(std::size_t i = 0; i < struct_1.size(); i++)
        res_id_to_index_map_one[struct_1[i].residue_sequence_number()] = i;

      for(std::size_t i = 0; i < struct_2.size(); i++)
        res_id_to_index_map_two[struct_2[i].residue_sequence_number()] = i;

      //read the file
      std::ifstream alignment_file(this->s_align_filename.c_str());
      std::string line;
      while(std::getline(alignment_file, line))
        {
          std::stringstream ss(line);
          unsigned i, j;
          ss >> i;
          ss >> j;
          Aligned_pair ij = std::make_pair(res_id_to_index_map_one.at(i), res_id_to_index_map_two.at(j));
          alignment.push_back(std::make_pair(1, ij));
        }
    }


    template <class StructureType>
    typename T_Seeder_basic<StructureType>::
    Score_type
    T_Seeder_basic<StructureType>::
    operator()(const StructureType& struct_1, const StructureType& struct_2)
    {
      return 0;
    };

  }//end namespace CSB

}//end namespace SBL

#endif
