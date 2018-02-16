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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _MOTIF_DISTANCE_COMPUTER_MODULE_HPP_
#define _MOTIF_DISTANCE_COMPUTER_MODULE_HPP_

/**
   \file Motif_distance_computer_module.hpp

   \brief Module computing the motif distance between two structures. 

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_CSB_CALPHA_RANK_COMPUTER_HPP_
#include <SBL/CSB/Calpha_rank_computer.hpp>
#endif

#include <SBL/CSB/Iterative_alignment.hpp>
#include <SBL/CSB/Kpax.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Motif_distance_computer_module;


    template <class ModuleTraits>
    class T_Motif_distance_computer_module : public SBL::Modules::Module_base
    {
      //Types

    public:

      typedef ModuleTraits                                                  Module_traits;

      typedef T_Motif_distance_computer_module<Module_traits>               Self;

      typedef SBL::Modules::Module_base                                     Base;

      //! \name Traits Requirements
      //! @{

    public:
  
      //! \brief Representation of the input structure.
      //! \details Should contain residues which have been previously ordered
      //! using a structural conservation criterion. Typically this is done by
      //! computing a Pairwise structural alignment and the so called Distance Difference
      //! Matrix. The value type is a wrapper over a residue. Requirements:
      //! \li Should have begin(), end() and size() functions.
      //! \li The objects it contains should have an accessor to the residue
      //! and its C-alpha rank. 
      typedef typename Module_traits::Structure                            Structure;

      typedef typename ModuleTraits::Motif_distance_computer               Motif_distance_computer;

      // typedef typename Module_traits::Calpha_rank_computer                 Calpha_rank_computer;

      typedef std::pair<Structure*, Structure*>                            Motif_pairing;

    private:

      typedef SBL::CSB::G_Score_computer                                   G_Score_computer;

      typedef SBL::CSB::T_Iterative_aligner<Structure, Motif_distance_computer, G_Score_computer> Iterative_aligner;

      typedef SBL::CSB::T_Alignment_engine_structures<Structure, Iterative_aligner> Alignment_engine;

      typedef SBL::CSB::T_Calpha_rank_computer<Structure, Alignment_engine>                  Calpha_rank_computer;

      //! \copydoc SBL::CSB::T_Alignment_engine::Sequence_length_type
      typedef typename Alignment_engine::Sequence_length_type                      Sequence_length_type;

      typedef typename Alignment_engine::Aligned_pair                               Aligned_pair;

      typedef typename Alignment_engine::Alignment_type                             Alignment_type;

    private:

      //! The Calpha rank computer
      Calpha_rank_computer                                                 m_calpha_rank_computer;
      
      //! The motif distance computer
      Motif_distance_computer                                              m_motif_seeder;

      //! The motif distance
      double                                                               m_motif_distance;

      //! All the motifs found 
      std::vector<Motif_pairing>                                           m_structural_motifs;

      //! The alignment engine
      Alignment_engine*                                                    m_engine;

      //! The alignment algorithm
      Iterative_aligner                                                    m_algorithm;

      //! alignment length
      std::size_t                                                          m_alignment_length;

      //! alignment lRMSD
      double                                                               m_alignment_lRMSD;

      //! alignment dRMSD
      double                                                               m_alignment_dRMSD;

      //! alignment seq identity
      double                                                               m_alignment_seq_id;

      //! alignment seq similarity
      double                                                               m_alignment_seq_sim;

      //! alignment score
      double                                                               m_alignment_score;


      //! Standard substitution matrix
      static SBL::CSB::Alignment_substitution_matrix_type                  s_matrix_type;

      //! Type of length to consider for percentage computations
      static Sequence_length_type s_length_type;

      //!The complete structures for alignment
      Structure*                                                           m_struct_1;
      Structure*                                                           m_struct_2;

      //! The aligned residues for the output
      Structure*                                                           m_aligned_residues_1;
      Structure*                                                           m_aligned_residues_2;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      inline T_Motif_distance_computer_module(void);

      inline T_Motif_distance_computer_module(const Self& other);

      //! \endcond
  
      //! @}
      //! \name Input Accessors
      //! @{

      inline void add_motif_pair(Motif_pairing pair) {this->m_structural_motifs.push_back(pair); };

      inline Structure*& get_struct_1(){return this->m_struct_1; };

      inline Structure*& get_struct_2(){return this->m_struct_2; };

      //! @}
      //! \name Output Accessors
      //! @{

      //! Return the aligned residues belonging to the first chain
      inline Structure*& get_aligned_structure_1(){return this->m_aligned_residues_1; };

      //! Return the aligned residues belonging to the second chain  
      inline Structure*& get_aligned_structure_2(){return this->m_aligned_residues_2; };

      inline double get_motif_distance() {return this->m_motif_distance; };

      //! Return the least RMSD
      inline double get_alignment_lRMSD() const {return this->m_alignment_lRMSD; };

      //! Return the distance RMSD
      inline double get_distance_RMSD() const {return m_alignment_dRMSD; };

      //! Return the alignment size
      inline unsigned get_size() const {return this->m_alignment_length; };

      //! Return the sequence similarity percentage
      inline double get_similarity_percentage() const {return this->m_alignment_seq_sim; };

      //! Return the sequence identity percentage
      inline double get_identity_percentage() const {return this->m_alignment_seq_id; };

      //! Return the alignment score
      inline double get_score() const {return this->m_alignment_score; };

      //! @}
      //! \name Mandatory Requirements
      //! @{
  
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      // //! \copydoc SBL::Modules::Module_base::get_output_prefix
      // inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);

    private:


      inline void update_aligned_structure_1();

      inline void update_aligned_structure_2();


    };//end class T_Motif_distance_computer_module

    //Implementation

    template <class ModuleTraits>
    typename T_Motif_distance_computer_module<ModuleTraits>::Sequence_length_type
    T_Motif_distance_computer_module<ModuleTraits>::
    s_length_type = T_Motif_distance_computer_module<ModuleTraits>::Alignment_engine::ALIGNMENT_SEQUENCE_LENGTH;

    template <class ModuleTraits>
    SBL::CSB::Alignment_substitution_matrix_type
    T_Motif_distance_computer_module<ModuleTraits>::s_matrix_type = SBL::CSB::BLOSUM_62;

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    T_Motif_distance_computer_module<ModuleTraits>::
    T_Motif_distance_computer_module(void)
      : Base()
    {
      this->m_aligned_residues_1 = new Structure();
      this->m_aligned_residues_2 = new Structure();
    };

    template <class ModuleTraits>
    T_Motif_distance_computer_module<ModuleTraits>::
    T_Motif_distance_computer_module(const Self& other)
      : Base()
    {
      this->m_aligned_residues_1 = new Structure();
      this->m_aligned_residues_2 = new Structure();
    };

    //! \endcond

    template <class ModuleTraits>
    bool
    T_Motif_distance_computer_module<ModuleTraits>::
    is_runnable(void) const
    {
      return this->m_structural_motifs.size() > 0;
    };


    template <class ModuleTraits>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      std::cout << this->m_structural_motifs.size() << std::endl;
      for(typename std::vector<Motif_pairing>::iterator it = this->m_structural_motifs.begin();
          it != this->m_structural_motifs.end();
          it++)
        this->m_motif_seeder.add_structural_motif(it->first, it->second);

      if(this->m_engine != NULL)
        delete this->m_engine;

      this->m_engine = new Alignment_engine(*this->m_struct_1, *this->m_struct_2, this->m_algorithm);
      this->m_engine->get_aligner().get_seeder() = &this->m_motif_seeder;

      this->m_engine->set_standard_substitution_matrix(Self::s_matrix_type);
      this->m_engine->align();

      this->m_alignment_dRMSD = this->m_engine->get_dRMSD();
      this->m_alignment_lRMSD = this->m_engine->get_lRMSD();
      this->m_alignment_length = this->m_engine->get_alignment().size();
      this->m_alignment_score = this->m_engine->get_score();
      this->m_alignment_seq_id = this->m_engine->get_identity_percentage();
      this->m_alignment_seq_sim = this->m_engine->get_similarity_percentage();

      //this->m_motif_distance = this->m_algorithm.get_seeder_score();
      this->m_motif_distance = this->m_motif_seeder.compute_distance();

      std::cout << "Motif distance: " << this->m_motif_distance << std::endl;

      // compute the calpha ranks
      this->m_calpha_rank_computer.get_first_structure() = this->get_struct_1();
      this->m_calpha_rank_computer.get_second_structure() = this->get_struct_2();
      this->m_calpha_rank_computer.get_alignment_engine() = this->m_engine;

      this->m_calpha_rank_computer.compute_Calpha_atom_ranks();

      this->update_aligned_structure_1();
      this->update_aligned_structure_2();
    };

    template<class ModuleTraits>
    void 
    T_Motif_distance_computer_module<ModuleTraits>::
    update_aligned_structure_1()
    {
      const Alignment_type& alignment = this->m_engine->get_alignment();
      this->m_aligned_residues_1->clear();

      for(unsigned i = 0; i < alignment.size(); i++)
        this->m_aligned_residues_1->push_back((*this->get_struct_1())[alignment[i].first]);
    };

    template<class ModuleTraits>
    void 
    T_Motif_distance_computer_module<ModuleTraits>::
    update_aligned_structure_2()
    {
      const Alignment_type& alignment = this->m_engine->get_alignment();
      this->m_aligned_residues_2->clear();

      for(unsigned i = 0; i < alignment.size(); i++)
        this->m_aligned_residues_2->push_back((*this->get_struct_2())[alignment[i].second]);
    };

    template <class ModuleTraits>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      this->m_engine->statistics(out, Self::s_length_type);
    };

    template <class ModuleTraits>
    typename T_Motif_distance_computer_module<ModuleTraits>::
    Self*
    T_Motif_distance_computer_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Motif_distance_computer_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Motif_distance_computer_module";
    };

    template <class ModuleTraits>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      //Dot graph
      std::ofstream dot_out((prefix + "_alignment.dot").c_str());
      this->m_engine->print_alignment(dot_out);
      std::ofstream txt_out((prefix + "_final_alignment.txt").c_str());
      this->m_engine->print_txt_alignment(txt_out);
      dot_out.close();
      txt_out.close();
    };

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Motif_distance_computer_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Iterative alignment");
      Iterative_aligner::add_options(options);
      return options;
    }
    
  }//end namespace Modules

}//end namespace SBL

#endif
