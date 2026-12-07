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
#ifndef _PAIRWISE_STRUCTURAL_ALIGNMENT_MODULE_HPP_
#define _PAIRWISE_STRUCTURAL_ALIGNMENT_MODULE_HPP_

/**
   \file Pairwise_structural_alignment_module.hpp

   \brief Module for aligning two structures.

   \author Romain Tetley

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#include "ChimeraX_alignment_script.hpp"

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _SBL_CSB_ALIGNMENT_STRUCTURES_MODULE_HPP_
#include <SBL/Modules/Alignment_structures_module.hpp>
#endif

#ifndef _SBL_CSB_SCORE_ORDERING_COMPUTER_HPP_
#include "Score_ordering_computer.hpp"
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, class AlignmentEngine> class T_Pairwise_structural_alignment_module;

    /**
       \sbl_add_module{Structural_motifs,T_Pairwise_structural_alignment_module,
       Module which computes a pairwise structural alignment of two protein structures,
       Module which computes a pairwise structural alignment of two protein structures
       \details It is designed such that the input can be either a
       collection of 3D spheres representing the particles\, or a
       collection of particles with the type derived from
       \sbl_ref_package{ParticleTraits}\, depending on the type of the
       output \eql{\alpha}-complex:

       \tparam ModuleTraits Traits class defining the types
       T_Alpha_complex_of_molecular_model_module::Alpha_complex and
       T_Alpha_complex_of_molecular_model_module::Particles_container.
       }
    */

    template <class ModuleTraits, class AlignmentEngine>
    class T_Pairwise_structural_alignment_module : public SBL::Modules::T_Alignment_structures_module<ModuleTraits, AlignmentEngine>
    {

    public:

      //-------------------------------------- Base requirements ---------------------------------//

      typedef SBL::Modules::T_Alignment_structures_module<ModuleTraits, AlignmentEngine> Base;

      typedef T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>      Self;

      typedef AlignmentEngine                                                            Alignment_engine;

      typedef typename Alignment_engine::Aligned_pair                                    Aligned_pair;

      typedef typename Alignment_engine::Alignment_type                                  Alignment_type;

      typedef typename Base::Sequence_length_type                                        Sequence_length_type;

      typedef typename Base::Structure                                                   Structure;

      typedef typename ModuleTraits::Residue_set                                         Residue_set;

      typedef typename ModuleTraits::Alignment_residue                                   Alignment_residue;

      typedef typename ModuleTraits::Atom                                                Atom;

      typedef typename ModuleTraits::Molecular_system                                    Molecular_system;

      typedef typename ModuleTraits::Shelf                                               Shelf;

      typedef SBL::CSB::T_Score_ordering_computer<Structure, Alignment_engine>           Score_ordering_computer;


      //----------------------------------------- New requirements -------------------------------//

      //! \brief The run type for the module.
      //! \details SCORE type dictates that the module should run the initial alignment and compute calpha ranks.
      //! LRMSD dictates that the module should only compute the alignment and return the lRMSD (used for the module
      //! collection).
      enum run_type {SCORE, LRMSD, RANDOM};

    private:
      //! \name Attributes
      //! @{
      //! The score ordering computer
      Score_ordering_computer                                           m_score_ordering_computer;

      //! Set this module to run as an initial alignment, or as part of a collection
      run_type                                                          m_run_type;

      //! The index of the identified motif (only for collection run type)
      int                                                               m_motif_index;

      //! The persistence values for the compared blocks
      std::pair<double, double>                                         m_persistence_one;
      std::pair<double, double>                                         m_persistence_two;

      double                                                            m_lRMSD;
      double                                                            m_lRMSD_ratio;
      double                                                            m_dRMSD;

      double                                                            m_seq_identity_percentage;
      double                                                            m_seq_similarity_percentage; 

      unsigned                                                          m_alignment_size;

      //! The number of connected components in the current motif for each chain
      unsigned                                                          m_num_cc_one;
      unsigned                                                          m_num_cc_two;


      //! The aligned residues for the output
      Structure*                                                        m_aligned_residues_1;
      Structure*                                                        m_aligned_residues_2;

      //! To keep track of the number of motifs identified
      static int                                                        s_number_of_motifs;

      //! Viewer type (pymol, vmd or none)
      static std::string                                                s_viewer;

      //! The maximum accepted lRMSD threhsold
      static double                                                     s_lRMSD_threshold;

      //! The minimum size of a motif
      static unsigned                                                   s_size_threshold;

      //! lRMSD of the reference alignment.
      static double                                                     s_ref_lRMSD;

      //! To store useful information common to all modules
      static Shelf*                                                     s_shelf;

    public:

      inline T_Pairwise_structural_alignment_module(void);

      inline T_Pairwise_structural_alignment_module(const Self& other);

      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      //! \copydoc SBL::Modules::Module_base::get_options
      inline const boost::program_options::options_description* get_options(void)const;

      //! \copydoc SBL::Modules::Module_base::get_options
      inline boost::program_options::options_description*& get_options(void);

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      // //! \copydoc SBL::Modules::Module_base::get_output_prefix
      // inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Printers
      //! @{

      //! Print the alignment (as a pairing of residue sequence numbers)
      inline void print_alignment(const std::string& filename);

      //! Write a PyMol script
      inline void write_pymol_script(const std::string& filename);

      //! Write a ChimeraX script (same content as the PyMOL script)
      inline void write_chimerax_script(const std::string& filename);

      //! Serialize
      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);

      //! @}
      //! \name Accessors
      //! @{


      //! Return the aligned residues belonging to the first chain
      inline Structure*& get_aligned_structure_1(){return this->m_aligned_residues_1; };

      //! Return the aligned residues belonging to the second chain  
      inline Structure*& get_aligned_structure_2(){return this->m_aligned_residues_2; };

      //! Return the least RMSD
      inline double get_alignment_lRMSD() const {return this->m_lRMSD; };

      //! Return the distance RMSD
      inline double get_distance_RMSD() const {return m_dRMSD; };

      //! Return the alignment size
      inline unsigned get_size() const {return this->get_alignment().size(); };

      //! Return the sequence similarity percentage
      inline double get_similarity_percentage() const {return this->m_seq_similarity_percentage; }

      //! Return the sequence identity percentage
      inline double get_identity_percentage() const {return this->m_seq_identity_percentage; }

      //! Return the first motif as a residue set (as defined in the traits class). 
      // Necessary to build the Hasse diagram
      inline Residue_set get_first_chain_motif_as_residue_set(void);

      //! Return the second motif as a residue set (as defined in the traits class).
      // Necessary to build the Hasse diagram
      inline Residue_set get_second_chain_motif_as_residue_set(void);

      inline double get_lrmsd_ratio(void){return this->m_lRMSD_ratio; };

      inline bool is_structural_motif(void) const {return this->get_size() > Self::s_size_threshold && this->m_lRMSD_ratio < Self::s_lRMSD_threshold; };

      template<class OutputIterator>
      inline void get_first_structure_score_ordering(OutputIterator out);

      template<class OutputIterator>
      inline void get_second_structure_score_ordering(OutputIterator out);

      static inline unsigned get_size_threshold(void) {return Self::s_size_threshold; };

      //! Return the shelf
      static inline Shelf*& get_shelf(){return Self::s_shelf; };

      //! @}
      //! \name Modifiers
      //! @{


      //! Set the persistence values for the blocks
      void set_persistence_one(std::pair<double, double> persistence){ this->m_persistence_one = persistence; };

      void set_persistence_two(std::pair<double, double> persistence){ this->m_persistence_two = persistence; };

      //! Set the reference lRMSD (used to determine if a motif is interesting)
      static inline void set_reference_lrmsd(double lrmsd){ Self::s_ref_lRMSD = lrmsd; };

      //! Set the run type of the module
      // This is rendered necessary because our program is a bootstrap method
      // which runs several alignments. We denote two types of runs:
      // Calpha -> To compute the Calpha ranks of the atoms and build
      // the incremental residue contact history map
      // lRMSD -> Just computes the lRMSD and compares it to a ratio to determine
      // if the motif is interesting
      inline void set_run_type(run_type new_type){m_run_type = new_type;};

      //! @}
      //! \name Internal methods
      //! @{

    private:

      //! First run type: computes the calpha ranks fo each residue
      inline void run_for_score_ordering(unsigned verbose, std::ostream& out);

      //! Second run type: computes the lRMSD and examines the lRMSD / ref_lRMSD ratio
      // to determine if the found motif is considered interesting
      inline void run_for_lrmsd();

      static inline bool compare_with_resid(Alignment_residue r_one, Alignment_residue r_two);

      //XRT: THIS IS IN STANDBY
      //! Computes the number of connected components in a given chain
      inline unsigned compute_number_of_cc(const Structure& particles);

      //! Creates a list of all the domains which particles belong to
      inline void create_domains_list(std::list<string>& domains, const Structure& particles);
      
      //! Creates a list of unique resids in the structure
      inline  void  create_atom_serial_numbers_list(std::list<unsigned>& atomsids, const Structure& structure);
      
      //! Creates a list of unique resids in the structure
      inline  void  create_resids_list(std::list<unsigned>& resids, const Structure& structure);
      
      inline void update_aligned_structure_1();

      inline void update_aligned_structure_2();

      inline void recover_full_chain(const Structure* particles, std::vector<Atom>& full_chain);

    };//end class T_Pairwise_structural_alignment_module

    //Implementation



    //-------------------------------- Static initializations ----------------------------------//

    template <class ModuleTraits, class AlignmentEngine>
    string T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::s_viewer = "pymol";

    template <class ModuleTraits, class AlignmentEngine>
    int T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::s_number_of_motifs = 0;

    template <class ModuleTraits, class AlignmentEngine>
    unsigned T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::s_size_threshold = 10;

    template <class ModuleTraits, class AlignmentEngine>
    double T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::s_lRMSD_threshold = 0.8;

    template <class ModuleTraits, class AlignmentEngine>
    double T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::s_ref_lRMSD = 0;

    template <class ModuleTraits, class AlignmentEngine>
    typename T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    Shelf* T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::s_shelf = NULL;


    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class AlignmentEngine>
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    T_Pairwise_structural_alignment_module(void)
      : Base()
    {
      m_aligned_residues_1 = new Structure();
      m_aligned_residues_2 = new Structure();
      m_run_type = SCORE;
    }

    template <class ModuleTraits, class AlignmentEngine>
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    T_Pairwise_structural_alignment_module(const Self& other)
      : Base(other)
    {
      m_aligned_residues_1 = new Structure();
      m_aligned_residues_2 = new Structure();
      m_run_type = SCORE;
    }

    template <class ModuleTraits, class AlignmentEngine>
    const boost::program_options::options_description*
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    get_options(void)const
    {
      return Base::get_options();
    };

    template <class ModuleTraits, class AlignmentEngine>
    boost::program_options::options_description*&
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    get_options(void)
    {
      return Base::get_options();
    };

    template <class ModuleTraits, class AlignmentEngine>
    boost::program_options::options_description
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    add_options(void)
    {
      boost::program_options::options_description options = Base::add_options();
      options.add_options()
        ("motif-size",
         boost::program_options::value<unsigned>(&this->s_size_threshold)->default_value(10),
         "The minimum size of a motif"
         )
        ("lrmsd-threshold",
         boost::program_options::value<double>(&this->s_lRMSD_threshold)->default_value(0.8),
         "The maximum accepted lRMSD threshold for a motif.")
        ("motif-viewer",
         boost::program_options::value<std::string>(&SBL::Modules::structural_motifs_script_viewer())->default_value("pymol"),
         "Viewer of the motif and alignment scripts: pymol, chimerax or both");

      return options;
    };

    template <class ModuleTraits, class AlignmentEngine>
    bool
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    check_options(std::string& message)const
    {
      if(!SBL::Modules::structural_motifs_valid_script_viewer())
        {
          message = "Error: motif viewer should be pymol, chimerax or both !";
          return false;
        }
      return Base::check_options(message);
    };


    template <class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    run(unsigned verbose, std::ostream& out)
    {
      if (m_run_type == SCORE)
        run_for_score_ordering(verbose, out);
      else
        run_for_lrmsd();
    }

    template <class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    run_for_score_ordering(unsigned verbose, std::ostream& out)
    {

      // Make sure the residues are in the correct order
      std::sort(this->get_first_structure()->begin(), this->get_first_structure()->end(), compare_with_resid);
      std::sort(this->get_second_structure()->begin(), this->get_second_structure()->end(), compare_with_resid);

      // Run the alignment
      Base::run(verbose, out);

      //Record the statistics
      this->m_alignment_size = this->get_alignment().size();
      this->m_lRMSD = this->get_alignment_engine()->get_lRMSD();
      this->m_dRMSD = this->get_alignment_engine()->get_dRMSD();
      this->m_seq_identity_percentage = this->get_alignment_engine()->get_identity_percentage();
      this->m_seq_similarity_percentage = this->get_alignment_engine()->get_similarity_percentage();

      // compute the score ordering
      this->m_score_ordering_computer.get_first_structure() = this->get_first_structure();
      this->m_score_ordering_computer.get_second_structure() = this->get_second_structure();
      this->m_score_ordering_computer.get_alignment_engine() = this->get_alignment_engine();
      this->m_score_ordering_computer.build_score_ordering();

      //Update the aligned residues
      this->update_aligned_structure_1();
      this->update_aligned_structure_2();

      //Update the reference lRMSD for later stages
      Self::set_reference_lrmsd(this->m_lRMSD);
    };

    template <class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    run_for_lrmsd()
    {
      // Make sure the residues are in the correct order
      std::sort(this->get_first_structure()->begin(), this->get_first_structure()->end(), compare_with_resid);
      std::sort(this->get_second_structure()->begin(), this->get_second_structure()->end(), compare_with_resid);

      // The aligner belongs to the engine: copy it before deleting the engine
      // (get_aligner_algorithm() dereferences the engine, which may also be NULL on the first run).
      typename Base::Aligner_algorithm aligner;
      if(this->get_alignment_engine() != NULL)
        {
          aligner = this->get_aligner_algorithm();
          delete this->get_alignment_engine();
          this->get_alignment_engine() = NULL;
        }
      this->get_alignment_engine() = new Alignment_engine(*this->get_first_structure(), *this->get_second_structure(), aligner);

      this->get_alignment_engine()->set_blosum_62();

      this->get_alignment_engine()->align();

      //Update the aligned residues
      this->update_aligned_structure_1();
      this->update_aligned_structure_2();

      //Record the statistics
      this->m_alignment_size = this->get_alignment().size(); 
      this->m_lRMSD = this->get_alignment_engine()->get_lRMSD();
      this->m_dRMSD = this->get_alignment_engine()->get_dRMSD();
      this->m_lRMSD_ratio = this->m_lRMSD / Self::s_ref_lRMSD;
      this->m_seq_identity_percentage = this->get_alignment_engine()->get_identity_percentage();
      this->m_seq_similarity_percentage = this->get_alignment_engine()->get_similarity_percentage();

    };

    template<class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    print_alignment(const std::string& filename)
    {
      std::ofstream a_out(filename.c_str());
      Alignment_type alignment = this->get_alignment_engine()->get_alignment();
      typename Alignment_type::iterator it;
      for(it = alignment.begin(); it != alignment.end(); it++)
        a_out <<  (*this->get_first_structure())[it->first].residue()->residue_sequence_number() << "\t" <<  (*this->get_second_structure())[it->second].residue()->residue_sequence_number() << endl;
      a_out.close();
    };

    template<class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    update_aligned_structure_1()
    {
      const Alignment_type& alignment = this->get_alignment();
      this->m_aligned_residues_1->clear();

      for(unsigned i = 0; i < alignment.size(); i++)
        this->m_aligned_residues_1->push_back((*this->get_first_structure())[alignment[i].first]);
    };

    template<class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    update_aligned_structure_2()
    {
      const Alignment_type& alignment = this->get_alignment();
      this->m_aligned_residues_2->clear();

      for(unsigned i = 0; i < alignment.size(); i++)
        this->m_aligned_residues_2->push_back((*this->get_second_structure())[alignment[i].second]);

    };


    template<class ModuleTraits, class AlignmentEngine>
    typename T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::Residue_set 
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    get_first_chain_motif_as_residue_set()
    {
      std::set<unsigned> residues;

      typename Structure::iterator it = this->m_aligned_residues_1->begin();
      for(; it != this->m_aligned_residues_1->end(); it++)
        residues.insert(it->residue_sequence_number());
      Residue_set result(this->m_motif_index, residues);
      return result;
    };

    template<class ModuleTraits, class AlignmentEngine>
    typename T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::Residue_set 
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    get_second_chain_motif_as_residue_set()
    {
      std::set<unsigned> residues;

      typename Structure::iterator it = this->m_aligned_residues_2->begin();
      for(; it != this->m_aligned_residues_2->end(); it++)
        residues.insert(it->residue_sequence_number());
      Residue_set result(this->m_motif_index, residues);
      return result;
    };

    template<class ModuleTraits, class AlignmentEngine>
    template <class OutputIterator>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    get_first_structure_score_ordering(OutputIterator out)
    {
      const Alignment_type& alignment = this->get_alignment_engine()->get_alignment();
      for(typename Score_ordering_computer::Score_ordering_iterator it = this->m_score_ordering_computer.score_ordering_begin();
          it != this->m_score_ordering_computer.score_ordering_end();
          it++)
        {
          double score = it->first;
          int i = it->second.first;
          int j = it->second.second;
          Aligned_pair ij = std::make_pair((*this->get_first_structure())[alignment[i].first].residue_sequence_number(), (*this->get_first_structure())[alignment[j].first].residue_sequence_number());
          *out = std::make_pair(score, ij);
        }
    };

    template<class ModuleTraits, class AlignmentEngine>
    template <class OutputIterator>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    get_second_structure_score_ordering(OutputIterator out)
    {
      const Alignment_type& alignment = this->get_alignment_engine()->get_alignment();
      for(typename Score_ordering_computer::Score_ordering_iterator it = this->m_score_ordering_computer.score_ordering_begin();
          it != this->m_score_ordering_computer.score_ordering_end();
          it++)
        {
          double score = it->first;
          int i = it->second.first;
          int j = it->second.second;
          Aligned_pair ij = std::make_pair((*this->get_second_structure())[alignment[i].second].residue_sequence_number(), (*this->get_second_structure())[alignment[j].second].residue_sequence_number());
          *out = std::make_pair(score, ij);
        }
    };

    template <class ModuleTraits, class AlignmentEngine>
    bool
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    compare_with_resid(Alignment_residue r_one, Alignment_residue r_two)
    {
      return r_one.residue()->residue_sequence_number() < r_two.residue()->residue_sequence_number();
    };

    template<class ModuleTraits, class AlignmentEngine>
    template <class Archive>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      std::list<string> domains_one, domains_two;
      create_domains_list(domains_one, *this->get_first_structure());
      create_domains_list(domains_two, *this->get_second_structure());
      
      std::list<unsigned> atoms_one, atoms_two;
      create_atom_serial_numbers_list(atoms_one, *m_aligned_residues_1);
      create_atom_serial_numbers_list(atoms_two, *m_aligned_residues_2);
      
      std::list<unsigned> resids_one, resids_two;
      create_resids_list(resids_one, *m_aligned_residues_1);
      create_resids_list(resids_two, *m_aligned_residues_2);
      
      // global info/stats
      ar & boost::serialization::make_nvp("alignment_size", this->m_alignment_size);
      ar & boost::serialization::make_nvp("lrmsd", this->m_lRMSD);
      ar & boost::serialization::make_nvp("drmsd", this->m_dRMSD);
      ar & boost::serialization::make_nvp("seq_similarity", this->m_seq_similarity_percentage);
      ar & boost::serialization::make_nvp("seq_identity", this->m_seq_identity_percentage);
      ar & boost::serialization::make_nvp("motif_index", this->m_motif_index);
      
      // first motif
      ar & boost::serialization::make_nvp("first_motif_persistence", this->m_persistence_one);
      ar & boost::serialization::make_nvp("first_motif_resids", resids_one);
      // ar & boost::serialization::make_nvp("first_motif_atom_serial_numbers", atoms_one);
      // ar & boost::serialization::make_nvp("first_motif_atoms", this->m_aligned_residues_1);//xml too heavy
      ar & boost::serialization::make_nvp("first_motif_domains", domains_one);
      //ar & boost::serialization::make_nvp("first_motif_number_cc", m_num_cc_one);
      
      // second motif
      ar & boost::serialization::make_nvp("second_motif_persistence", this->m_persistence_two);
      ar & boost::serialization::make_nvp("second_motif_resids", resids_two);
      // ar & boost::serialization::make_nvp("second_motif_atom_serial_numbers", atoms_two);
      // ar & boost::serialization::make_nvp("second_motif_atoms", this->m_aligned_residues_2);//xml too heavy
      ar & boost::serialization::make_nvp("second_motif_domains", domains_two);
      //ar & boost::serialization::make_nvp("second_motif_number_cc", m_num_cc_two);
    };

    template<class ModuleTraits, class AlignmentEngine>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    create_domains_list(std::list<string>& domains, const Structure& structure)
    {
      for(typename Structure::const_iterator it = structure.begin(); it != structure.end(); it++){
        domains.push_back(it->residue()->atoms_begin()->get_annotations().domain);
      }
      domains.sort();
      domains.unique();
    };


     //! Creates a list of unique resids in the structure
      template<class ModuleTraits, class AlignmentEngine>
      void 
      T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
      create_atom_serial_numbers_list(std::list<unsigned>& atomids, const Structure& structure)
    {
      for(typename Structure::const_iterator it = structure.begin(); it != structure.end(); it++){
	auto itb = it->residue()->atoms_begin(), ite = it->residue()->atoms_end();
	for(; itb != ite; itb++)
	  atomids.push_back(itb->atom_serial_number()); 
      }
      atomids.sort();
      atomids.unique();//should be useless
    };   

    // To be called with m_aligned_residues_1 and m_aligned_residues_2
    template<class ModuleTraits, class AlignmentEngine>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    create_resids_list(std::list<unsigned>& resids, const Structure& structure)
    {
      for(typename Structure::const_iterator it = structure.begin(); it != structure.end(); it++){
        resids.push_back(it->residue()->residue_sequence_number());
	char c = it->residue()->insertion_code();//todo: make sure they are correct; serialize them
      }
      resids.sort();
      resids.unique();
    };

    template <class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    report(const std::string& prefix)
    {
      if(m_run_type == SCORE)
        {
          Base::report(prefix);
          this->print_alignment(prefix + "_alignment.txt");
          this->m_score_ordering_computer.print_plots(prefix);
        }
      else if(m_run_type == RANDOM)
        {
          this->s_number_of_motifs++;
          this->m_motif_index = this->s_number_of_motifs;
        }
      else
        {
          if(this->is_structural_motif()) 
            {
              this->s_number_of_motifs++;
              std::stringstream pymol_filename;
              this->m_motif_index = this->s_number_of_motifs;
              pymol_filename << prefix << "_block_" << this->m_motif_index << "_script";
              if(SBL::Modules::structural_motifs_write_pymol())
                write_pymol_script(pymol_filename.str() + ".py");
              if(SBL::Modules::structural_motifs_write_chimerax())
                write_chimerax_script(pymol_filename.str() + "_chimerax.py");
            }
        }
    };

    template<class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    write_pymol_script(const std::string& filename)
    {
      std::ofstream out;
      SBL::IO::PyMOL_viewer* pymol_viewer;
      std::vector<Atom> full_chain_one, full_chain_two;
      Alignment_type alignment = this->get_alignment_engine()->get_alignment();

      // int last_index, first_index;
      std::stringstream ss1, ss2;
      typename Alignment_type::iterator it = alignment.begin();
      boost::filesystem::path path_one(Self::s_shelf->file_name_one);
      boost::filesystem::path path_two(Self::s_shelf->file_name_two);

      recover_full_chain(this->get_first_structure(), full_chain_one);
      recover_full_chain(this->get_second_structure(), full_chain_two);

      out.open(filename.c_str());
      pymol_viewer = new SBL::IO::PyMOL_viewer(out);
      //pymol_viewer->set_cloning(true);
      *pymol_viewer << "cmd.load(\"" << boost::filesystem::canonical(path_one).string() << "\")\n";
      *pymol_viewer << "cmd.load(\"" << boost::filesystem::canonical(path_two).string() << "\")\n";
      *pymol_viewer << std::make_pair("Particles 1", std::make_pair(full_chain_one.begin(), full_chain_one.end()));
      *pymol_viewer << std::make_pair("Particles 2", std::make_pair(full_chain_two.begin(), full_chain_two.end()));
      *pymol_viewer << "cmd.select(\"sele\" , \"chain " << Self::s_shelf->chain_one << " and " << path_one.stem().string() << " or "
                    << "chain " << Self::s_shelf->chain_two << " and " << path_two.stem().string() << "\")\n"
                    << "cmd.remove(\"!sele\")\n";


      ss1 << (*this->get_first_structure())[it->first].residue()->residue_sequence_number();
      ss2 << (*this->get_second_structure())[it->second].residue()->residue_sequence_number();
      it++;
      for(; it != alignment.end(); it++)
        {
          ss1 << "+" << (*this->get_first_structure())[it->first].residue()->residue_sequence_number();
          ss2 << "+" << (*this->get_second_structure())[it->second].residue()->residue_sequence_number();
        }
      *pymol_viewer << "cmd.remove(\"not (alt ''+A)\")\n";
      *pymol_viewer << "cmd.alter(\"all\", \"alt=''\")\n";
      *pymol_viewer << "cmd.select(\"CA_A\", \"" << path_one.stem().string() << "///" << ss1.str() << "/CA" << "\")\n";
      *pymol_viewer << "cmd.select(\"CA_B\", \"" << path_two.stem().string() << "///" << ss2.str() << "/CA" << "\")\n";
      *pymol_viewer << "cmd.select(\"motif_A\", \"" << path_one.stem().string() << "///" << ss1.str() << "/\")\n";
      *pymol_viewer << "cmd.select(\"motif_B\", \"" << path_two.stem().string() << "///" << ss2.str() << "/\")\n";
      *pymol_viewer << "cmd.pair_fit(\"CA_A\", \"CA_B\")\n";
      *pymol_viewer << "cmd.hide(\"lines\", \"all\")\n";
      *pymol_viewer << "cmd.show(\"cartoon\", \"all\")\n";
      *pymol_viewer << "cmd.color(\"wheat\",\"" << path_one.stem().string() << "\")\n";
      *pymol_viewer << "cmd.color(\"grey\",\"" << path_two.stem().string() << "\")\n";
      *pymol_viewer << "cmd.color(\"ruby\",\"CA_A\")\n";
      *pymol_viewer << "cmd.color(\"skyblue\",\"CA_B\")\n";
      *pymol_viewer << "cmd.show(\"spheres\",\"CA_A\")\n";
      *pymol_viewer << "cmd.show(\"spheres\",\"CA_B\")\n";
      *pymol_viewer << "cmd.set(\"seq_view\", \"on\")\n";
      delete pymol_viewer;
      out.close();
    };


    template<class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    write_chimerax_script(const std::string& filename)
    {
      Alignment_type alignment = this->get_alignment_engine()->get_alignment();
      std::vector<std::pair<int, int> > pairs;
      for(typename Alignment_type::iterator it = alignment.begin(); it != alignment.end(); it++)
        pairs.push_back(std::make_pair((int)(*this->get_first_structure())[it->first].residue()->residue_sequence_number(),
                                       (int)(*this->get_second_structure())[it->second].residue()->residue_sequence_number()));
      std::ostringstream chain_one, chain_two;
      chain_one << Self::s_shelf->chain_one;
      chain_two << Self::s_shelf->chain_two;
      SBL::Modules::write_chimerax_alignment_script(filename,
                                                    boost::filesystem::canonical(Self::s_shelf->file_name_one).string(), chain_one.str(),
                                                    boost::filesystem::canonical(Self::s_shelf->file_name_two).string(), chain_two.str(),
                                                    pairs);
    };

    template<class ModuleTraits, class AlignmentEngine>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits, AlignmentEngine>::
    recover_full_chain(const Structure* particles, std::vector<Atom>& full_chain)
    {
      for(typename Structure::const_iterator it = particles->begin(); it != particles->end(); it++)
        {
          typename Molecular_system::Residue& res =
            const_cast<typename Molecular_system::Residue&>(*(it->residue()));
          typename Molecular_system::Residue::Atoms_iterator a_it;
          for(a_it = res.atoms_begin(); a_it != res.atoms_end(); a_it++)
            {
              Atom a(*a_it);
              full_chain.push_back(a);
            }
        }
    };

    //! \endcond
    
  }//end namespace Modules
}//end namespace SBL


#endif
