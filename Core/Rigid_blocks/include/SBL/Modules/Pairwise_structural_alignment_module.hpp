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

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_
#include <SBL/CSB/Alignment_engine_structures_apurva.hpp>
#endif

#ifndef _SBL_CSB_ALIGNMENT_STRUCTURES_MODULE_HPP_
#include <SBL/Modules/Alignment_structures_module.hpp>
#endif


namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class DDMTriplet> class T_DDM_Comparator;
    template <class ModuleTraits> class T_Pairwise_structural_alignment_module;

    /**
       \addModule{Pairwise_structural_alignment_module, T_Pairwise_structural_alignment_module,
       Module which computes a pairwise structural alignment of two protein structures,

       \details It is designed such that the input can be either a
       collection of 3D spheres representing the particles\, or a
       collection of particles with the type derived from
       \refPackage{ParticleTraits}\, depending on the type of the
       output \eql{\alpha}-complex:
      

       \tparam ModuleTraits Traits class defining the types
       T_Alpha_complex_of_molecular_model_module::Alpha_complex and
       T_Alpha_complex_of_molecular_model_module::Particles_container.
       }
    */


    template <class DDMTriplet>
    class T_DDM_Comparator{
  
      typedef T_DDM_Comparator<DDMTriplet>        Self;

    public:

      bool operator() (const DDMTriplet& lhs, const DDMTriplet& rhs){
        bool res = (lhs.first < rhs.first);
        return res;
      }
  
    };


    template <class ModuleTraits>
    class T_Pairwise_structural_alignment_module : public SBL::Modules::T_Alignment_structures_module<ModuleTraits>
    {

    public:

      //-------------------------------------- Base requirements ---------------------------------//

      typedef ModuleTraits                                               Module_traits;
  
      typedef SBL::Modules::T_Alignment_structures_module<Module_traits> Base;

      typedef T_Pairwise_structural_alignment_module<Module_traits>      Self;

      typedef typename Base::Alignment_engine                            Alignment_engine;
  
      typedef typename Alignment_engine::Distance_difference_matrix      DDM;

      typedef typename Alignment_engine::Aligned_pair                    Aligned_pair;

      typedef typename Alignment_engine::Alignment_type                  Alignment_type;

      typedef typename Base::Sequence_length_type                        Sequence_length_type;

      typedef typename Base::Structure                                   Structure;

      typedef typename Module_traits::Residue_set                        Residue_set;

      typedef typename Module_traits::Alignment_residue                  Alignment_residue;

      typedef typename Module_traits::Atom                               Atom;

      typedef typename Module_traits::Molecular_system                   Molecular_system;
  
      //----------------------------------------- New requirements -------------------------------//

  
      //! \brief A triplet containing the pairing of two particles and its associated score.
      //! \details Each particle of the pairing is referenced by its residue sequence number.
      //! Here both particles belong to the same chain. 
      //! The score is the distance difference associated with these two particles and their
      //! partners in the second protein.
      typedef std::pair<double, Aligned_pair>                            DDM_triplet;

      //! \brief A comparator to compare DDM triplets, used for sorting the DDM triplets.
      typedef T_DDM_Comparator<DDM_triplet>                              DDM_comparator;

      //! \brief An ordering of the particles with respect to their score (distance difference).
      //! \details Note that some particles may have the same score.
      typedef std::vector<DDM_triplet>                                   DDM_triplet_container;

      //! \brief The run type for the module.
      //! \details CALPHA type dictates that the module should run the initial alignment and compute calpha ranks.
      //! LRMSD dictates that the module should only compute the alignment and return the lRMSD (used for the module
      //! collection).
      enum run_type {CALPHA, LRMSD};

      //! \brief A specialized accessor for information on the structure (such as resids or indices)
      // typedef typename Module_traits::Specialized_structure_accessor                            Structure_accessor;

  
      //! \brief The type for a point in 3 dimensions.
      typedef typename ModuleTraits::Point_3                             Point_3;
  
    private:
  
      //! Set this module to run as an initial alignment, or as part of a collection
      run_type                                                           m_run_type;

      //! File names for the structures (for PyMol scripting purposes)
      string                                                             m_file_name_one;
      string                                                             m_file_name_two;

      //! The names of the loaded chains (for PyMol scripting purposes)
      string                                                             m_chain_one;
      string                                                             m_chain_two;

      //! To keep track of the number of motifs identified
      static int                                                         s_number_of_motifs;

      //! Viewer type (pymol, vmd or none)
      static std::string                                                 s_viewer;

      //! The index of the identified motif (only for collection run type)
      int                                                                m_motif_index;
  
      //! Redundancy index 
      unsigned                                                           m_N_r;

      //! The persistence values for the compared blocks
      std::pair<double, double>                                         m_persistence_one;
      std::pair<double, double>                                         m_persistence_two;

      //! lRMSD of the reference alignment.
      double                                                            m_ref_lRMSD;

      double                                                            m_lRMSD;

      double                                                            m_lRMSD_ratio;

      double                                                            m_dRMSD;

      unsigned                                                          m_alignment_size;

      //! The score ordering of a particle collection
      DDM_triplet_container                                             m_score_ordering;

      //! The so called score plot
      std::vector<double>                                               m_score_plot; 

      //! The so called resid difference plots
      std::vector<double>                                               m_resid_difference_plot_one;
      std::vector<double>                                               m_resid_difference_plot_two;

      //! The so called C alpha distance plots
      std::vector<double>                                               m_C_alpha_distance_plot_one;
      std::vector<double>                                               m_C_alpha_distance_plot_two;

      //! A map of each residue towards a given secondary structure (if it belongs to such a structure).
      std::vector<double>                                               m_sse_plot;


      //! The number of connected components in the current motif for each chain
      unsigned                                                          m_num_cc_one;
      unsigned                                                          m_num_cc_two;


      //! The aligned residues for the output
      Structure*                                                        m_aligned_residues_1;
      Structure*                                                        m_aligned_residues_2;

      //! The maximum accepted lRMSD threhsold
      static double                                                     s_lRMSD_threshold;

      //! The minimum size of a motif
      static unsigned                                                   s_size_threshold;

 
    public:
  
      inline T_Pairwise_structural_alignment_module(void);
  
      inline T_Pairwise_structural_alignment_module(const Self& other);
  
      //! @}
      //! \name Mandatory Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);
  
      // //! \copydoc SBL::Modules::Module_base::is_runnable
      // inline bool is_runnable(void)const;
  
      // //! \copydoc SBL::Modules::Module_base::statistics
      // inline void statistics(std::ostream& out);
  
      // //! \copydoc SBL::Modules::Module_base::clone
      // inline Self* clone(void)const;
  
      // //! \copydoc SBL::Modules::Module_base::get_name
      // inline std::string get_name(void)const;
  
      //! @}
      //! \name Optional Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::get_options(void)const
      inline const boost::program_options::options_description* get_options(void)const;
  
      //! \copydoc SBL::Modules::Module_base::get_options(void)
      inline boost::program_options::options_description*& get_options(void);

  
      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() const;
  
      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;
  
      // //! \copydoc SBL::Modules::Module_base::get_output_prefix
      // inline std::string get_output_prefix(void)const;
  
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);
  
      //! @}
      //! \name Printers
      //! @{

      //! Print the plot provided as argument in a file called "filename" 
      inline void print_plot_in_file(const std::string& filename, std::vector<double> plot);

      //! Print the alignment (as a pairing of residue sequence numbers)
      inline void print_alignment(const std::string& filename);

      //! Write a PyMol script
      inline void write_pymol_script(const std::string& filename);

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

      //! Return the first motif as a residue set (as defined in the traits class). 
      // Necessary to build the Hasse diagram
      inline Residue_set get_first_chain_motif_as_residue_set(void);

      //! Return the second motif as a residue set (as defined in the traits class).
      // Necessary to build the Hasse diagram
      inline Residue_set get_second_chain_motif_as_residue_set(void);

      inline double get_lrmsd_ratio(void){return this->m_lRMSD_ratio; };

      inline bool is_structural_motif(void) const {return Self::get_size() > Self::s_size_threshold && Self::m_lRMSD_ratio < Self::s_lRMSD_threshold; };

      static inline unsigned get_size_threshold(void) {return Self::s_size_threshold; };

      //! @}
      //! \name Modifiers
      //! @{


      //! Set the persistence values for the blocks
      void set_persistence_one(std::pair<double, double> persistence){ this->m_persistence_one = persistence; };
  
      void set_persistence_two(std::pair<double, double> persistence){ this->m_persistence_two = persistence; };
  

      //! Set the reference lRMSD (used to determine if a motif is interesting)
      inline void set_reference_lrmsd(double lrmsd){ this->m_ref_lRMSD = lrmsd; };

      //! Set the pdb file name of the first structure
      // Used to reference the structure in the PyMol script
      inline void set_file_name_one(string file_name){ this->m_file_name_one = file_name; };

      //! Set the pdb file name of the second structure
      // Used to reference the structure in the PyMol script  
      inline void set_file_name_two(string file_name){ this->m_file_name_two = file_name; };

      //! Set the loaded chain of the first structure
      // Used in the PyMol script
      inline void set_chain_one(string chain){ this->m_chain_one = chain; };

      //! Set the loaded chain of the second structure
      // Used in the PyMol script  
      inline void set_chain_two(string chain){ this->m_chain_two = chain; };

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
      inline void run_for_calpha_ranks();

      //! Second run type: computes the lRMSD and examines the lRMSD / ref_lRMSD ratio
      // to determine if the found motif is considered interesting
      inline void run_for_lrmsd();
  
      //! For each atom, computes its Calpha rank.
      inline void compute_Calpha_atom_ranks();

      //! Sub-routine of the previous function
      inline void process_residue_pair(int i, int j, double score, unsigned calpha_rank,
                                       const std::map<unsigned, unsigned>& res_id_map_one,
                                       const std::map<unsigned, unsigned>& res_id_map_two,
                                       const std::set<int>& processed_atoms,
                                       bool& increment_calpha);

  
      //! XRT: WHICH PLOTS SHOULD WE KEEP?!?
      //! Builds a score ordering of the atoms based on the Distance Difference Matrix
      inline void build_score_ordering();

      inline void output_conformations();

      //! Builds all the plots
      inline void build_plots();

      //! Builds the so called score plot
      inline void build_score_plot();

      //! Builds the resid difference plot
      inline void build_resid_difference_plot();

      //! Builds the C alpha distance plot
      inline void build_Calpha_distance_plot();
 
      static inline bool compare_with_calpha_rank(Alignment_residue r_one, Alignment_residue r_two);
  
      static inline bool compare_with_resid(Alignment_residue r_one, Alignment_residue r_two);

      static inline bool compare_with_score(Alignment_residue r_one, Alignment_residue r_two);

  
      //XRT: AWAITING REDESIGN
      //! Builds a plot mapping each atom to a given SSE if it belongs to such a structure.
      // void build_sse_info_plot();

      //XRT: REDESIGN USING THE STRUCTURE ACCESSOR
      // std::pair<bool, SSE_type> check_sse_correspondance(int i, int j, const Structure* structure);

      //XRT: THIS IS IN STANDBY
      //! Computes the number of connected components in a given chain
      inline unsigned compute_number_of_cc(const Structure& particles);

      //! Creates a list of all the domains which particles belong to
      inline void create_domains_list(std::list<string>& domains, const Structure& particles);

      // XRT: New design, this is probably DEPRECATED
      // void build_resid_to_index_map(const Structure* structure,
      // 				std::map<unsigned, unsigned>& resid_to_index_map);

      inline void update_aligned_structure_1();

      inline void update_aligned_structure_2();

  
      //! Creates a CGAL Point_3 from a particle
      inline Point_3 make_point_3_from_particle(const Alignment_residue& r);

  
      inline void recover_full_chain(const Structure* particles, std::vector<Atom>& full_chain);
  
  
    };//end class T_Pairwise_structural_alignment_module

    //Implementation



    //-------------------------------- Static initializations ----------------------------------//

    template <class ModuleTraits>
    string T_Pairwise_structural_alignment_module<ModuleTraits>::s_viewer = "pymol";

    template <class ModuleTraits>
    int T_Pairwise_structural_alignment_module<ModuleTraits>::s_number_of_motifs = 0;

    template <class ModuleTraits>
    unsigned T_Pairwise_structural_alignment_module<ModuleTraits>::s_size_threshold = 10;

    template <class ModuleTraits>
    double T_Pairwise_structural_alignment_module<ModuleTraits>::s_lRMSD_threshold = 0.8;

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    T_Pairwise_structural_alignment_module(void)
      : Base()
    {
      m_aligned_residues_1 = new Structure();
      m_aligned_residues_2 = new Structure();
    }

    template <class ModuleTraits>
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    T_Pairwise_structural_alignment_module(const Self& other)
      : Base(other)
    {
      m_aligned_residues_1 = new Structure();
      m_aligned_residues_2 = new Structure();

    }

    template <class ModuleTraits>
    const boost::program_options::options_description*
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    get_options(void)const
    {
      return Base::get_options();
    };

    template <class ModuleTraits>
    boost::program_options::options_description*&
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    get_options(void)
    {
      return Base::get_options();
    };
    
    template <class ModuleTraits>
    boost::program_options::options_description
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Pairwise structural alignment");
      options.add_options()
        ("motif-size",
         boost::program_options::value<unsigned>(&this->s_size_threshold)->default_value(10),
         "The minimum size of a motif"
         )
        ("lrmsd-threshold",
         boost::program_options::value<double>(&this->s_lRMSD_threshold)->default_value(0.8),
         "The maximum accepted lRMSD threshold for a motif.");
      
      return options;
    };
    
    template <class ModuleTraits>
    bool
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    };


    template <class ModuleTraits>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {

      if (m_run_type == CALPHA)
        run_for_calpha_ranks();
      else
        run_for_lrmsd();

      // this->get_alignment_engine().align();
   
    }

    template <class ModuleTraits>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    run_for_calpha_ranks()
    {

      // Make sure the residues are in the correct order
      std::sort(this->get_first_structure()->begin(), this->get_first_structure()->end(), compare_with_resid);
      std::sort(this->get_second_structure()->begin(), this->get_second_structure()->end(), compare_with_resid);
  
  
      if(this->get_alignment_engine() != NULL)
        delete this->get_alignment_engine();
      this->get_alignment_engine() = new Alignment_engine(*this->get_first_structure(), *this->get_second_structure(), this->get_aligner_algorithm());
  
      //Align the structures
      this->get_alignment_engine()->align();

      this->m_alignment_size = this->get_alignment().size(); 
  
      //Record the statistics
      this->m_lRMSD = this->get_alignment_engine()->get_lRMSD();
      this->m_dRMSD = this->get_alignment_engine()->get_dRMSD();

      //Build the score ordering
      build_score_ordering();
  
      //Compute the so called calpha atom ranks
      this->compute_Calpha_atom_ranks();

      //Update the aligned residues
      this->update_aligned_structure_1();
      this->update_aligned_structure_2();

      this->print_alignment("alignment.txt");
  
      //Don't forget to sort the containers:
      std::sort(m_aligned_residues_1->begin(), m_aligned_residues_1->end(), compare_with_calpha_rank);
      std::sort(m_aligned_residues_2->begin(), m_aligned_residues_2->end(), compare_with_calpha_rank);
  
      //Build the plots for output statistics
      this->build_plots();

    };
  
    template <class ModuleTraits>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    run_for_lrmsd()
    {
      // Make sure the residues are in the correct order
      std::sort(this->get_first_structure()->begin(), this->get_first_structure()->end(), compare_with_resid);
      std::sort(this->get_second_structure()->begin(), this->get_second_structure()->end(), compare_with_resid);
  
      if(this->get_alignment_engine() != NULL)
        delete this->get_alignment_engine();  
      this->get_alignment_engine() = new Alignment_engine(*this->get_first_structure(), *this->get_second_structure(), this->get_aligner_algorithm());
  
      this->get_alignment_engine()->align();

      //Update the aligned residues
      this->update_aligned_structure_1();
      this->update_aligned_structure_2();
      
      //Record the statistics
      this->m_alignment_size = this->get_alignment().size(); 
      this->m_lRMSD = this->get_alignment_engine()->get_lRMSD();
      this->m_dRMSD = this->get_alignment_engine()->get_dRMSD();
      this->m_lRMSD_ratio = this->m_lRMSD / this->m_ref_lRMSD; 
    };
    
    //   //DEBUG
    template <class ModuleTraits>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    output_conformations(){
      std::ofstream out("Conformations.txt");
      Alignment_type alignment = this->get_alignment_engine()->get_alignment();
      unsigned dimension = 3 * alignment.size();
      out << dimension << " ";
      for(typename Structure::iterator it = this->m_aligned_residues_1->begin(); it != this->m_aligned_residues_1->end(); it++)
        out << it->x() << " "
            << it->y() << " "
            << it->z() << " ";
      out << std::endl;
      out << dimension << " ";
      for(typename Structure::iterator it = this->m_aligned_residues_2->begin(); it != this->m_aligned_residues_2->end(); it++)
        out << it->x() << " "
            << it->y() << " "
            << it->z() << " ";
      out << std::endl;
      out.close();
    };
  

    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    print_alignment(const std::string& filename)
    {
      std::ofstream a_out(filename.c_str());
      Alignment_type alignment = this->get_alignment_engine()->get_alignment();
      typename Alignment_type::iterator it;
      for(it = alignment.begin(); it != alignment.end(); it++)
        a_out <<  (*this->get_first_structure())[it->first].residue()->residue_sequence_number() << "\t" <<  (*this->get_second_structure())[it->second].residue()->residue_sequence_number() << endl;
      a_out.close();
    };

    //ENDDEBUG



    template <class ModuleTraits>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    compute_Calpha_atom_ranks(){


      Alignment_type alignment = this->get_alignment();
      assert(this->m_score_ordering.size() != 0);
  
      std::set<int> processed_atoms;
      //to keep track of the particles after the alignment
      std::map<unsigned, unsigned> res_id_map_one, res_id_map_two;
      int calpha_rank = 1;
      bool increment_calpha;
  
      for(unsigned index = 0; index < this->m_score_ordering.size(); index ++){
        //All atoms have been processed
        if(processed_atoms.size() == alignment.size()) {break; this->m_N_r = index; } 

        int i = this->m_score_ordering[index].second.first;
        int j = this->m_score_ordering[index].second.second;
        double score = this->m_score_ordering[index].first;
    
        assert(i != j);
        increment_calpha = false;

        //Update residue calpha ranks
        process_residue_pair(i, j, score, calpha_rank,
                             res_id_map_one, res_id_map_two,
                             processed_atoms, increment_calpha);
    
        if(increment_calpha)
          calpha_rank++;

        processed_atoms.insert(i);
        processed_atoms.insert(j);
    
      }
 
    };

    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    process_residue_pair(int i,
                         int j,
                         double score,
                         unsigned calpha_rank,
                         const std::map<unsigned, unsigned>& res_id_map_one,
                         const std::map<unsigned, unsigned>& res_id_map_two,
                         const std::set<int>& processed_atoms,
                         bool& increment_calpha)
    {
      //Note that the indices in alignment correspond to the indices in the STRUCTURE!!!
      const Alignment_type& alignment = this->get_alignment();
  
      if(processed_atoms.find(i) == processed_atoms.end()) { 
        (*this->get_first_structure())[alignment[i].first].set_rank(calpha_rank); 
        (*this->get_first_structure())[alignment[i].first].set_score(score); 
        (*this->get_second_structure())[alignment[i].second].set_rank(calpha_rank); 
        (*this->get_second_structure())[alignment[i].second].set_score(score);
        increment_calpha = true;
      }
  
      if(processed_atoms.find(j) == processed_atoms.end()) { 
        (*this->get_first_structure())[alignment[j].first].set_rank(calpha_rank); 
        (*this->get_first_structure())[alignment[j].first].set_score(score); 
        (*this->get_second_structure())[alignment[j].second].set_rank(calpha_rank); 
        (*this->get_second_structure())[alignment[j].second].set_score(score);
        increment_calpha = true;
      }
  
    };


    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    build_score_ordering()
    {
      //XRT: Dont forget to change this later difference_distance -> distance_difference
      const DDM& ddm = this->get_alignment_engine()->get_difference_distance_matrix();
  
      DDM_comparator comparator;
  
      for(unsigned i = 0; i < m_alignment_size; i++){
        for(unsigned j = i+1 ; j < m_alignment_size; j++){
          DDM_triplet t = std::make_pair(ddm[i][j], std::make_pair(i, j));
          this->m_score_ordering.push_back(t);
        }
      }
      std::sort (this->m_score_ordering.begin(), this->m_score_ordering.end(), comparator);
    };


    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    update_aligned_structure_1()
    {
      const Alignment_type& alignment = this->get_alignment();
      this->m_aligned_residues_1->clear();

      for(unsigned i = 0; i < alignment.size(); i++)
        this->m_aligned_residues_1->push_back((*this->get_first_structure())[alignment[i].first]);
    };

    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    update_aligned_structure_2()
    {
      const Alignment_type& alignment = this->get_alignment();
      this->m_aligned_residues_2->clear();
 
      for(unsigned i = 0; i < alignment.size(); i++)
        this->m_aligned_residues_2->push_back((*this->get_second_structure())[alignment[i].second]);
     
    };


    template<class ModuleTraits>
    typename T_Pairwise_structural_alignment_module<ModuleTraits>::Residue_set 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    get_first_chain_motif_as_residue_set()
    {
      std::set<unsigned> residues;
      Alignment_type alignment = this->get_alignment();
  
      typename Alignment_type::iterator it = alignment.begin();
      for(; it != alignment.end(); it++)
        residues.insert(it->first);
      Residue_set result(this->m_motif_index, residues);
      return result;
    };

    template<class ModuleTraits>
    typename T_Pairwise_structural_alignment_module<ModuleTraits>::Residue_set 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    get_second_chain_motif_as_residue_set()
    {
      std::set<unsigned> residues;
      Alignment_type alignment = this->get_alignment();

      typename Alignment_type::iterator it = alignment.begin();
      for(; it != alignment.end(); it++)
        residues.insert(it->second);
      Residue_set result(this->m_motif_index, residues);
      return result;
    };
  
    template <class ModuleTraits>
    bool 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    compare_with_calpha_rank(Alignment_residue r_one, Alignment_residue r_two)
    {
      return r_one.get_calpha_rank() < r_two.get_calpha_rank();
    };
  
    template <class ModuleTraits>
    bool 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    compare_with_resid(Alignment_residue r_one, Alignment_residue r_two)
    {
      return r_one.residue()->residue_sequence_number() < r_two.residue()->residue_sequence_number();
    };


    // template <class ModuleTraits>
    // bool 
    // T_Pairwise_structural_alignment_module<ModuleTraits>::
    // compare_with_score(Alignment_residue r_one, Alignment_residue r_two)
    // {
    //   return r_one->get_score() < r_two->get_score();
    // };


    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    build_plots()
    {
      build_score_plot();
      build_Calpha_distance_plot();
      build_resid_difference_plot();
      // build_sse_info_plot();
    };


    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    build_score_plot(){

      assert(m_score_ordering.size() != 0);
      std::set<int> processed_atoms;

      unsigned index = 0;
      for(; index < m_score_ordering.size(); index ++){

        //All atoms have been processed
        if(processed_atoms.size() == m_alignment_size ) break; 

        double score = m_score_ordering[index].first;
        int i = m_score_ordering[index].second.first;
        int j = m_score_ordering[index].second.second;
        assert(i != j);

        if(processed_atoms.find(i) == processed_atoms.end()) 
          m_score_plot.push_back(score);
        if(processed_atoms.find(j) == processed_atoms.end()) 
          m_score_plot.push_back(score);
    
        processed_atoms.insert(i);
        processed_atoms.insert(j);
    
      }
  
    };


    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    build_Calpha_distance_plot()
    {
      //This function assumes that the particles in the container are in the same order as the alignment!!!
      double distance1;
      double distance2;
      std::set<int> processed_atoms;
      unsigned index = 0;
      Alignment_type alignment = this->get_alignment();
  
      for(; index < m_score_ordering.size(); index ++){
        //All atoms have been processed
        if(processed_atoms.size() == m_alignment_size) break; 

        int i = m_score_ordering[index].second.first;
        int j = m_score_ordering[index].second.second;
        assert(i != j);

        int i_one = alignment[i].first;
        int j_one = alignment[j].first;
        int i_two = alignment[i].second;
        int j_two = alignment[j].second;

        //compute and store the distances if necessary
        if(processed_atoms.find(i) == processed_atoms.end() || processed_atoms.find(j) == processed_atoms.end()){
          distance1 = sqrt( CGAL::squared_distance(make_point_3_from_particle((*this->get_first_structure())[i_one]), make_point_3_from_particle((*this->get_first_structure())[j_one])) );
          distance2 = sqrt( CGAL::squared_distance(make_point_3_from_particle((*this->get_second_structure())[i_two]), make_point_3_from_particle((*this->get_second_structure())[j_two])) );
          m_C_alpha_distance_plot_one.push_back(distance1);
          m_C_alpha_distance_plot_two.push_back(distance2);
        }
    
        processed_atoms.insert(i);
        processed_atoms.insert(j);
      }
    };



    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    build_resid_difference_plot()
    {

      //This function assumes that the particles in the container are in the same order as the alignment!!!

      double distance1;
      double distance2;
      std::set<int> processed_atoms;
      unsigned index = 0;
      Alignment_type alignment = this->get_alignment();

      for(; index < m_score_ordering.size(); index ++){
        //All atoms have been processed
        if(processed_atoms.size() == m_alignment_size) break; 

        int i = m_score_ordering[index].second.first;
        int j = m_score_ordering[index].second.second;
        assert(i != j);

        int i_one = alignment[i].first;
        int j_one = alignment[j].first;
        int i_two = alignment[i].second;
        int j_two = alignment[j].second;

        distance1 = j_one - i_one;
        distance2 = j_two - i_two;

        if(processed_atoms.find(i) == processed_atoms.end() || processed_atoms.find(j) == processed_atoms.end())
          {
            m_resid_difference_plot_one.push_back(distance1);
            m_resid_difference_plot_two.push_back(distance2);
          }

        processed_atoms.insert(i);
        processed_atoms.insert(j);
      }

  
    };

    template<class ModuleTraits>
    template <class Archive>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      std::list<string> domains_one, domains_two;
      create_domains_list(domains_one, *this->get_first_structure());
      create_domains_list(domains_two, *this->get_second_structure());
  
      ar & boost::serialization::make_nvp("motif_index", this->m_motif_index);
      ar & boost::serialization::make_nvp("first_motif_persistence", this->m_persistence_one);
      ar & boost::serialization::make_nvp("first_motif_atoms", this->m_aligned_residues_1);
      ar & boost::serialization::make_nvp("first_motif_domains", domains_one);
      //ar & boost::serialization::make_nvp("first_motif_number_cc", m_num_cc_one);
      ar & boost::serialization::make_nvp("second_motif_persistence", this->m_persistence_two);
      ar & boost::serialization::make_nvp("second_motif_atoms", this->m_aligned_residues_2);
      ar & boost::serialization::make_nvp("second_motif_domains", domains_two);
      //ar & boost::serialization::make_nvp("second_motif_number_cc", m_num_cc_two);
      ar & boost::serialization::make_nvp("alignment_size", this->m_alignment_size);
      ar & boost::serialization::make_nvp("lrmsd", this->m_lRMSD);
      ar & boost::serialization::make_nvp("drmsd", this->m_dRMSD);
    };



    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    create_domains_list(std::list<string>& domains, const Structure& structure)
    {
      for(typename Structure::const_iterator it = structure.begin(); it != structure.end(); it++){
        domains.push_back(it->residue()->atoms_begin()->get_annotations().domain);
      }
      domains.sort();
      domains.unique();
  
    };


    template<class ModuleTraits>
    typename T_Pairwise_structural_alignment_module<ModuleTraits>::Point_3 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    make_point_3_from_particle(const Alignment_residue& r)
    {
      return Point_3(r.x(), r.y(), r.z());
    };


    template <class ModuleTraits>
    void
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      if(m_run_type == CALPHA)
        {
          // Base::report(prefix);
          // print_plot_in_file(prefix + "_score.txt", m_score_plot);
          // print_plot_in_file(prefix + "_CA_distance_one.txt", m_C_alpha_distance_plot_one);
          // print_plot_in_file(prefix + "_CA_distance_two.txt", m_C_alpha_distance_plot_two);
          // print_plot_in_file(prefix + "_resid_diff_one.txt", m_resid_difference_plot_one);
          // print_plot_in_file(prefix + "_resid_diff_two.txt", m_resid_difference_plot_two);
          // print_plot_in_file(prefix + "_sse_info.txt", m_sse_plot);
          // if(s_align_filename.compare("NA") == 0)
          //   print_alignment(prefix + "_alignment.txt");
        }
      else
        {
          if(this->is_structural_motif()) 
            {
              this->s_number_of_motifs++;
              std::stringstream pymol_filename;
              this->m_motif_index = this->s_number_of_motifs;
              pymol_filename << prefix << "_block_" << this->m_motif_index << "_script.py";
              write_pymol_script(pymol_filename.str());
            }   
        }
    };

    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
    write_pymol_script(const std::string& filename)
    {
      std::ofstream out;
      SBL::IO::PyMOL_viewer* pymol_viewer;
      std::vector<Atom> full_chain_one, full_chain_two;
      Alignment_type alignment = this->get_alignment_engine()->get_alignment();
  
      // int last_index, first_index;
      std::stringstream ss1, ss2;
      typename Alignment_type::iterator it = alignment.begin();
      boost::filesystem::path path_one(m_file_name_one);
      boost::filesystem::path path_two(m_file_name_two);

      recover_full_chain(this->get_first_structure(), full_chain_one);
      recover_full_chain(this->get_second_structure(), full_chain_two);

      out.open(filename.c_str());
      pymol_viewer = new SBL::IO::PyMOL_viewer(out);
      //pymol_viewer->set_cloning(true);
      *pymol_viewer << std::make_pair("Particles 1", std::make_pair(full_chain_one.begin(), full_chain_one.end()));
      *pymol_viewer << std::make_pair("Particles 2", std::make_pair(full_chain_two.begin(), full_chain_two.end()));
      *pymol_viewer << "cmd.select(\"sele\" , \"chain " << m_chain_one << " and " << path_one.stem().string() << " or " 
                    << "chain " << m_chain_two << " and " << path_two.stem().string() << "\")\n"  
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
      *pymol_viewer << "cmd.select(\"alignment_atoms_A\", \"" << path_one.stem().string() << "///" << ss1.str() << "/CA" << "\")\n";
      *pymol_viewer << "cmd.select(\"alignment_atoms_B\", \"" << path_two.stem().string() << "///" << ss2.str() << "/CA" << "\")\n";
      *pymol_viewer << "cmd.select(\"motif_A\", \"" << path_one.stem().string() << "///" << ss1.str() << "/\")\n";
      *pymol_viewer << "cmd.select(\"motif_B\", \"" << path_two.stem().string() << "///" << ss2.str() << "/\")\n";
      *pymol_viewer << "cmd.pair_fit(\"alignment_atoms_A\", \"alignment_atoms_B\")\n";
      *pymol_viewer << "cmd.hide(\"lines\", \"all\")\n";
      *pymol_viewer << "cmd.show(\"cartoon\", \"all\")\n";
      *pymol_viewer << "cmd.color(\"wheat\",\"" << path_one.stem().string() << "\")\n";
      *pymol_viewer << "cmd.color(\"grey\",\"" << path_two.stem().string() << "\")\n";
      *pymol_viewer << "cmd.color(\"ruby\",\"alignment_atoms_A\")\n";
      *pymol_viewer << "cmd.color(\"skyblue\",\"alignment_atoms_B\")\n";
      *pymol_viewer << "cmd.show(\"spheres\",\"alignment_atoms_A\")\n";
      *pymol_viewer << "cmd.show(\"spheres\",\"alignment_atoms_B\")\n";
      *pymol_viewer << "cmd.set(\"seq_view\", \"on\")\n";
      delete pymol_viewer;
      out.close();
    };


    template<class ModuleTraits>
    void 
    T_Pairwise_structural_alignment_module<ModuleTraits>::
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




    //------------------------------- DEPRECATED FUNCTIONS ------------------------------------//

    // template <class ModuleTraits>
    // void
    // T_Pairwise_structural_alignment_module<ModuleTraits>::
    // build_resid_to_index_map(const Structure* structure,
    // 			      std::map<unsigned, unsigned>& resid_to_index_map)
    // {
    //   Structure_accessor access(structure);
    //   for(unsigned i = 0; i < structure->size(); i++)
    //     resid_to_index_map[access.index(i)] = i;
    // };




    //! \endcond



  }//end namespace Modules
}//end namespace SBL


#endif
