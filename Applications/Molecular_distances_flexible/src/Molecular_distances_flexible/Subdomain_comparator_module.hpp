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
//                 Romain Tetley <romain.tetley@inria.fr>
//
//
#ifndef _SUBDOMAIN_COMPARATOR_MODULE_HPP_
#define _SUBDOMAIN_COMPARATOR_MODULE_HPP_


/**
   \file Subdomain_comparator_module.hpp

   \brief Module for comparing protein sub-domains given in a spec file. 

   \author Frederic Cazals and Romain Tetley

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/timer/progress_display.hpp>
#endif

#include <iomanip>
#include <unordered_map>
#include <boost/iterator/indirect_iterator.hpp>

namespace SBL
{
  namespace Modules
  {

    template <class ModuleTraits>
    class T_Subdomain_comparator_module : public SBL::Modules::Module_base
    {

    public:

      typedef T_Subdomain_comparator_module<ModuleTraits>                                Self;

      typedef SBL::Modules::Module_base                                                  Base;

      //! The molecular distance used to compare the structures
      typedef typename ModuleTraits::Molecular_distance                                  Molecular_distance;

      //! The labels to load the SSEs we wish to compare
      typedef typename ModuleTraits::Label_traits                                        Label_traits;

      //! A protein representation
      typedef typename ModuleTraits::Protein_representation                              Protein_representation;

      //! The structures aren't always the same: they require a molecular aligner to compute an alignment
      typedef typename ModuleTraits::Alignment_engine                                    Molecular_aligner;

      //! Representation of a residue in the input representation.
      typedef typename ModuleTraits::Residue                                             Residue;
      
      //! The structure in which sub domains will be stored (to perform an alignment and compute distances)
      typedef typename ModuleTraits::Structure                                           Structure;

      //! Builder of the structure, particularly important when used with Kpax that requires the built of cannonized segments.
      typedef typename ModuleTraits::Structure_builder                                   Structure_builder;

      //! An alignment residue (used for the particle aligner and as our primitive residue type)
      typedef typename Structure::value_type                                             Alignment_residue;

      //! A label classifier, to determine the sub domain a particular atom belongs to
      typedef typename Label_traits::Primitive_label_classifier                          Label_classifier;

      //! The label defining a sub domain
      typedef typename Label_traits::Label                                               Label;

      //! A Conformation (used for computing the molecular distance)
      typedef typename Molecular_distance::Point                                         Conformation;

      //! The alignment type (usually just a vector of pairings)
      typedef typename Molecular_aligner::Alignment_type                                 Alignment_type;

      //! A multimap which associates to a sub domain label all the residues it contains
      typedef std::map<std::string, Structure>                                                     Subdomains_map;

      //! A multimap which associates to a sub domain label all the residues it contains
      typedef std::map<char, Subdomains_map>                                             Chain_map;

      //! An enum to keep track of which run type the module is on
      enum Run_type {ONEPNC, TWOPONEC, TWOPNC, NPONEC, NPNC};

    private:
      //! \name Attributes
      //! @{
      //! The loaded partners (which we will compare) 
      std::vector<const Protein_representation*> m_proteins;

      //! The maps containing all the subdomains for a given partner
      std::vector<Chain_map>                     m_protein_maps;

      //! The weighted lRMSD value for each pair of chains and structures
      std::vector<double>                        m_chain_scores;

      //! The number of a.a. involved in each weighted lRMSD calculation
      std::vector<double>                        m_chain_sizes;

      //! The lRMSD value for each pair of chains, structures and for each label
      std::vector<double>                        m_label_scores;

      //! The size of alignment for each individual lRMSD
      std::vector<double>                        m_label_sizes;

      //! A map to get the score from a unique identifier associated to each comparison (build dynamically)
      std::map<std::string, unsigned>                      m_score_index_map;

      //! The loaded labels
      std::set<std::string>                                m_loaded_labels;

      //! The label classifier (described above)
      Label_classifier                           m_label_classifier;

      //! The molecular aligner (described above)
      Molecular_aligner*                         m_aligner;

      //! The molecular distance computer
      Molecular_distance                         m_distance_computer;

      //! The run type of the module
      Run_type                                   m_run_type;

      //! The mapping for chains accross proteins (all chains are stored in correct order)
      std::map<std::string, std::vector<char> >            m_chain_mapping;

      //! Used to keep track of the index of chain scores in the chain score vector
      static unsigned                            s_num_chain_scores;

      //! Used to keep track of the index of label scores in the label score vector
      static unsigned                            s_num_label_scores;

      //! The filename to read the mapping between chains when there are more than 1 protein and 1 chain
      static std::string                         s_chain_matching_filename;

      //! A bool switch to decide wether to report the label matrix
      static bool                                s_report_labels;

      //! A bool switch to decide wether to report the label matrix
      static bool                                s_report_scripts;

      //! The atom mode, will be casted to the Atom_mode enum, for comparisons, only for conformations!! (0 CA, 1 BACKBONE, 2 HEAVY, 3 ALL)
      static unsigned                            s_atom_mode;

      //! If we are in the case of homologous proteins, we must fire a warning if the atom mode is not set to CA
      static bool                                s_homologous_proteins; 

    public:


      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Subdomain_comparator_module(void);

      inline T_Subdomain_comparator_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{

    public:

      std::vector<const Protein_representation*>& get_proteins() {return this->m_proteins;};

      inline void initialize_proteins(const Label_classifier& classifier);

      static inline void set_conformations_flag(void) {Self::s_homologous_proteins = false; };

      //! @}
      //! \name Mandatory Requirements
      //! @{

        public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void) const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      //! \copydoc SBL::Modules::Module_base::get_options
      inline const boost::program_options::options_description* get_options(void) const;

      //! \copydoc SBL::Modules::Module_base::get_options
      inline boost::program_options::options_description*& get_options(void);

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Internal functions
      //! @{


    private:

      //! Compare all chains from a unique protein
      inline void compare_chains_from_one_protein(unsigned verbose, std::ostream& log);

      //! Compare one partner to another (only compares the same labels)
      inline void one_to_one_comparison(unsigned i, unsigned j, unsigned verbose, std::ostream& log);

      //! Compare all chains in the loaded chain mapping
      inline void one_to_one_comparison_with_mapping(unsigned i, unsigned j, unsigned verbose, std::ostream& log); 

      //! Compare all chains to all chains
      inline void one_to_one_comparison_all_chains(unsigned i, unsigned j, unsigned verbose, std::ostream& log); 

      inline void set_run_type(bool more_than_one_chain);

      inline void read_chain_mapping();

      inline std::string get_chain_comparison_signature(unsigned i, unsigned j, char chain_1, char chain_2)const;

      inline std::string get_label_comparison_signature(std::string label, unsigned i, unsigned j, char chain_1, char chain_2)const;

      //! Copies the coordinates of a structure (given by in iterator range) in the output iterator
      template <class InputIterator, class OutputIterator>
      inline OutputIterator copy_coordinates(InputIterator begin, 
                                             InputIterator end, 
                                             OutputIterator out);

      //! Copies the residues of the structure (given by an iterator range) in the output iterator 
      template <class InputIterator, class OutputIterator>
      inline OutputIterator copy_structure(InputIterator begin, 
                                           InputIterator end, 
                                           OutputIterator out);

      //! Get the structure corresponding to the given label
      inline void get_corresponding_structure(const std::string& label,
                                              const Subdomains_map& structures,
                                              Structure& structure);

      //! Compares the structures passed as parameters (if they are of the same size)
      inline std::pair<unsigned, double> compare_structures(const Structure& struct_one, const Structure& struct_two, unsigned verbose, std::ostream& log);

      //! Aligns the structures and then compares them
      inline std::pair<unsigned, double> align_and_compare_structures(const Structure& struct_one, const Structure& struct_two, unsigned verbose, std::ostream& log);

      //! Records the computed distance in the file (as referenced in m_label_filenames)
      inline void record_distance_in_file(double distance, std::string label, unsigned index, std::string partner_name);

      inline void create_all_to_all_subdomains_map(Subdomains_map& new_map);

      inline void add_partner_labels(unsigned partner_index, Subdomains_map& new_map);

      inline void all_to_all_structures_comparison();

      inline void write_all_pymol_scripts();

      inline void write_pymol_script(unsigned i);

      inline std::string get_label_ranges(const Structure& label);

      inline void add_to_distance_map(std::string label, double distance);

      inline void report_label_scores(std::ofstream& out)const;

      inline void report_weighted_lrmsd(std::ofstream& out)const;

      inline void report_label_matrices(const std::string& prefix)const;

      inline void report_weighted_lrmsd_for_n_chains(std::ofstream& out)const;

      inline void report_weighted_lrmsd_for_n_proteins(std::ofstream& out)const;

      inline void report_weighted_lrmsd_for_all_chains_with_mapping(const std::string& prefix)const;

      inline void report_weighted_lrmsd_for_all_chains(const std::string& prefix)const;

    };

//Implementation

    template <class ModuleTraits>
    unsigned
    T_Subdomain_comparator_module<ModuleTraits>::s_num_chain_scores = 0;

    template <class ModuleTraits>
    unsigned
    T_Subdomain_comparator_module<ModuleTraits>::s_num_label_scores = 0;

    template <class ModuleTraits>
    std::string
    T_Subdomain_comparator_module<ModuleTraits>::s_chain_matching_filename = "ALL";

    template <class ModuleTraits>
    bool
    T_Subdomain_comparator_module<ModuleTraits>::s_report_labels = false;

    template <class ModuleTraits>
    bool
    T_Subdomain_comparator_module<ModuleTraits>::s_report_scripts = false;

    template <class ModuleTraits>
    unsigned
    T_Subdomain_comparator_module<ModuleTraits>::s_atom_mode = 0;

    template <class ModuleTraits>
    bool
    T_Subdomain_comparator_module<ModuleTraits>::s_homologous_proteins = true;

    template <class ModuleTraits>
    T_Subdomain_comparator_module<ModuleTraits>:: 
    T_Subdomain_comparator_module(void)
      : Base(),
        m_aligner(NULL),
        m_distance_computer()
    {
    };

    template <class ModuleTraits>
    T_Subdomain_comparator_module<ModuleTraits>:: 
    T_Subdomain_comparator_module(const Self& other)
      : Base(),
        m_aligner(NULL),
        m_distance_computer()
    {
    };
    
    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>:: 
    initialize_proteins(const Label_classifier& classifier)
    {
      //We use this bool to figure out the run type of the module
      bool more_than_one_chain = false;

      //This keeps track of which labels to use in the classifier
      for(std::size_t i = 0; i < this->m_proteins.size(); i++)
        {
          const Protein_representation* p = this->m_proteins[i];
          //get the correct classifier labels
          Label_traits::set_current_set_of_labels_index(i);
          //Each partner gets a new chain map
          this->m_protein_maps.push_back(Chain_map());

          //Check if one or more proteins have more than 1 chain
          if(p->get_number_of_chains() > 1)
            more_than_one_chain = true;

          for(typename Protein_representation::Polypeptide_chains_const_iterator c_it = p->chains_begin();
              c_it != p->chains_end();
              c_it++)
            {
              char chain_id = c_it->first;
	      //We first store the residues per label, then build the
	      //structures for each label using the Structure_builder
	      //functor.
	      std::unordered_map<Label, std::list<const Residue*>> label_2_residues_map;
              for(typename Protein_representation::Polypeptide_chain::Residues_const_iterator r_it = (c_it->second).residues_begin();
                  r_it != (c_it->second).residues_end();
                  r_it++)
                {
                  std::pair<bool, Label> classifier_pair = classifier(*r_it);

                  //If the current residue belongs to a label
                  if(classifier_pair.first)
                    {
                      std::string label = Label_traits::to_string(classifier_pair.second);
                      if(label.compare(std::string(1, chain_id)) == 0) continue;

                      label = label.substr(2);
                      this->m_loaded_labels.insert(label);
                      //if the current label has not yet been encountered, init the list
                      if(label_2_residues_map.find(classifier_pair.second) == label_2_residues_map.end())
                        {
			  label_2_residues_map[classifier_pair.second] = std::list<const Residue*>();
			}
		      label_2_residues_map[classifier_pair.second].push_back(&*r_it);
                    }
                }

              //Each chain has an associated subdomains map
              this->m_protein_maps.back()[chain_id] = Subdomains_map();
	      // Build the structures for each label from the stored residues
	      for(auto label_2_residues : label_2_residues_map) {
		std::string label = Label_traits::to_string(label_2_residues.first);
		label = label.substr(2);
		Structure_builder builder(c_it->second);
		builder(boost::make_indirect_iterator(label_2_residues.second.begin()),
			boost::make_indirect_iterator(label_2_residues.second.end()),
			this->m_protein_maps.back()[chain_id][label]);
	      }

              // We check for short labels and print warnings
              for(typename Subdomains_map::iterator it = m_protein_maps.back()[chain_id].begin();
                  it != m_protein_maps.back()[chain_id].end();
                  it++)
                if((it->second).size() < 4)
                  std::cerr << "WARNING: Label " << it->first << " on chain " << chain_id
                            << " of protein " << p->get_name() << " only contains " << (it->second).size()
                            << " residues... Will be ignored in comparisons..." << std::endl;

            }
        }
      //set the run type
      this->set_run_type(more_than_one_chain);
      //read the chain mapping if necessary
      if(more_than_one_chain & (this->m_proteins.size() > 2) && (Self::s_chain_matching_filename.compare("ALL") != 0))
        this->read_chain_mapping();
    };

    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>:: 
    set_run_type(bool more_than_one_chain)
    {
      if(this->m_proteins.size() > 2)
        {
          if(more_than_one_chain)
            this->m_run_type = Run_type::NPNC;
          else
            this->m_run_type = Run_type::NPONEC;
        }
      else if(this->m_proteins.size() == 2)
        {
          if(more_than_one_chain)
            this->m_run_type = Run_type::TWOPNC;
          else
            this->m_run_type = Run_type::TWOPONEC;
        }
      else
        {
          if(!more_than_one_chain)
            {
              std::cout << "Nothing to compare... (Only one chain was loaded...)" << std::endl;
              std::exit(0);
            }
          this->m_run_type = Run_type::ONEPNC;
        }
    };

    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>:: 
    run(unsigned verbose, std::ostream& out)
    {
      if(Self::s_atom_mode > 3)
        {
          std::cout << "Unknown atom mode: " << Self::s_atom_mode << std::endl;
          std::exit(0);
        }

      if(Self::s_homologous_proteins && Self::s_atom_mode != 0)
        {
          std::cout << "Atom mode for homologous proteins must be CA!" << std::endl;
          std::exit(0);
        }

      if(this->m_run_type == Run_type::ONEPNC)
        this->compare_chains_from_one_protein(verbose, out);
      else if(this->m_run_type == Run_type::NPNC)
        {
          for(std::size_t i = 0; i < this->m_proteins.size(); i++)
            for(std::size_t j = i; j < this->m_proteins.size(); j++)
              if(Self::s_chain_matching_filename.compare("ALL") != 0)
                {
                  if(i != j)
                    this->one_to_one_comparison_with_mapping(i, j, verbose, out);
                }
              else
                this->one_to_one_comparison_all_chains(i, j, verbose, out);
        }
      else
        for(std::size_t i = 0; i < this->m_proteins.size(); i++)
          for(std::size_t j = i + 1; j < this->m_proteins.size(); j++)
            this->one_to_one_comparison(i, j, verbose, out);

    };

    template <class ModuleTraits>
    bool
    T_Subdomain_comparator_module<ModuleTraits>::
    is_runnable(void)const
    {
      return !(this->m_proteins.empty()) && (!this->m_protein_maps.empty());
    };

    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>:: 
    statistics(std::ostream& out)
    {
      // for(std::size_t i = 0; i < this->m_proteins.size(); i++)
      //   {
      //     for(std::size_t j = i + 1; j < this->m_proteins.size(); j++)
      //       {
      //         std::cout << this->m_proteins[i]->get_name() << " vs " << this->m_proteins[j]->get_name() << std::endl;
      //         const Chain_map& first_chains = this->m_protein_maps[i];
      //         const Chain_map& second_chains = this->m_protein_maps[j];

      //         for(typename Chain_map::const_iterator c_it_one = first_chains.begin();
      //             c_it_one != first_chains.end();
      //             c_it_one++)
      //           {
      //             for(typename Chain_map::const_iterator c_it_two = second_chains.begin();
      //                 c_it_two != second_chains.end();
      //                 c_it_two++)
      //               {
      //                 std::string signature = this->get_chain_comparison_signature(i, j, c_it_one->first, c_it_two->first);
      //                 double score = this->m_chain_scores[this->m_score_index_map.at(signature)];
      //                 std::cout << c_it_one->first << " vs " << c_it_two->first <<": " << setprecision(2) << score << std::endl;
      //               }
      //           }
      //       }
      //   }
    };

    template <class ModuleTraits>
    typename T_Subdomain_comparator_module<ModuleTraits>:: 
    Self*
    T_Subdomain_comparator_module<ModuleTraits>:: 
    clone(void)const
    {

    };

    template <class ModuleTraits>
    std::string
    T_Subdomain_comparator_module<ModuleTraits>:: 
    get_name(void)const
    {
      return "SBL::Modules::T_Subdomain_comparator_module";
    };

    template <class ModuleTraits>
    const boost::program_options::options_description*
    T_Subdomain_comparator_module<ModuleTraits>:: 
    get_options(void)const
    {
      return Base::get_options();
    };

    template <class ModuleTraits>
    boost::program_options::options_description*&
    T_Subdomain_comparator_module<ModuleTraits>:: 
    get_options(void)
    {
      return Base::get_options();
    };

    template <class ModuleTraits>
    bool
    T_Subdomain_comparator_module<ModuleTraits>:: 
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    };

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Subdomain_comparator_module<ModuleTraits>:: 
    add_options(void)
    {
      boost::program_options::options_description options("Subdomain comparator");
      options.add_options()
        ("chain-mapping",
         boost::program_options::value<std::string>(&this->s_chain_matching_filename)->default_value("ALL"),
         "The chain mapping for proteins with more than a single chain")
         ("atom-mode",
          boost::program_options::value<unsigned>(&Self::s_atom_mode)->default_value(0),
          "Grain mode :\n\t-- 0 for c-alpha (default)\n\t-- 1 for back-bone atoms\n\t-- 2 for heavy atoms\n\t-- 3 for all atoms (hydrogens should be in the same order)") 
        ("report-label-distances",
         boost::program_options::bool_switch(&this->s_report_labels)->default_value(false),
         "Report the label distances (for N proteins but a single chain)") 
        ("report-sse-scripts",
         boost::program_options::bool_switch(&this->s_report_scripts)->default_value(false),
         "Report the PyMol scripts for SSE conservation (for N proteins but a single chain)");
      return options;
    };

    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>:: 
    report(const std::string& prefix)
    {
      if(this->m_run_type == Run_type::ONEPNC)
        {
          std::cout << "Compared " << this->m_proteins[0]->get_number_of_chains() << " chains in one protein..." << std::endl;
          std::ofstream out((prefix + "_weighted_lrmsd.txt").c_str());
          this->report_weighted_lrmsd_for_n_chains(out);
          out.close();
        }
      else if(this->m_run_type == Run_type::TWOPONEC)
        {
	  // cmp for each label/region/domain
          std::ofstream out((prefix + "_labels_lrmsd.txt").c_str());
          this->report_label_scores(out);

	  // xfc: also dump the global result,  in the output file rather than  the terminal
	  out << "Weighted lRMSD " << this->m_chain_scores[0] << " involving a total of " << unsigned(this->m_chain_sizes[0]) << " amino acids" << std::endl;
          // std::cout << msg;
          out.close();
        }
      else if(this->m_run_type == Run_type::TWOPNC)
        {
          std::cout << "Compared " << this->m_proteins[0]->get_name() <<" (" << this->m_proteins[0]->get_number_of_chains() << " chains) and "
                    << this->m_proteins[1]->get_name() << " (" << this->m_proteins[1]->get_number_of_chains() << " chains)..." << std::endl;
          std::ofstream out((prefix + "_weighted_lrmsd.txt").c_str());
          this->report_weighted_lrmsd(out);
          out.close();
        }
      else if(this->m_run_type == Run_type::NPONEC)
        {
          std::cout << "Compared " << this->m_proteins.size() << " chains..." << std::endl;

          std::ofstream out((prefix + "_weighted_lrmsd.txt").c_str());
          this->report_weighted_lrmsd_for_n_proteins(out);
          out.close();
          if(this->s_report_labels)
            this->report_label_matrices(prefix);
          if(this->s_report_scripts)
            this->write_all_pymol_scripts();
        }
      else
        {
          if(Self::s_chain_matching_filename.compare("ALL") == 0)
            {
              std::cout << "Compared all chains of " << this->m_proteins.size() << " proteins..." << std::endl;
              this->report_weighted_lrmsd_for_all_chains(prefix);
            }
          else
            {
              std::cout << "Compared " << this->m_proteins.size() << " proteins with " << (this->m_chain_mapping.begin()->second).size() << " chains..." << std::endl;
              this->report_weighted_lrmsd_for_all_chains_with_mapping(prefix);
            }
        }
    };


    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>:: 
    report_weighted_lrmsd_for_n_chains(std::ofstream& out)const
    {

      const Chain_map& chains = this->m_protein_maps[0];

      //print first line
      for(typename Chain_map::const_iterator c_it_one = chains.begin();
          c_it_one != chains.end();
          c_it_one++)
        out << "\t" << c_it_one->first;

      out << std::endl;

      for(typename Chain_map::const_iterator c_it_two = chains.begin();
          c_it_two != chains.end();
          c_it_two++)
        {
          out << c_it_two->first;
          for(typename Chain_map::const_iterator c_it_one = chains.begin(); c_it_one != c_it_two; c_it_one++)
            {
              std::string signature = this->get_chain_comparison_signature(0, 0, c_it_one->first, c_it_two->first);
              double score = this->m_chain_scores[this->m_score_index_map.at(signature)];
              out << "\t" << score;
            }
          out << std::endl;
        }
    };

    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    report_weighted_lrmsd_for_all_chains(const std::string& prefix)const
    {
      std::stringstream filename;
      filename << "_weighted_lrmsd_all_chains.txt";
      std::ofstream out((prefix + filename.str()).c_str());

      //print the header
      for(std::size_t i = 0; i < this->m_proteins.size(); i++)
        for(typename Chain_map::const_iterator c_it = this->m_protein_maps[i].begin();
            c_it != this->m_protein_maps[i].end();
            c_it++)
          out << "\t" << this->m_proteins[i]->get_name() << c_it->first;
      out << std::endl;

      //print the matrix
      for(std::size_t j = 0; j < this->m_proteins.size(); j++)
        {
          for(typename Chain_map::const_iterator c_it_two = this->m_protein_maps[j].begin();
              c_it_two != this->m_protein_maps[j].end();
              c_it_two++)
            {
              out << this->m_proteins[j]->get_name() << c_it_two->first;

              for(std::size_t i = 0; i < this->m_proteins.size(); i++)
                {
                  for(typename Chain_map::const_iterator c_it_one = this->m_protein_maps[i].begin();
                      c_it_one != this->m_protein_maps[i].end();
                      c_it_one++)
                    {

                      if((c_it_one->first == c_it_two->first) & (i == j))
                        {
                          out << "\t";
                          continue;
                        }

                      std::string signature = this->get_chain_comparison_signature(i, j, c_it_one->first, c_it_two->first);
                      if(i > j)
                        signature = this->get_chain_comparison_signature(j, i, c_it_two->first, c_it_one->first);
                      out << "\t" << std::setprecision(3) << std::fixed << this->m_chain_scores[this->m_score_index_map.at(signature)];

                    }
                }
              out << std::endl;
            }
        }
      out.close();
    };

    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    report_weighted_lrmsd_for_all_chains_with_mapping(const std::string& prefix)const
    {
      assert(!this->m_chain_mapping.empty());
      std::size_t num_chains = (this->m_chain_mapping.begin()->second).size();
      for(std::size_t c = 0; c < num_chains; c++)
        {
          std::stringstream filename;
          filename << "_weighted_lrmsd_chain_" << c << ".txt";
          std::ofstream out((prefix + filename.str()).c_str());
          
          //print the header
          for(std::size_t i = 0; i < this->m_proteins.size(); i++)
            out << "\t" << this->m_proteins[i]->get_name();
          out << std::endl;
          
          //print the matrix
          for(std::size_t j = 0; j < this->m_proteins.size(); j++)
            {
              char chain_two = this->m_chain_mapping.at(this->m_proteins[j]->get_name())[c];

              out << this->m_proteins[j]->get_name();

              for(std::size_t i = 0; i < this->m_proteins.size(); i++)
                {
                  if(i == j)
                    {
                      out << "\t\t";
                      continue;
                    }
                  char chain_one = this->m_chain_mapping.at(this->m_proteins[i]->get_name())[c];
                  std::string signature = this->get_chain_comparison_signature(i, j, chain_one, chain_two);
                  if(i > j)
                    signature = this->get_chain_comparison_signature(j, i, chain_two, chain_one);
                  out << "\t" << std::setprecision(3) << std::fixed << this->m_chain_scores[this->m_score_index_map.at(signature)];
                }
              out << std::endl;
            }

          out.close();
        }
    };

    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    report_label_matrices(const std::string& prefix)const
    {
      //for each processed label, we will create a distance matrix file
      for(typename std::set<std::string>::iterator it = this->m_loaded_labels.begin();
          it != this->m_loaded_labels.end();
          it++)
        {
          std::stringstream label_file;
          label_file << "_label_" << *it << ".dist"; 
          std::ofstream out((prefix + label_file.str()).c_str());

          //print the header
          for(std::size_t i = 0; i < this->m_proteins.size(); i++)
            {
              typename Chain_map::const_iterator chain = this->m_protein_maps[i].begin();
              if((chain->second).find(*it) != (chain->second).end())
                out << "\t" << this->m_proteins[i]->get_name();
            }
          out << std::endl;

          //print the matrix
          for(std::size_t j = 0; j < this->m_proteins.size(); j++)
            {
              typename Chain_map::const_iterator chain_two = this->m_protein_maps[j].begin();

              if((chain_two->second).find(*it) == (chain_two->second).end()) continue;

              out << this->m_proteins[j]->get_name(); 
              for(std::size_t i = 0; i < j; i++)
                {
                  typename Chain_map::const_iterator chain_one = this->m_protein_maps[i].begin();

                  if((chain_one->second).find(*it) == (chain_one->second).end()) continue;
                  std::string signature = this->get_label_comparison_signature(*it, i, j, chain_one->first, chain_two->first);
                  out << "\t" << std::setprecision(3) << std::fixed << this->m_label_scores[this->m_score_index_map.at(signature)];
                }
              out << std::endl;
            }
          out.close();
        }
    };

    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    report_weighted_lrmsd_for_n_proteins(std::ofstream& out)const
    {

      //print the header
      for(std::size_t i = 0; i < this->m_proteins.size(); i++)
        out << "\t" << this->m_proteins[i]->get_name();
      out << std::endl;

      //print the matrix
      for(std::size_t j = 0; j < this->m_proteins.size(); j++)
        {
          char chain_two = this->m_protein_maps[j].begin()->first;

          out << this->m_proteins[j]->get_name();

          for(std::size_t i = 0; i < this->m_proteins.size(); i++)
            {
              if(i == j)
                {
                  out << "\t" << std::setprecision(3) << std::fixed << 0;
                  continue;
                }
              char chain_one = this->m_protein_maps[i].begin()->first;
              std::string signature;
              if(i < j)
                signature = this->get_chain_comparison_signature(i, j, chain_one, chain_two);
              else
                signature = this->get_chain_comparison_signature(j, i, chain_two, chain_one);
              out << "\t" << std::setprecision(3) << std::fixed << this->m_chain_scores[this->m_score_index_map.at(signature)];
            }
          out << std::endl;
        }
    };


    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    report_weighted_lrmsd(std::ofstream& out)const
    {
      //write the header
      for(typename Chain_map::const_iterator c_it_one = (this->m_protein_maps[0]).begin();
          c_it_one != (this->m_protein_maps[0]).end();
          c_it_one++)
        out << "\t" << this->m_proteins[0]->get_name() << "_" << c_it_one->first;
      out << std::endl;

      //write the matrix
      for(typename Chain_map::const_iterator c_it_two = (this->m_protein_maps[1]).begin();
          c_it_two != (this->m_protein_maps[1]).end();
          c_it_two++)
        {
          out << this->m_proteins[1]->get_name() << "_" << c_it_two->first;
          for(typename Chain_map::const_iterator c_it_one = (this->m_protein_maps[0]).begin();
              c_it_one != (this->m_protein_maps[0]).end();
              c_it_one++)
            {
              std::string signature = this->get_chain_comparison_signature(0, 1, c_it_one->first, c_it_two->first);
              out << "\t" << std::setprecision(3) << std::fixed << this->m_chain_scores[this->m_score_index_map.at(signature)];
            }
          out << std::endl;
        }
    };


    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    report_label_scores(std::ofstream& out)const
    {
      typename Chain_map::const_iterator chain_one = (this->m_protein_maps[0]).begin();
      typename Chain_map::const_iterator chain_two = (this->m_protein_maps[1]).begin();
      out << "Label comparison between chain " << chain_one->first << " of " << this->m_proteins[0]->get_name()
          << " and chain " << chain_two->first << " of " << this->m_proteins[1]->get_name() << " -- one line: label lRMSD #amino acids" << std::endl; 

      for(typename Subdomains_map::const_iterator it = (chain_one->second).begin();          it != (chain_one->second).end();          it++){
          if((chain_two->second).find(it->first) == (chain_two->second).end()) continue;
          std::string signature = this->get_label_comparison_signature(it->first, 0, 1, chain_one->first, chain_two->first);
          double score = this->m_label_scores[this->m_score_index_map.at(signature)];
          unsigned size = this->m_label_sizes[this->m_score_index_map.at(signature)];
          out << it->first << " " << std::setprecision(3) << std::fixed << score << "\t" << size << std::endl;
        }
    };

    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    compare_chains_from_one_protein(unsigned verbose, std::ostream& log)
    {
      //we get the maps containing the subdomain maps for the protein
      const Chain_map& chains = this->m_protein_maps[0];

      //We compare all chains of the protein
      for(typename Chain_map::const_iterator c_it_one = chains.begin();
          c_it_one != chains.end();
          c_it_one++)
        {
          typename Chain_map::const_iterator c_it_two = c_it_one;
          c_it_two++;
          for(; c_it_two != chains.end(); c_it_two++)
            {
              //for each chain we compute an overall weighted lRMSD
              double chain_pair_lrmsd = 0;
              unsigned total_aligned = 0;
              for(typename Subdomains_map::const_iterator it = (c_it_one->second).begin();
                  it != (c_it_one->second).end();
                  it++)
                {
                  if((c_it_two->second).find(it->first) == (c_it_two->second).end()) continue;

                  //get the number of aligned pairs and the lRMSD
                  std::pair<unsigned, double> results = this->compare_structures(it->second, (c_it_two->second).at(it->first), verbose, log);

                  //record the label score
                  std::string label_signature = this->get_label_comparison_signature(it->first, 0, 0, c_it_one->first, c_it_two->first);

                  //sometimes the subdomains are too small to perform a viable comparison
                  if(results.first == 0)
                    {
                      //in that case we show a result of -1
                      this->m_label_scores.push_back(-1);
                      this->m_label_sizes.push_back(0);
                      this->m_score_index_map[label_signature] = this->s_num_label_scores++;
                      continue;
                    }
                  //record the result
                  this->m_label_scores.push_back(results.second);
                  this->m_label_sizes.push_back(results.first);
                  this->m_score_index_map[label_signature] = this->s_num_label_scores++;


                  //update the overall weighted lRMSD
                  chain_pair_lrmsd += (results.first * results.second * results.second);
                  total_aligned += results.first;
                }
              //record the weighted lrmsd for the current chain comparison
              double weighted_lrmsd = std::sqrt(chain_pair_lrmsd / total_aligned);

              //sometimes no comparisons will be succesful... indicate it with a -1 
              if(total_aligned == 0) weighted_lrmsd = -1;

              std::string signature = this->get_chain_comparison_signature(0, 0, c_it_one->first, c_it_two->first);
              this->m_chain_scores.push_back(weighted_lrmsd);
              this->m_chain_sizes.push_back(total_aligned);
              this->m_score_index_map[signature] = this->s_num_chain_scores++;
            }
        }
    };

    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    one_to_one_comparison_all_chains(unsigned i, unsigned j, unsigned verbose, std::ostream& log) 
    {
      std::string protein_1 = this->m_proteins[i]->get_name();
      std::string protein_2 = this->m_proteins[j]->get_name();

      //We compare all the chains
      for(typename Chain_map::iterator c_it_one = this->m_protein_maps[i].begin();
          c_it_one != this->m_protein_maps[i].end();
          c_it_one++)
        for(typename Chain_map::iterator c_it_two = this->m_protein_maps[j].begin();
            c_it_two != this->m_protein_maps[j].end();
            c_it_two++)
          {
            //we even compare different chains of the same protein
            //so we need to check for identical chains
            if((i == j) & (c_it_one->first == c_it_two->first)) continue;

            const Subdomains_map& subdomains_one = c_it_one->second;
            const Subdomains_map& subdomains_two = c_it_two->second;

            //for each chain we compute an overall weighted lRMSD
            double chain_pair_lrmsd = 0;
            unsigned total_aligned = 0;
            for(typename Subdomains_map::const_iterator it = subdomains_one.begin();
                it != subdomains_one.end();
                it++)
              {
                if(subdomains_two.find(it->first) == subdomains_two.end()) continue;

                //get the number of aligned pairs and the lRMSD
                std::pair<unsigned, double> results = this->compare_structures(it->second, subdomains_two.at(it->first), verbose, log);

                //sometimes the subdomains are too small to perform a viable comparison
                if(results.first == 0) continue;

                //update the overall weighted lRMSD
                chain_pair_lrmsd += (results.first * results.second * results.second);
                total_aligned += results.first;
              }

            //record the weighted lrmsd for the current chain comparison
            double weighted_lrmsd = std::sqrt(chain_pair_lrmsd / total_aligned);

            //sometimes no comparisons will be succesful... indicate it with a -1 
            if(total_aligned == 0) weighted_lrmsd = -1;

            std::string signature = this->get_chain_comparison_signature(i, j, c_it_one->first, c_it_two->first);
            this->m_chain_scores.push_back(weighted_lrmsd);
            this->m_chain_sizes.push_back(total_aligned);
            this->m_score_index_map[signature] = this->s_num_chain_scores++;
          }
    };

    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    one_to_one_comparison_with_mapping(unsigned i, unsigned j, unsigned verbose, std::ostream& log) 
    {
      assert(!this->m_chain_mapping.empty());

      std::string protein_1 = this->m_proteins[i]->get_name();
      std::string protein_2 = this->m_proteins[j]->get_name();

      // it is assumed that all proteins have the same number of chains in the mapping
      assert(this->m_chain_mapping[protein_1].size() == this->m_chain_mapping[protein_2].size());

      //We compare all the chains in the mapping
      for(std::size_t c = 0; c < this->m_chain_mapping[protein_1].size(); c++)
        {
          const Subdomains_map& subdomains_one = this->m_protein_maps[i].at(this->m_chain_mapping[protein_1][c]);
          const Subdomains_map& subdomains_two = this->m_protein_maps[j].at(this->m_chain_mapping[protein_2][c]);

          //for each chain we compute an overall weighted lRMSD
          double chain_pair_lrmsd = 0;
          unsigned total_aligned = 0;
          for(typename Subdomains_map::const_iterator it = subdomains_one.begin();
              it != subdomains_one.end();
              it++)
            {
              if(subdomains_two.find(it->first) == subdomains_two.end()) continue;

              //get the number of aligned pairs and the lRMSD
              std::pair<unsigned, double> results = this->compare_structures(it->second, subdomains_two.at(it->first), verbose, log);

              //sometimes the subdomains are too small to perform a viable comparison
              if(results.first == 0) continue;

              //update the overall weighted lRMSD
              chain_pair_lrmsd += (results.first * results.second * results.second);
              total_aligned += results.first;
            }

          //record the weighted lrmsd for the current chain comparison
          double weighted_lrmsd = std::sqrt(chain_pair_lrmsd / total_aligned);

          //sometimes no comparisons will be succesful... indicate it with a -1 
          if(total_aligned == 0) weighted_lrmsd = -1;

          std::string signature = this->get_chain_comparison_signature(i, j, this->m_chain_mapping[protein_1][c], this->m_chain_mapping[protein_2][c]);
          this->m_chain_scores.push_back(weighted_lrmsd);
          this->m_chain_sizes.push_back(total_aligned);
          this->m_score_index_map[signature] = this->s_num_chain_scores++;
        }

    };

    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    one_to_one_comparison(unsigned i, unsigned j, unsigned verbose, std::ostream& log) 
    {
      //we get the maps containing the subdomain maps for each chain for protein i and j
      const Chain_map& first_chains = this->m_protein_maps[i];
      const Chain_map& second_chains = this->m_protein_maps[j];

      //We compare all chains of protein i to all chains of protein j
      for(typename Chain_map::const_iterator c_it_one = first_chains.begin();
          c_it_one != first_chains.end();
          c_it_one++)
        {
          for(typename Chain_map::const_iterator c_it_two = second_chains.begin();
              c_it_two != second_chains.end();
              c_it_two++)
            {
              //for each chain we compute an overall weighted lRMSD
              double chain_pair_lrmsd = 0;
              unsigned total_aligned = 0;
              for(typename Subdomains_map::const_iterator it = (c_it_one->second).begin();
                  it != (c_it_one->second).end();
                  it++)
                {
                  if((c_it_two->second).find(it->first) == (c_it_two->second).end()) continue;

                  //get the number of aligned pairs and the lRMSD
                  std::pair<unsigned, double> results = this->compare_structures(it->second, (c_it_two->second).at(it->first), verbose, log);

                  //record the label score
                  std::string label_signature = this->get_label_comparison_signature(it->first, i, j, c_it_one->first, c_it_two->first);

                  //sometimes the subdomains are too small to perform a viable comparison
                  if(results.first == 0)
                    {
                      //in that case we show a result of -1
                      this->m_label_scores.push_back(-1);
                      this->m_label_sizes.push_back(0);
                      this->m_score_index_map[label_signature] = this->s_num_label_scores++;
                      continue;
                    }
                  //record the result
                  this->m_label_scores.push_back(results.second);
                  this->m_label_sizes.push_back(results.first);
                  this->m_score_index_map[label_signature] = this->s_num_label_scores++;


                  //update the overall weighted lRMSD
                  chain_pair_lrmsd += (results.first * results.second * results.second);
                  total_aligned += results.first;
                }
              //record the weighted lrmsd for the current chain comparison
              double weighted_lrmsd = std::sqrt(chain_pair_lrmsd / total_aligned);

              //sometimes no comparisons will be succesful... indicate it with a -1 
              if(total_aligned == 0) weighted_lrmsd = -1;

              std::string signature = this->get_chain_comparison_signature(i, j, c_it_one->first, c_it_two->first);
              this->m_chain_scores.push_back(weighted_lrmsd);
              this->m_chain_sizes.push_back(total_aligned);
              this->m_score_index_map[signature] = this->s_num_chain_scores++;
            }
        }
    };


    template <class ModuleTraits>
    std::pair<unsigned, double>
    T_Subdomain_comparator_module<ModuleTraits>::
    compare_structures(const Structure& struct_one, const Structure& struct_two, unsigned verbose, std::ostream& log)
    {
      if(struct_one.size() < 4 || struct_two.size() < 4)
        return std::make_pair(0, 0);

      std::vector<double> coord_one, coord_two;
      std::vector<Conformation> conformations;

      //if the sub domains are not comparable in size, we must align them
      if(struct_one.size() != struct_two.size())
        return this->align_and_compare_structures(struct_one, struct_two, verbose, log);

      //otherwise, assume they are in the correct order and mapped
      this->copy_coordinates(struct_one.begin(), struct_one.end(), std::back_inserter(coord_one));
      this->copy_coordinates(struct_two.begin(), struct_two.end(), std::back_inserter(coord_two));
      conformations.push_back(coord_one);
      conformations.push_back(coord_two);

      double distance = m_distance_computer(conformations[0], conformations[1]);

      return std::make_pair(struct_one.size(), distance);
    };

    template <class ModuleTraits>
    std::pair<unsigned, double>
    T_Subdomain_comparator_module<ModuleTraits>::
    align_and_compare_structures(const Structure& struct_one, const Structure& struct_two, unsigned verbose, std::ostream& log)
    {
      std::vector<double> coord_one, coord_two;
      std::vector<Conformation> conformations;
      Alignment_type alignment;

      //align the two subdomains
      m_aligner = new Molecular_aligner(struct_one, struct_two);
      m_aligner->align(verbose, log);

      alignment = m_aligner->get_alignment();

      if(alignment.size() < 3)
        return std::make_pair(0,0);

      //get the aligned residues in conformations
      for(unsigned i = 0; i < alignment.size(); i++)
        {
          coord_one.push_back(struct_one[alignment[i].first].x());
          coord_one.push_back(struct_one[alignment[i].first].y());
          coord_one.push_back(struct_one[alignment[i].first].z());

          coord_two.push_back(struct_two[alignment[i].second].x());
          coord_two.push_back(struct_two[alignment[i].second].y());
          coord_two.push_back(struct_two[alignment[i].second].z());
        }

      conformations.push_back(coord_one);
      conformations.push_back(coord_two);

      //compute the distance and return the number of aligned residues as well as the distance
      double distance = m_distance_computer(conformations[0], conformations[1]);

      //if something bad happens during alignment
      if(std::isnan(distance)) {
        std::cerr << "Warning: Comparison returned not a number..." << std::endl;
        assert(false);
      }

      return std::make_pair(alignment.size(), distance);
    };

    template <class ModuleTraits>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Subdomain_comparator_module<ModuleTraits>::
    copy_coordinates(InputIterator begin, 
                     InputIterator end, 
                     OutputIterator out)
    {
      for(InputIterator it = begin; it != end; it++)
        {
          it->get_comparison_atoms(Self::s_atom_mode, out);
          // *out = it->x();
          // *out = it->y();
          // *out = it->z();
        }
      return out;
    };

    template <class ModuleTraits>
    std::string
    T_Subdomain_comparator_module<ModuleTraits>::
    get_label_comparison_signature(std::string label, unsigned i, unsigned j, char chain_1, char chain_2)const
    {
      std::stringstream ss;
      std::string protein_1 = this->m_proteins[i]->get_name();
      std::string protein_2 = this->m_proteins[j]->get_name();
      ss << label << protein_1 << protein_2 << chain_1 << chain_2;
      return ss.str();
    };

    template <class ModuleTraits>
    std::string
    T_Subdomain_comparator_module<ModuleTraits>::
    get_chain_comparison_signature(unsigned i, unsigned j, char chain_1, char chain_2)const
    {
      std::stringstream ss;
      std::string protein_1 = this->m_proteins[i]->get_name();
      std::string protein_2 = this->m_proteins[j]->get_name();
      ss << protein_1 << protein_2 << chain_1 << chain_2;
      return ss.str();
    };


    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>::
    read_chain_mapping()
    {
      if(this->s_chain_matching_filename.compare("") == 0)
        {
          std::cerr << "You must provide a matching between chains";
          std::exit(0);
        }

      //read the file
      std::ifstream mapping_file(this->s_chain_matching_filename);
      std::string line;
      while(std::getline(mapping_file, line))
        {
          // the file spec is one line per protein with:
          // PROT_NAME CHAIN1 CHAIN2 CHAIN3 etc...
          std::istringstream ss(line);
          std::string prot_name;
          ss >> prot_name;
          this->m_chain_mapping[prot_name] = std::vector<char>();
          char chain;
          while(ss >> chain)
            this->m_chain_mapping[prot_name].push_back(chain);
        }

    };

    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>::
    write_all_pymol_scripts()
    {
      for(unsigned i = 0; i < this->m_proteins.size(); i++)
        write_pymol_script(i);
    }

    template <class ModuleTraits>
    std::string
    T_Subdomain_comparator_module<ModuleTraits>::
    get_label_ranges(const Structure& label)
    {

      std::stringstream resid_range;
      typename Structure::const_iterator s_it = label.begin();

      bool first = true;
      unsigned first_resid = s_it->residue_sequence_number();
      unsigned previous_resid = s_it->residue_sequence_number();
      s_it++;
      for( ;s_it != label.end(); s_it++)
        {
          if(s_it->residue_sequence_number() == (previous_resid + 1))
            previous_resid = s_it->residue_sequence_number();
          else
            {
              if(first)
                {
                  resid_range << first_resid << "-" << previous_resid;
                  previous_resid = s_it->residue_sequence_number();
                  first_resid = s_it->residue_sequence_number();
                  first=false;
                }
              else
                {
                  resid_range << "+" << first_resid << "-" << previous_resid;
                  previous_resid = s_it->residue_sequence_number();
                  first_resid = s_it->residue_sequence_number();
                }
            }
        }
      //final range
      resid_range << "+" << first_resid << "-" << previous_resid; 

      return resid_range.str();
    }

    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>::
    write_pymol_script(unsigned p)
    {
      //SBL::IO::PyMOL_viewer* pymol_viewer;
      std::ofstream out; 
      std::stringstream ss_name;
      //The recorded subdomains
      const Subdomains_map& subdomains = this->m_protein_maps[p].begin()->second;
      char chain = this->m_protein_maps[p].begin()->first;
      ss_name << this->m_proteins[p]->get_name() << "_script.pml";
      out.open(ss_name.str().c_str());
      //pymol_viewer = new SBL::IO::PyMOL_viewer(out);

      double min_median = 10;
      double max_median = 0;

      std::vector<double> chain_distances;
      for(std::size_t i = 0; i < this->m_proteins.size(); i++)
        {
          char chain_one = this->m_protein_maps[i].begin()->first;
          for(std::size_t j = 0; j < this->m_proteins.size(); j++)
            {
              if(i == j) continue;
              char chain_two = this->m_protein_maps[j].begin()->first;
              std::string chain_signature;
              if(i < j)
                chain_signature = this->get_chain_comparison_signature(i, j, chain_one, chain_two);
              else
                chain_signature = this->get_chain_comparison_signature(j, i, chain_two, chain_one);
              chain_distances.push_back(this->m_chain_scores[this->m_score_index_map.at(chain_signature)]);
            }
        }

      std::sort(chain_distances.begin(), chain_distances.end());
      double chain_median = chain_distances[chain_distances.size()/2];

      std::stringstream fullselection;
      for(typename std::set<std::string>::iterator l_it = this->m_loaded_labels.begin();
          l_it != this->m_loaded_labels.end();
          l_it++)
        {
          //this label isn't defined for protein p
          if(this->m_protein_maps[p][chain].find(*l_it) == this->m_protein_maps[p][chain].end())
            continue;

          //get all the lRMSDs for this label
          std::vector<double> label_distances;
          std::vector<double> chain_distances;
          for(std::size_t i = 0; i < this->m_proteins.size(); i++)
            {
              char chain_one = this->m_protein_maps[i].begin()->first;
              //this label isn't defined for protein i
              if(this->m_protein_maps[i][chain_one].find(*l_it) == this->m_protein_maps[i][chain_one].end())
                continue;
              for(std::size_t j = 0; j < this->m_proteins.size(); j ++)
                {
                  if(i == j) continue;
                  char chain_two = this->m_protein_maps[j].begin()->first;

                  //this label isn't defined for protein j
                  if(this->m_protein_maps[j][chain_two].find(*l_it) == this->m_protein_maps[j][chain_two].end())
                    continue;

                  std::string label_signature;
                  if(i < j)
                    label_signature = this->get_label_comparison_signature(*l_it, i, j, chain_one, chain_two);
                  else
                    label_signature = this->get_label_comparison_signature(*l_it, j, i, chain_two, chain_one);
                  if(this->m_label_scores[this->m_score_index_map.at(label_signature)] < 0)
                    continue;
                  label_distances.push_back(this->m_label_scores[this->m_score_index_map.at(label_signature)]);
                }
            }

          std::stringstream ss_script;

          std::string resid_range = this->get_label_ranges(subdomains.at(*l_it));
          ss_script << "select label_" << *l_it << ", chain " << chain
                    << " and resi " << resid_range << std::endl;

          if(l_it == this->m_loaded_labels.begin())
            fullselection << "select all_sse, chain " << chain << " and resi " << resid_range;
          else
            fullselection << "+" << resid_range;

          if(label_distances.empty()) continue;
          std::sort(label_distances.begin(), label_distances.end());
          double median = label_distances[label_distances.size()/2];
          ss_script << "alter label_" << *l_it << ", b=" << median << std::endl;

          out << ss_script.str() << std::endl;

          if(median < min_median)
            min_median = median;
          if(median > max_median)
            max_median = median;
        }

      out << fullselection.str() << std::endl;
      // out << " spectrum b, blue_red, all_sse, minimum=" << min_median << ", maximum=" << max_median << std::endl;
      out << "select non_subdomain, chain " << chain << " and not all_sse" << std::endl;
      out << "alter non_subdomain, b=" << chain_median << std::endl; 
      out << "spectrum b, red_blue,  minimum=" << min_median << ", maximum=" << max_median << std::endl;
      out << "ramp_new colorbar, none, [" << min_median << "," << max_median << "], [red, blue]" << std::endl;

      out.close();
    };

  }//end namespace Modules
}//end namespace SBL

#endif
