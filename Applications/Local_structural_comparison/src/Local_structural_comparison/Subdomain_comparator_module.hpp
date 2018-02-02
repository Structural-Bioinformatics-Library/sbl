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
#include <boost/progress.hpp>
#endif

#include <iomanip>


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

      //! The structure in which sub domains will be stored (to perform an alignment and compute distances)
      typedef typename ModuleTraits::Structure                                           Structure;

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
      typedef std::map<string, Structure>                                                Subdomains_map;

      //! A multimap which associates to a sub domain label all the residues it contains
      typedef std::map<char, Subdomains_map>                                             Chain_map;

    private:

      //! The loaded partners (which we will compare)
      std::vector<const Protein_representation*> m_proteins;

      //! The maps containing all the subdomains for a given partner
      std::vector<Chain_map>                   m_protein_maps;

      //! The weighted lRMSD value for each pair of chains and structures
      std::vector<double>                      m_chain_scores;

      //! The lRMSD value for each pair of chains, structures and for each label
      std::vector<double>                      m_label_scores;

      //! A map to get the score from a unique identifier associated to each comparison (build dynamically)
      std::map<string, unsigned>               m_score_index_map;

      //! The loaded labels
      std::set<string>                         m_loaded_labels;

      //! The label classifier (described above)
      Label_classifier                         m_label_classifier;

      //! The molecular aligner (described above)
      Molecular_aligner*                       m_aligner;

      //! The molecular distance computer
      Molecular_distance                       m_distance_computer;

      static unsigned                          s_num_chain_scores;

      static unsigned                          s_num_label_scores;

public:


      // Third, re-implement the required functions, which are virtual in the base class
      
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

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{

    private:

      // inline void report(const std::string& prefix);

      //! @}
      //! \name Internal functions
      //! @{


      //! Compare one partner to another (only compares the same labels)
      inline void one_to_one_comparison(unsigned i, unsigned j);

    private:

      inline std::string get_chain_comparison_signature(unsigned i, unsigned j, char chain_1, char chain_2);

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
      inline void get_corresponding_structure(const string& label,
                                              const Subdomains_map& structures,
                                              Structure& structure);

      //! Compares the structures passed as parameters (if they are of the same size)
      inline std::pair<unsigned, double> compare_structures(const Structure& struct_one, const Structure& struct_two);

      //! Aligns the structures and then compares them
      inline std::pair<unsigned, double> align_and_compare_structures(const Structure& struct_one, const Structure& struct_two);

      //! Records the computed distance in the file (as referenced in m_label_filenames)
      inline void record_distance_in_file(double distance, string label, unsigned index, string partner_name);

      inline void create_all_to_all_subdomains_map(Subdomains_map& new_map);

      inline void add_partner_labels(unsigned partner_index, Subdomains_map& new_map);

      inline void all_to_all_structures_comparison();

      inline void write_all_pymol_scripts();

      inline void write_pymol_script(unsigned i);

      inline void add_to_distance_map(string label, double distance);

    };
    
//Implementation

    template <class ModuleTraits>
    unsigned
    T_Subdomain_comparator_module<ModuleTraits>::s_num_chain_scores = 0;

    template <class ModuleTraits>
    unsigned
    T_Subdomain_comparator_module<ModuleTraits>::s_num_label_scores = 0;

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
      //This keeps track of which labels to use in the classifier
      for(std::size_t i = 0; i < this->m_proteins.size(); i++)
        {
          const Protein_representation* p = this->m_proteins[i];
          //get the correct classifier labels
          Label_traits::set_current_set_of_labels_index(i);
          //Each partner gets a new chain map
          this->m_protein_maps.push_back(Chain_map());

          for(typename Protein_representation::Polypeptide_chains_const_iterator c_it = p->chains_begin();
              c_it != p->chains_end();
              c_it++)
            {
              char chain_id = c_it->first;
              //Each chain has an associated subdomains map
              this->m_protein_maps.back()[chain_id] = Subdomains_map();
              for(typename Protein_representation::Polypeptide_chain::Residues_const_iterator r_it = (c_it->second).residues_begin();
                  r_it != (c_it->second).residues_end();
                    r_it++)
                {
                  std::pair<bool, Label> classifier_pair = classifier(*r_it);

                  //If the current residue belongs to a label
                  if(classifier_pair.first)
                    {
                      string label = Label_traits::to_string(classifier_pair.second);
                      if(label.compare(string(1, chain_id)) == 0) continue;

                      label = label.substr(2);
                      //if the current label has not yet been encountered
                      if(this->m_protein_maps.back()[chain_id].find(label) == this->m_protein_maps.back()[chain_id].end())
                        {
                          //we build a new structure and add the residue
                          this->m_protein_maps.back()[chain_id][label] = Structure();
                          this->m_protein_maps.back()[chain_id][label].push_back(*r_it);
                        }
                      //else just add the residue
                      else
                        this->m_protein_maps.back()[chain_id][label].push_back(*r_it);
                    }
                }
            }
        }
    };
    
    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>:: 
    run(unsigned verbose, std::ostream& out)
    {
      unsigned n = this->m_proteins.size();

      //reserve the memory for the chain lrmsd map
      for(std::size_t i = 0; i < this->m_proteins.size(); i++)
        {
          for(std::size_t j = i + 1; j < this->m_proteins.size(); j++)
            this->one_to_one_comparison(i, j);
        }
    };
    
    template <class ModuleTraits>
    bool
    T_Subdomain_comparator_module<ModuleTraits>::
    is_runnable(void)const
    {
      return !(this->m_proteins.empty()) & (!this->m_protein_maps.empty());
    };

    template <class ModuleTraits>
    void
    T_Subdomain_comparator_module<ModuleTraits>:: 
    statistics(std::ostream& out)
    {
      for(std::size_t i = 0; i < this->m_proteins.size(); i++)
        {
          for(std::size_t j = i + 1; j < this->m_proteins.size(); j++)
            {
              std::cout << this->m_proteins[i]->get_name() << " vs " << this->m_proteins[j]->get_name() << std::endl;
              const Chain_map& first_chains = this->m_protein_maps[i];
              const Chain_map& second_chains = this->m_protein_maps[j];

              for(typename Chain_map::const_iterator c_it_one = first_chains.begin();
                  c_it_one != first_chains.end();
                  c_it_one++)
                {
                  for(typename Chain_map::const_iterator c_it_two = second_chains.begin();
                      c_it_two != second_chains.end();
                      c_it_two++)
                    {
                      std::string signature = this->get_chain_comparison_signature(i, j, c_it_one->first, c_it_two->first);
                      double score = this->m_chain_scores[this->m_score_index_map.at(signature)];
                      std::cout << c_it_one->first << " vs " << c_it_two->first <<": " << setprecision(2) << score << std::endl;
                    }
                }
            }
        }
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

    };

    // template <class ModuleTraits>
    // void
    // T_Subdomain_comparator_module<ModuleTraits>:: 
    // report(const std::string& prefix);
    // {

    // };

    template <class ModuleTraits>
    void 
    T_Subdomain_comparator_module<ModuleTraits>:: 
    one_to_one_comparison(unsigned i, unsigned j) 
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
                  std::pair<unsigned, double> results = this->compare_structures(it->second, (c_it_two->second).at(it->first));
                  if(results.first == 0)
                    continue;

                  //record the label score
                  std::string label_signature = this->get_label_comparison_signature(it->first, i, j, c_it_one->first, c_it_two_first);
                  this->m_label_scores.push_back(results.second);
                  this->m_score_index_map[label_signature] = this->s_num_label_scores++;

                  //update the overall weighted lRMSD
                  chain_pair_lrmsd += (results.first * results.second * results.second);
                  total_aligned += results.first;
                }
              //record the weighted lrmsd for the current chain comparison
              double weighted_lrmsd = std::sqrt(chain_pair_lrmsd / total_aligned);
              std::string signature = this->get_chain_comparison_signature(i, j, c_it_one->first, c_it_two->first);
              this->m_chain_scores.push_back(weighted_lrmsd);
              this->m_score_index_map[signature] = this->s_num_chain_scores++;
            }
        }
    };


    template <class ModuleTraits>
    std::pair<unsigned, double>
    T_Subdomain_comparator_module<ModuleTraits>::
    compare_structures(const Structure& struct_one, const Structure& struct_two)
    {
      if(struct_one.size() < 4 | struct_two.size() < 4)
        return std::make_pair(0, 0);

      std::vector<double> coord_one, coord_two;
      std::vector<Conformation> conformations;

      //if the sub domains are not comparable in size, we must align them
      if(struct_one.size() != struct_two.size())
        return this->align_and_compare_structures(struct_one, struct_two);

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
    align_and_compare_structures(const Structure& struct_one, const Structure& struct_two)
    {
      std::vector<double> coord_one, coord_two;
      std::vector<Conformation> conformations;
      Alignment_type alignment;

      //align the two subdomains
      m_aligner = new Molecular_aligner(struct_one, struct_two);
      m_aligner->align();

      alignment = m_aligner->get_alignment();

      if(alignment.size() < 4)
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
          *out = it->x();
          *out = it->y();
          *out = it->z();
        }
      return out;
    };

    template <class ModuleTraits>
    std::string
    T_Subdomain_comparator_module<ModuleTraits>::
    get_label_comparison_signature(std::string label, unsigned i, unsigned j, char chain_1, char chain_2)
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
    get_chain_comparison_signature(unsigned i, unsigned j, char chain_1, char chain_2)
    {
      std::stringstream ss;
      std::string protein_1 = this->m_proteins[i]->get_name();
      std::string protein_2 = this->m_proteins[j]->get_name();
      ss << protein_1 << protein_2 << chain_1 << chain_2;
      return ss.str();
    };


//     template <class ModuleTraits>
//     void 
//     T_Subdomain_comparator_module<ModuleTraits>::
//     add_to_distance_map(string label, double distance)
//     {
//       if(this->m_label_lrmsd_map.find(label) == this->m_label_lrmsd_map.end())
//         {
//           std::vector<double> lrmsds;
//           lrmsds.push_back(distance);
//           this->m_label_lrmsd_map[label] = lrmsds;
//         }
//       else
//         this->m_label_lrmsd_map[label].push_back(distance);
//     }

    // template <class ModuleTraits>
    // void
    // T_Subdomain_comparator_module<ModuleTraits>::
    // record_distance_in_file(double distance, string label, unsigned index, string partner_name)
    // {
    //   string filename;
    //   ofstream out; 
    //   if(this->m_label_filenames.find(label) == m_label_filenames.end())
    //     {
    //       filename = label;
    //       filename.append(".dist");
    //       this->m_label_filenames.insert(std::make_pair(label, filename));
    //       out.open(filename.c_str());

    //       //Its a new file so we must write the preamble
    //       out << "Names";
    //       for(unsigned i = 0; i < this->m_partner_names.size(); i++)
    //         out << "\t" << this->m_partner_names[i];
    //     }
    //   else
    //     {
    //       filename = this->m_label_filenames[label];
    //       out.open(filename.c_str(), ios_base::app);
    //     }
    //   if(index == 0) out << std::endl << partner_name;
    //   out << "\t" << setprecision(2) << fixed << distance;
    //   out.close();
    // };

    // template <class ModuleTraits>
    // template <class InputIterator, class OutputIterator>::
    // OutputIterator 
    // T_Subdomain_comparator_module<ModuleTraits>::
    // copy_structure(InputIterator begin, 
    //                InputIterator end, 
    //                OutputIterator out)
    // {
    //   for(InputIterator it = begin; it != end; it++)
    //     {
    //       *out = it->second;
    //     }
    //   return out;
    // };

    // template <class ModuleTraits>
    // template <class InputIterator, class OutputIterator>
    // OutputIterator 
    // T_Subdomain_comparator_module<ModuleTraits>::
    // copy_coordinates(InputIterator begin, 
    //                  InputIterator end, 
    //                  OutputIterator out)
    // {
    //   for(InputIterator it = begin; it != end; it++)
    //     {
    //       *out = it->x();
    //       *out = it->y();
    //       *out = it->z();
    //     }
    //   return out;
    // };


    // template <class ModuleTraits>
    // void
    // T_Subdomain_comparator_module<ModuleTraits>::
    // write_all_pymol_scripts()
    // {
    //   for(unsigned i = 0; i < this->m_partner_maps.size(); i++)
    //     write_pymol_script(i);
    // }

    // template <class ModuleTraits>
    // void
    // T_Subdomain_comparator_module<ModuleTraits>::
    // write_pymol_script(unsigned i)
    // {
    //   //SBL::IO::PyMOL_viewer* pymol_viewer;
    //   std::ofstream out; 
    //   std::stringstream ss_name;
    //   const Subdomains_map& structures = this->m_partner_maps[i]; 
    //   std::set<string> processed_labels;
    //   ss_name << this->m_partner_names[i] << "_script.pml";
    //   out.open(ss_name.str().c_str());
    //   //pymol_viewer = new SBL::IO::PyMOL_viewer(out);

    //   double min_median = 10;
    //   double max_median = 0;

    //   for(typename Subdomains_map::const_iterator it = structures.begin(); it != structures.end(); it++)
    //     {
    //       if(it->first.compare("A") == 0) continue;
    //       if(processed_labels.find(it->first) != processed_labels.end()) continue;

    //       std::cout << it->first << std::endl;
    //       std::stringstream ss_script;
    //       Structure structure;
    //       this->get_corresponding_structure(it->first, structures, structure);

    //       if(structure.empty()) continue;

    //       typename Structure::iterator s_it = structure.begin();
    //       ss_script << "select " << it->first << ", resi " << s_it->residue_sequence_number();
    //       s_it++;

    //       for( ;s_it != structure.end(); s_it++)
    //         ss_script << "+" << s_it->residue_sequence_number();

    //       ss_script << std::endl;

    //       std::vector<double> lrmsds = this->m_label_lrmsd_map[it->first];
    //       std::sort(lrmsds.begin(), lrmsds.end());
    //       std::cout << lrmsds.size() << std::endl;
    //       double median = lrmsds[lrmsds.size()/2];
    //       ss_script << "alter " << it->first << ", b=" << median << std::endl;

    //       out << ss_script.str() << std::endl;

    //       if(median < min_median)
    //         min_median = median;
    //       if(median > max_median)
    //         max_median = median;

    //       std::cout << it->first << " " << min_median << " " << max_median << std::endl;
    //       processed_labels.insert(it->first);
    //     }

    //   out << " spectrum b, blue_red, minimum=" << min_median << ", maximum=" << max_median << std::endl;

    //   out.close();
    // };

  }//end namesoace Modules
}//end namespace SBL

#endif
