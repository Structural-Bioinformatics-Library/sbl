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

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SET_HPP_
#include <boost/serialization/set.hpp>
#endif

#include <regex>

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
      typedef typename Module_traits::Structure                            Structure;

      //! \brief Builds the motif graph and computes the combined motif lRMSD
      typedef typename ModuleTraits::Motif_distance_computer               Motif_distance_computer;

      //! brief A pair of structural motifs
      typedef std::pair<Structure*, Structure*>                            Motif_pairing;

      //! brief To serialize the results
      typedef boost::archive::xml_oarchive                                 Archive_type;
  
    private:

      //!The structures
      Structure*                                                           m_struct_1;
      Structure*                                                           m_struct_2;

      //! The motif distance computer
      Motif_distance_computer                                              m_motif_distance_computer;

      //! The motif distance
      double                                                               m_motif_distance;

      //! All the motifs found 
      std::vector<Motif_pairing>                                           m_structural_motifs;

      static std::string                                                   s_motif_filename;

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

      //! \brief Add the pair of motifs  in the motif graph (as defined in the user manual)
      inline void add_motif_pair(Motif_pairing pair) {this->m_structural_motifs.push_back(pair); };

      inline Structure*& get_first_structure() {return this->m_struct_1; };

      inline Structure*& get_second_structure() {return this->m_struct_2; };

      inline void load_motifs_from_file();

      //! @}
      //! \name Output Accessors
      //! @{

      //! \brief Return the so called combined motif lRMSD (as defined in the user manual)
      inline double get_combined_motif_lRMSD() {return this->m_motif_distance; };

      //! Return the number of components in the motif graph
      inline unsigned get_num_components() {return this->m_motif_distance_computer.get_num_components(); };

      //! Return all the motifs
      template <class OutputIterator>
      inline void get_all_motifs(OutputIterator out);

      //! Return the component motifs
      template <class OutputIterator>
      inline void get_component_motifs(unsigned i, OutputIterator out);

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

      //! \copydoc SBL::Modules::Module_base::serialize
      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);

      //! @}

    };//end class T_Motif_distance_computer_module

    //Implementation

    template <class ModuleTraits>
    std::string T_Motif_distance_computer_module<ModuleTraits>::s_motif_filename = "";

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    T_Motif_distance_computer_module<ModuleTraits>::
    T_Motif_distance_computer_module(void)
      : Base()
    {
    };

    template <class ModuleTraits>
    T_Motif_distance_computer_module<ModuleTraits>::
    T_Motif_distance_computer_module(const Self& other)
      : Base()
    {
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
      for(typename std::vector<Motif_pairing>::iterator it = this->m_structural_motifs.begin();
          it != this->m_structural_motifs.end();
          it++)
        this->m_motif_distance_computer.add_structural_motif(it->first, it->second);

      this->m_motif_distance = this->m_motif_distance_computer.compute_distance();
    };

    template <class ModuleTraits>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      std::cout << "Number of structural motifs: " << this->m_structural_motifs.size() << std::endl;
      std::cout << "Number of motif graph components: " << this->m_motif_distance_computer.get_num_components() << std::endl;
      std::cout << "Flexible lRMSD: " << this->m_motif_distance << std::endl;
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
    template <class OutputIterator>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    get_all_motifs(OutputIterator out)
    {
      //these maps are required to get the position in the structure from the residue sequence number of
      //a residue. 
      std::map<unsigned, unsigned> resid_to_index_map_1, resid_to_index_map_2;

      for(std::size_t i = 0; i < this->m_struct_1->size(); i++)
        resid_to_index_map_1[(*this->m_struct_1)[i].residue_sequence_number()] = i;

      for(std::size_t j = 0; j < this->m_struct_2->size(); j++)
        resid_to_index_map_2[(*this->m_struct_2)[j].residue_sequence_number()] = j;
      
      for(typename std::vector<Motif_pairing>::iterator it = this->m_structural_motifs.begin();
          it != this->m_structural_motifs.end();
          it++)
        {
          std::vector<std::pair<int, int> > motif;
          for(std::size_t i = 0; i < (it->first)->size(); i++)
            {
              std::pair<int, int> aligned_pair = std::make_pair(resid_to_index_map_1[(*it->first)[i].residue_sequence_number()], resid_to_index_map_2[(*it->second)[i].residue_sequence_number()]);
              motif.push_back(aligned_pair);
            }
          *out = motif;
        }
    };

    template <class ModuleTraits>
    template <class OutputIterator>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    get_component_motifs(unsigned i, OutputIterator out)
    {
      //these maps are required to get the position in the structure from the residue sequence number of
      //a residue. 
      std::map<unsigned, unsigned> resid_to_index_map_1, resid_to_index_map_2;

      for(std::size_t i = 0; i < this->m_struct_1->size(); i++)
        resid_to_index_map_1[(*this->m_struct_1)[i].residue_sequence_number()] = i;

      for(std::size_t j = 0; j < this->m_struct_2->size(); j++)
        resid_to_index_map_2[(*this->m_struct_2)[j].residue_sequence_number()] = j;

      std::vector<Motif_pairing> component_motifs;
      this->m_motif_distance_computer.get_component_motifs(i, std::back_inserter(component_motifs));

      for(typename std::vector<Motif_pairing>::iterator it = component_motifs.begin();
          it != component_motifs.end();
          it++)
        {
          std::vector<std::pair<int, int> > motif;
          for(std::size_t i = 0; i < (it->first)->size(); i++)
            {
              std::pair<int, int> aligned_pair = std::make_pair(resid_to_index_map_1[(*it->first)[i].residue_sequence_number()], resid_to_index_map_2[(*it->second)[i].residue_sequence_number()]);
              motif.push_back(aligned_pair);
            }
          *out = motif;
        }
    };

    template <class ModuleTraits>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    load_motifs_from_file(void)
    {
      if(this->s_motif_filename.compare("") == 0)
        {
          std::cout << "Provide a motif file for computation... " << std::endl;
          std::exit(0);
        }

      std::map<unsigned, unsigned> res_id_to_index_map_one;
      std::map<unsigned, unsigned> res_id_to_index_map_two;

      //maps to keep track of resid -> index in structure
      for(std::size_t i = 0; i < this->m_struct_1->size(); i++)
        {
          res_id_to_index_map_one[(*this->m_struct_1)[i].residue_sequence_number()] = i;
          //std::cout << (*this->m_struct_1)[i].residue_sequence_number() << " " << i << std::endl;
        }
      for(std::size_t i = 0; i < this->m_struct_2->size(); i++)
        {
          res_id_to_index_map_two[(*this->m_struct_2)[i].residue_sequence_number()] = i;
          //std::cout << (*this->m_struct_2)[i].residue_sequence_number() << " " << i << std::endl;
        }
        

      std::ifstream motif_file(this->s_motif_filename.c_str());
      std::string line;
      std::regex motif_id("\\w*\\d+");
      std::regex alignment_pair_line("\\d+\\s+\\d+");
      while(std::getline(motif_file, line))
        {
          //each time we encounter a motif id, we create a new motif
          if(std::regex_match(line, motif_id))
            this->m_structural_motifs.push_back(std::make_pair(new Structure(), new Structure()));
          // if we encounter a alignment pair, we add the residues to the current motif
          else if(std::regex_match(line, alignment_pair_line))
            {
              std::stringstream ss(line);
              unsigned i, j;
              ss >> i;
              ss >> j;
              (*this->m_structural_motifs.back().first).push_back((*this->m_struct_1)[res_id_to_index_map_one.at(i)]);
              (*this->m_structural_motifs.back().second).push_back((*this->m_struct_2)[res_id_to_index_map_two.at(j)]);
            }
        }
      motif_file.close();
    };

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
      std::ofstream out((prefix + "motif_graph.xml").c_str());

      { // To make sure the archive closes
        Archive_type ar(out);
        ar & boost::serialization::make_nvp("combined_lrmsd_module", *this);
      }// To make sure the archive closes

      out.close();
    };

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Motif_distance_computer_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Motif lRMSD computer");
      options.add_options()
        ("motif-file", 
         boost::program_options::value<std::string>(&Self::s_motif_filename), 
         "A file containing a list of structural motifs");
      return options;
    };

    template <class ModuleTraits>
    template <class Archive>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("combined_lrmsd", this->m_motif_distance);
      ar & boost::serialization::make_nvp("motif_graph", this->m_motif_distance_computer);
    };

  }//end namespace Modules

}//end namespace SBL

#endif
