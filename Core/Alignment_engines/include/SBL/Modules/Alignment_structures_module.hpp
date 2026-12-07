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
#ifndef _ALIGNMENT_STRUCTURES_MODULE_HPP_
#define _ALIGNMENT_STRUCTURES_MODULE_HPP_

/**
   \file Alignment_structures_module.hpp

   \brief Module for aligning two structures.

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

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#include <SBL/IO/ChimeraX_viewer.hpp>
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

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, class AlignmentEngineStructures> class T_Alignment_structures_module;

    /**
       \sbl_add_module{Alignment_engines, T_Alignment_structures_module,
       Module which computes a pairwise alignment of two structures,
       Module which computes a pairwise alignment of two structures. 
       }
    */


    template <class ModuleTraits,
              class AlignmentEngineStructures = SBL::CSB::T_Alignment_engine_structures_apurva
              <typename ModuleTraits::Structure,
               typename ModuleTraits::FT,
               typename ModuleTraits::Molecular_distance> >
    class T_Alignment_structures_module : public SBL::Modules::Module_base
    {
  
      //Types
  
    public:
  
      typedef T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>      Self;
  
      typedef SBL::Modules::Module_base                                            Base;
      
      typedef typename ModuleTraits::Structure                                     Structure;

      typedef typename ModuleTraits::FT                                            FT;

      typedef typename ModuleTraits::Molecular_distance                            Molecular_distance;
      
      //! \copydoc SBL::CSB::T_Alignment_engine_structures
      typedef AlignmentEngineStructures                                            Alignment_engine;
  
  
      //! \copydoc SBL::CSB::T_Alignment_engine::Aligner_algorithm   
      typedef typename  Alignment_engine::Aligner_algorithm                        Aligner_algorithm;
      
      //! \copydoc SBL::CSB::T_Alignment_engine::Alignment_unit
      typedef typename Alignment_engine::Alignment_unit                            Structure_unit;

      //! \copydoc SBL::CSB::T_Alignment_engine::Alignment_type
      typedef typename Alignment_engine::Alignment_type                            Alignment_type;

      //! \copydoc SBL::CSB::T_Alignment_engine::Sequence_length_type
      typedef typename Alignment_engine::Sequence_length_type                      Sequence_length_type;
  
      //! \name Traits Requirements
      //! @{
  
    public:

      //! @}
      //! \name Attributes
      //! @{
  
    private:

      // Inputs

      Structure* m_struct_1;

      Structure* m_struct_2;

      // Engine
      // Aligner_algorithm      m_algorithm; // xfc: set in Alignment_engine !
      Alignment_engine*      m_engine;

      // Optional outputs

      //In case the user wishes to load a pre-computed alignment
      Alignment_type         m_alignment;

      //Parameters
  
      //! Viewer type (pymol, vmd or none)
      static std::string          s_molecular_viewer_name;

      //! Type of length to consider for percentage computations
      static Sequence_length_type s_length_type;

      //! Standard substitution matrix
      static SBL::CSB::Alignment_substitution_matrix_type s_matrix_type;

      //! Filename to load a precomputed alignment
      static std::string                                   s_align_filename;
  
      //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
  
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Alignment_structures_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Alignment_structures_module(const Self& other);
  
      //! \endcond
  
      //! @}
      //! \name Input Accessors and modifiers
      //! @{

    public:

      inline Structure*& get_first_structure(void);

      inline Structure*& get_second_structure(void);

      inline const Alignment_type& get_alignment(void)const;

      inline Aligner_algorithm& get_aligner_algorithm(void);

      inline const Aligner_algorithm& get_aligner_algorithm(void)const; 

      inline Alignment_engine*& get_alignment_engine(void);

      inline const Alignment_engine* get_alignment_engine(void)const; 

      inline void initialize_engine(void);

      static inline SBL::CSB::Alignment_substitution_matrix_type& get_substition_matrix_type(void) {return Self::s_matrix_type; };

      static inline string& get_alignment_viewer_name(void) {return Self::s_molecular_viewer_name; };

      static inline Sequence_length_type& get_percentage_length_type(void) {return Self::s_length_type; };

      //! @}
      //! \name Printers
      //! @{ 

    public:

      // //! Write a PyMol script
      // void write_pymol_script(const std::string& filename);

      // //! Serialize
      // template <class Archive>
      // void serialize(Archive& ar, const unsigned BOOST_PFTO int version);
  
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

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() override;
  
      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;
  
      //! @}
      //! \name Optional Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;
  
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;
 
  
      //! @}

    private:

      inline void load_alignment();

    };//end class T_Alignment_structures_module

    //Implementation

    template <class ModuleTraits, class AlignmentEngineStructures>
    std::string T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::s_molecular_viewer_name = "none";

    template <class ModuleTraits, class AlignmentEngineStructures>
    typename T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::Sequence_length_type
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::s_length_type = T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::Alignment_engine::ALIGNMENT_SEQUENCE_LENGTH;
    
    template <class ModuleTraits, class AlignmentEngineStructures>
    SBL::CSB::Alignment_substitution_matrix_type
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::s_matrix_type = SBL::CSB::BLOSUM_62;

    template <class ModuleTraits, class AlignmentEngineStructures>
    std::string T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::s_align_filename = "";


    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class AlignmentEngineStructures>
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    T_Alignment_structures_module(void)
      : Base(),
        m_struct_1(NULL),
        m_struct_2(NULL),
        // m_algorithm(),
        m_engine(NULL)
    {
    }
    
    template <class ModuleTraits, class AlignmentEngineStructures>
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    T_Alignment_structures_module(const Self& other)
      : Base(),
        m_struct_1(NULL),
        m_struct_2(NULL),
        // m_algorithm(),
        m_engine(NULL)
    {
    }
    
    //! \endcond

    template <class ModuleTraits, class AlignmentEngineStructures>
    typename T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::Structure*&
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    get_first_structure(void)
    {
      return this->m_struct_1;
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    typename T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::Structure*&
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    get_second_structure(void)
    {
      return this->m_struct_2;
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    const typename T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::Alignment_type&
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    get_alignment(void)const
    {
      return this->m_engine->get_alignment();
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    typename T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::Aligner_algorithm&
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    get_aligner_algorithm(void)
    {
      // return this->m_algorithm;
      return this->m_engine->get_aligner();
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    const typename T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::Aligner_algorithm&
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    get_aligner_algorithm(void)const
    {
      // return this->m_algorithm;
      return this->m_engine->get_aligner();
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    typename T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::Alignment_engine*&
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    get_alignment_engine(void)
    {
      return this->m_engine;
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    const typename T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::Alignment_engine*
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    get_alignment_engine(void)const
    {
      return this->m_engine;
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    void
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    initialize_engine(void)
    {
      if(this->m_engine != NULL)
        delete this->m_engine;
      Aligner_algorithm      useless_algo;
      // this->m_engine = new Alignment_engine(*this->m_struct_1, *this->m_struct_2, this->m_algorithm);
      this->m_engine = new Alignment_engine(*this->m_struct_1, *this->m_struct_2, useless_algo);

      this->m_engine->set_standard_substitution_matrix(Self::s_matrix_type);
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    void
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    run(unsigned verbose, std::ostream& out)
    {
      this->initialize_engine();
      if(std::strcmp(this->s_align_filename.c_str(), "") != 0)
        {
          this->load_alignment();
          this->m_engine->get_alignment() = this->m_alignment;
          this->m_engine->get_score() = 0;
        }
      else
        this->m_engine->align(verbose, out);
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    bool
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    is_runnable(void)const
    {
      return (this->m_struct_1 != NULL && this->m_struct_2 != NULL);
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    void
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    statistics(std::ostream& out)
    {
      this->m_engine->statistics(out, Self::s_length_type);
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    std::string
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    get_name(void)const
    {
      return "SBL::Modules::T_Alignment_structures_module";
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    boost::program_options::options_description
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    add_options(void)
    {
      boost::program_options::options_description options("Alignment Engine");
      options.add_options()
        ("substitution-matrix", 
         boost::program_options::value<SBL::CSB::Alignment_substitution_matrix_type>(&Self::s_matrix_type), 
         "One of the standard substitution matrix:\n-- blosum30\n-- blosum45\n-- blosum62 (default)\n-- blosum80\n-- pam40\n-- pam120\n-- pam200\n-- pam250\n-- vtml200")
        ("alignment-viewer", 
         boost::program_options::value<string>(&Self::s_molecular_viewer_name), 
         "Which program should be used to show the results (vmd, pymol, chimerax or none)")
        ("percentage-length-type", 
         boost::program_options::value<Sequence_length_type>(&Self::s_length_type), 
         "Length type used for computing identity and similarity scores : alignment (default), smallest, largest or mean")
        ("alignment-file",
         boost::program_options::value<std::string>(&Self::s_align_filename), 
         "File containing a pre-computed alignment");
      Aligner_algorithm::add_options(options);
      return options;
    }
    
    template <class ModuleTraits, class AlignmentEngineStructures>
    bool
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }
    
    template <class ModuleTraits, class AlignmentEngineStructures>
    void
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    report(const std::string& prefix)
    {
      //Dot graph
      std::ofstream dot_out((prefix + "_alignment.dot").c_str());
      this->m_engine->print_alignment_dot(dot_out);
      dot_out.close();
      
      // TXT alignment
      // xfc, nov 2023: added when polishing Kpax
      std::ofstream txt_out((prefix + "_alignment.txt").c_str());
      this->m_engine->print_alignment_txt(txt_out);
      txt_out.close();
      
      // stats
      // xfc, nov 2023: added when polishing Kpax
      std::ofstream out_stats((prefix + "_statistics.txt").c_str());
      std::ofstream out_scores((prefix + "_scores.txt").c_str());
      //m_algorithm.write_statistics(out_stats, out_scores);
      m_engine->get_aligner().write_statistics(out_stats, out_scores);
      
      out_stats.close(); out_scores.close();
      
      //Molecular viewers
      std::string f_name_vmd_1 = prefix + "_alignment_1.vmd";
      std::string f_name_vmd_2 = prefix + "_alignment_2.vmd";
      std::ofstream* vmd_out = NULL;
      SBL::IO::VMD_viewer* vmd_viewer = NULL;

      std::string f_name_pymol_1 = prefix + "_alignment_1.py";
      std::string f_name_pymol_2 = prefix + "_alignment_2.py";
      std::ofstream* pymol_out = NULL;
      SBL::IO::PyMOL_viewer* pymol_viewer = NULL;

      std::string f_name_chimerax_1 = prefix + "_alignment_1_chimerax.py";
      std::string f_name_chimerax_2 = prefix + "_alignment_2_chimerax.py";
      std::ofstream* chimerax_out = NULL;
      SBL::IO::ChimeraX_viewer* chimerax_viewer = NULL;
      
      if(Self::s_molecular_viewer_name.compare("vmd") == 0)
        {
          vmd_out = new std::ofstream(f_name_vmd_1.c_str());
          vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
          vmd_viewer->set_cloning(true);
          *vmd_viewer << std::make_pair("Structure_1", std::make_pair(this->m_struct_1->begin(), this->m_struct_1->end()));
          delete vmd_viewer;
          delete vmd_out;
          
          vmd_out = new std::ofstream(f_name_vmd_2.c_str());
          vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
          vmd_viewer->set_cloning(true);
          *vmd_viewer << std::make_pair("Structure_2", std::make_pair(this->m_struct_2->begin(), this->m_struct_2->end()));
          delete vmd_viewer;
          delete vmd_out;	  
        }
      else if(Self::s_molecular_viewer_name.compare("pymol") == 0)
        {
          pymol_out = new std::ofstream(f_name_pymol_1.c_str());
          pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
          pymol_viewer->set_cloning(true);
          *pymol_viewer << std::make_pair("Structure_1", std::make_pair(this->m_struct_1->begin(), this->m_struct_1->end()));
          delete pymol_viewer;
          delete pymol_out;
          
          pymol_out = new std::ofstream(f_name_pymol_2.c_str());
          pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
          pymol_viewer->set_cloning(true);
          *pymol_viewer << std::make_pair("Structure_2", std::make_pair(this->m_struct_2->begin(), this->m_struct_2->end()));
          delete pymol_viewer;
          delete pymol_out;
        }
      else if(Self::s_molecular_viewer_name.compare("chimerax") == 0)
        {
          chimerax_out = new std::ofstream(f_name_chimerax_1.c_str());
          chimerax_viewer = new SBL::IO::ChimeraX_viewer(*chimerax_out);
          chimerax_viewer->set_cloning(true);
          *chimerax_viewer << std::make_pair("Structure_1", std::make_pair(this->m_struct_1->begin(), this->m_struct_1->end()));
          chimerax_viewer->finalize_molecule();
          delete chimerax_viewer;
          delete chimerax_out;
          
          chimerax_out = new std::ofstream(f_name_chimerax_2.c_str());
          chimerax_viewer = new SBL::IO::ChimeraX_viewer(*chimerax_out);
          chimerax_viewer->set_cloning(true);
          *chimerax_viewer << std::make_pair("Structure_2", std::make_pair(this->m_struct_2->begin(), this->m_struct_2->end()));
          chimerax_viewer->finalize_molecule();
          delete chimerax_viewer;
          delete chimerax_out;
        }      
    }

    template <class ModuleTraits, class AlignmentEngineStructures>
    void
    T_Alignment_structures_module<ModuleTraits, AlignmentEngineStructures>::
    load_alignment()
    {
      std::map<unsigned, unsigned> res_id_to_index_map_one;
      std::map<unsigned, unsigned> res_id_to_index_map_two;

      for(std::size_t i = 0; i < this->m_struct_1->size(); i++)
        res_id_to_index_map_one[(*this->m_struct_1)[i].residue_sequence_number()] = i;

      for(std::size_t i = 0; i < this->m_struct_2->size(); i++)
        res_id_to_index_map_two[(*this->m_struct_2)[i].residue_sequence_number()] = i;

      //read the file
      std::ifstream alignment_file(this->s_align_filename.c_str());
      std::string line;
      while(std::getline(alignment_file, line))
        {
          std::stringstream ss(line);
          unsigned i, j;
          ss >> i;
          ss >> j;
          this->m_alignment.push_back(std::make_pair(res_id_to_index_map_one.at(i), res_id_to_index_map_two.at(j)));
        }
      alignment_file.close();
    }

    
  }//end namespace Modules
}//end namespace SBL

#endif

