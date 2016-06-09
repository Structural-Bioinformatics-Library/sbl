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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Simon Marillet <simon.marillet@inria.fr>
//                
//                
#ifndef _ALIGNMENT_SEQUENCES_MODULE_HPP_
#define _ALIGNMENT_SEQUENCES_MODULE_HPP_

/**
   \file Alignment_sequences_module.hpp

   \brief Module for aligning two sequences.

   \author Frederic Cazals, Tom Dreyfus and Simon Marillet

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

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_SEQUENCES_SEQAN_HPP_
#include <SBL/CSB/Alignment_engine_sequences_seqan.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, class AlignmentEngineSequences> class T_Alignment_sequences_module;

    /**
       \sbl_add_module{Alignment_engines, T_Alignment_sequences_module,
       Module which computes a pairwise alignment of two sequences,
     
       }
    */


    template <class ModuleTraits,
	      class AlignmentEngineSequences = SBL::CSB::T_Alignment_engine_sequences_seqan<typename ModuleTraits::Sequence> >
    class T_Alignment_sequences_module : public SBL::Modules::Module_base
    {
  
      //Types
  
    public:
  
      typedef T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences> Self;
  
      typedef SBL::Modules::Module_base                                            Base;
      
      typedef typename ModuleTraits::Sequence                                      Sequence;

      typedef typename ModuleTraits::FT                                            FT;
      
      //! \copydoc SBL::CSB::T_Alignment_engine
      typedef AlignmentEngineSequences                                             Alignment_engine;
  
      //! \copydoc SBL::CSB::T_Alignment_engine_sequences_seqan::Aligner_algorithm   
      typedef typename  Alignment_engine::Aligner_algorithm                        Aligner_algorithm;
  
      //! \copydoc SBL::CSB::T_Alignment_engine::Alignment_unit
      typedef typename Alignment_engine::Alignment_unit                            Sequence_unit;

      //! \copydoc SBL::CSB::T_Alignment_engine::Alignment_type
      typedef typename Alignment_engine::Alignment_type                            Alignment_type;

      //! \copydoc SBL::CSB::T_Alignment_engine::Sequence_length_type
      typedef typename Alignment_engine::Sequence_length_type                      Sequence_length_type;
      
      //! @}
      //! \name Attributes
      //! @{
  
    private:

      // Inputs

      Sequence* m_seq_1;

      Sequence* m_seq_2;

      // Engine

      Aligner_algorithm    m_algorithm;

      Alignment_engine*    m_engine;

      //Parameters
  
      //! Viewer type (pymol, vmd or none)
      static std::string          s_molecular_viewer_name;

      //! Type of length to consider for percentage computations
      static Sequence_length_type s_length_type;

      //! Standard substitution matrix
      static SBL::CSB::Alignment_substitution_matrix_type s_matrix_type;
  
      //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
  
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Alignment_sequences_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Alignment_sequences_module(const Self& other);
  
      //! \endcond
  
      //! @}
      //! \name Input Accessors and modifiers
      //! @{

    public:

      inline Sequence*& get_first_sequence(void);

      inline Sequence*& get_second_sequence(void);

      inline const Alignment_type& get_alignment(void)const;

      inline Aligner_algorithm& get_aligner_algorithm(void);

      inline const Aligner_algorithm& get_aligner_algorithm(void)const; 

      inline Alignment_engine& get_alignment_engine(void);

      inline const Alignment_engine& get_alignment_engine(void)const; 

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
      inline void run(unsigned verbose, std::ostream& out);
  
      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;
  
      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() const;
  
      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;
  
      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;
  
      //! @}
      //! \name Optional Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;
  
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);
  
      //! @}
  
    };//end class T_Alignment_sequences_module

    //Implementation

    template <class ModuleTraits, class AlignmentEngineSequences>
    std::string T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::s_molecular_viewer_name = "none";

    template <class ModuleTraits, class AlignmentEngineSequences>
    typename T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::Sequence_length_type
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::s_length_type = T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::Alignment_engine::ALIGNMENT_SEQUENCE_LENGTH;
    
    template <class ModuleTraits, class AlignmentEngineSequences>
    SBL::CSB::Alignment_substitution_matrix_type
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::s_matrix_type = SBL::CSB::BLOSUM_62;

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class AlignmentEngineSequences>
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    T_Alignment_sequences_module(void)
      : Base(),
	m_seq_1(NULL),
	m_seq_2(NULL),
	m_algorithm(),
	m_engine(NULL)
    {
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    T_Alignment_sequences_module(const Self& other)
      : Base(),
	m_seq_1(NULL),
	m_seq_2(NULL),
	m_algorithm(),
	m_engine(NULL)
    {
    }

    //! \endcond

    template <class ModuleTraits, class AlignmentEngineSequences>
    typename T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::Sequence*&
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    get_first_sequence(void)
    {
      return this->m_seq_1;
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    typename T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::Sequence*&
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    get_second_sequence(void)
    {
      return this->m_seq_2;
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    const typename T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::Alignment_type&
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    get_alignment(void)const
    {
      return this->m_engine->get_alignment();
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    typename T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::Aligner_algorithm&
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    get_aligner_algorithm(void)
    {
      return this->m_algorithm;
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    const typename T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::Aligner_algorithm&
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    get_aligner_algorithm(void)const
    {
      return this->m_algorithm;
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    typename T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::Alignment_engine&
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    get_alignment_engine(void)
    {
      return *this->m_engine;
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    const typename T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::Alignment_engine&
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    get_alignment_engine(void)const
    {
      return *this->m_engine;
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    void
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    run(unsigned verbose, std::ostream& out)
    {
      if(this->m_engine != NULL)
	delete this->m_engine;
      this->m_engine = new Alignment_engine(*this->m_seq_1, *this->m_seq_2, this->m_algorithm);
      this->m_engine->set_standard_substitution_matrix(Self::s_matrix_type);
      this->m_engine->align();
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    bool
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    is_runnable(void)const
    {
      return (this->m_seq_1 != NULL && this->m_seq_2 != NULL);
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    void
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    statistics(std::ostream& out)
    {
      this->m_engine->statistics(out, Self::s_length_type);
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>*
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    std::string
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    get_name(void)const
    {
      return "SBL::Modules::T_Alignment_sequences_module";
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    boost::program_options::options_description
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    add_options(void)const
    {
      boost::program_options::options_description options("Alignment Engine");
      options.add_options()
	("substitution-matrix", 
	 boost::program_options::value<SBL::CSB::Alignment_substitution_matrix_type>(&Self::s_matrix_type), 
	 "One of the standard substitution matrix:\n-- blosum30\n-- blosum45\n-- blosum62 (default)\n-- blosum80\n-- pam40\n-- pam120\n-- pam200\n-- pam250\n-- vtml200")
	("alignment-viewer", 
	 boost::program_options::value<std::string>(&Self::s_molecular_viewer_name), 
	 "Which program should be used to show the results (vmd, pymol or none)")
	("percentage-length-type", 
	 boost::program_options::value<Sequence_length_type>(&Self::s_length_type), 
	 "Length type used for computing identity and similarity scores : alignment (default), smallest, largest or mean");

      return options;
    }

    template <class ModuleTraits, class AlignmentEngineSequences>
    bool
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }


    template <class ModuleTraits, class AlignmentEngineSequences>
    void
    T_Alignment_sequences_module<ModuleTraits, AlignmentEngineSequences>::
    report(const std::string& prefix)
    {
      //Dot graph
      std::ofstream dot_out((prefix + "_alignment.dot").c_str());
      this->m_engine->print_alignment(dot_out);
      dot_out.close();

      //Molecular viewers

      
      std::string f_name_vmd_1 = prefix + "_alignment_1.vmd";
      std::string f_name_vmd_2 = prefix + "_alignment_2.vmd";
      std::ofstream* vmd_out = NULL;
      SBL::IO::VMD_viewer* vmd_viewer = NULL;

      std::string f_name_pymol_1 = prefix + "_alignment_1.py";
      std::string f_name_pymol_2 = prefix + "_alignment_2.py";
      std::ofstream* pymol_out = NULL;
      SBL::IO::PyMOL_viewer* pymol_viewer = NULL;
      
      if(Self::s_molecular_viewer_name.compare("vmd") == 0)
	{
    	  vmd_out = new std::ofstream(f_name_vmd_1.c_str());
	  vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
	  vmd_viewer->set_cloning(true);
	  *vmd_viewer << std::make_pair("Sequence_1", std::make_pair(this->m_seq_1->begin(), this->m_seq_1->end()));
	  delete vmd_viewer;
	  delete vmd_out;
	  
    	  vmd_out = new std::ofstream(f_name_vmd_2.c_str());
	  vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
	  vmd_viewer->set_cloning(true);
	  *vmd_viewer << std::make_pair("Sequence_2", std::make_pair(this->m_seq_2->begin(), this->m_seq_2->end()));
	  delete vmd_viewer;
	  delete vmd_out;	  
	}
      else if(Self::s_molecular_viewer_name.compare("pymol") == 0)
	{
    	  pymol_out = new std::ofstream(f_name_pymol_1.c_str());
	  pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
	  pymol_viewer->set_cloning(true);
	  *pymol_viewer << std::make_pair("Sequence_1", std::make_pair(this->m_seq_1->begin(), this->m_seq_1->end()));
	  delete pymol_viewer;
	  delete pymol_out;
	  
    	  pymol_out = new std::ofstream(f_name_pymol_2.c_str());
	  pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
	  pymol_viewer->set_cloning(true);
	  *pymol_viewer << std::make_pair("Sequence_2", std::make_pair(this->m_seq_2->begin(), this->m_seq_2->end()));
	  delete pymol_viewer;
	  delete pymol_out;
	}        
    }
    
  }//end namespace Modules
}//end namespace SBL

#endif

