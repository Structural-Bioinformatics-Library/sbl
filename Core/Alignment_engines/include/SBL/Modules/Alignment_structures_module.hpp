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
#define _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#define _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#define _SBL_IO_PYMOL_VIEWER_HPP_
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

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, class AlignerAlgorithm> class T_Alignment_structures_module;

    /**
       \sbl_add_module{Alignment_engine, T_Alignment_structures_module,
       Module which computes a pairwise alignment of two structures,
     
       }
    */


    template <class ModuleTraits,
	      class AlignerAlgorithm = SBL::CSB::T_Aligner_structure_apurva_wrapper<typename ModuleTraits::Structure> >
    class T_Alignment_structures_module : public SBL::Modules::Module_base
    {
  
      //Types
  
    public:
  
      typedef T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>      Self;
  
      typedef SBL::Modules::Module_base                                            Base;
  
      typedef AlignerAlgorithm                                                      Aligner_algorithm;
      
      typedef typename ModuleTraits::Structure                                     Structure;

      typedef typename ModuleTraits::FT                                            FT;

      typedef typename ModuleTraits::Molecular_distance                            Molecular_distance;
      
      //! \copydoc T_Alignment_engine
      typedef SBL::CSB::T_Alignment_engine_structures<Structure,
						      Aligner_algorithm,
						      FT,
						      Molecular_distance>          Alignment_engine;
  
      //! \copydoc T_Alignment_engine::Alignment_unit
      typedef typename Alignment_engine::Alignment_unit                            Structure_unit;

      //! \copydoc T_Alignment_engine::Alignment_type
      typedef typename Alignment_engine::Alignment_type                            Alignment_type;

      //! \copydoc T_Alignment_engine::Sequence_length_type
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

      // Outputs
  
      Alignment_type         m_alignment;

      // Engine

      Aligner_algorithm      m_algorithm;

      Alignment_engine*      m_engine;

      //Parameters
  
      //! Viewer type (pymol, vmd or none)
      static std::string          s_molecular_viewer_name;

      //! Type of length to consider for percentage computations
      static Sequence_length_type s_length_type;
  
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

      inline Alignment_type& get_alignment(void);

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

    private:
  
      // void recover_full_chain(const Particles_container& particles, Particles_container& full_chain);
  
  
      //! @}
  
    };//end class T_Alignment_structures_module

    //Implementation

    template <class ModuleTraits, class AlignerAlgorithm>
    std::string T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::s_molecular_viewer_name = "none";

    template <class ModuleTraits, class AlignerAlgorithm>
    typename T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Sequence_length_type
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::s_length_type = T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Alignment_engine::ALIGNMENT_SEQUENCE_LENGTH;

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class AlignerAlgorithm>
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    T_Alignment_structures_module(void)
      : Base(),
	m_struct_1(NULL),
	m_struct_2(NULL),
	m_alignment()
    {
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    T_Alignment_structures_module(const Self& other)
      : Base(),
	m_struct_1(NULL),
	m_struct_2(NULL),
	m_alignment(),
	m_algorithm(),
	m_engine(NULL)
    {
    }

    //! \endcond

    template <class ModuleTraits, class AlignerAlgorithm>
    typename T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Structure*&
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    get_first_structure(void)
    {
      return this->m_struct_1;
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    typename T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Structure*&
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    get_second_structure(void)
    {
      return this->m_struct_2;
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    typename T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Alignment_type&
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    get_alignment(void)
    {
      return this->m_alignment;
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    const typename T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Alignment_type&
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    get_alignment(void)const
    {
      return this->m_alignment;
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    typename T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Aligner_algorithm&
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    get_aligner_algorithm(void)
    {
      return this->m_algorithm;
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    const typename T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Aligner_algorithm&
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    get_aligner_algorithm(void)const
    {
      return this->m_algorithm;
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    typename T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Alignment_engine&
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    get_alignment_engine(void)
    {
      return *this->m_engine;
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    const typename T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::Alignment_engine&
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    get_alignment_engine(void)const
    {
      return *this->m_engine;
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    void
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    run(unsigned verbose, std::ostream& out)
    {
      if(this->m_engine != NULL)
	delete this->m_engine;
      this->m_engine = new Alignment_engine(*this->m_struct_1, *this->m_struct_2, this->m_algorithm);
      this->m_engine->align();
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    bool
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    is_runnable(void)const
    {
      return (this->m_struct_1 != NULL && this->m_struct_2 != NULL);
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    void
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    statistics(std::ostream& out)
    {
      this->m_engine->statistics(out, Self::s_length_type);
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>*
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    std::string
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    get_name(void)const
    {
      return "SBL::Modules::T_Alignment_structures_module";
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    boost::program_options::options_description
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    add_options(void)const
    {
      boost::program_options::options_description options("Alignment Engine");
      options.add_options()
	("alignment-viewer", 
	 boost::program_options::value<string>(&Self::s_molecular_viewer_name), 
	 "Which program should be used to show the results (vmd, pymol or none)")
	("percentage-length-type", 
	 boost::program_options::value<Sequence_length_type>(&Self::s_length_type), 
	 "Length type used for computing identity and similarity scores : alignment (default), smallest, largest or mean");

      return options;
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    bool
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits, class AlignerAlgorithm>
    void
    T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    report(const std::string& prefix)
    {
    }

    // template<class ModuleTraits, class AlignerAlgorithm>
    // void 
    // T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    // recover_full_chain(const Particles_container& particles, Particles_container& full_chain)
    // {
    //   for(typename Particles_container::const_iterator it = particles.begin(); it != particles.end(); it++)
    //     {
    //       typename Molecular_system::Residue& res = 
    // 	const_cast<typename Molecular_system::Residue&>((*it)->residue());
    //       typename Molecular_system::Residue::Atoms_iterator a_it;
    //       for(a_it = res.atoms_begin(); a_it != res.atoms_end(); a_it++)
    // 	{
    // 	  //build the new particle and add it to the full chain
    // 	  Particle_type_ptr p(&*a_it);
    // 	  full_chain.push_back(p);
    // 	}
    //     }
    // }

    // template<class ModuleTraits, class AlignerAlgorithm>
    // void 
    // T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    // write_pymol_script(const std::string& filename)
    // {
    //   std::ofstream out;
    //   SBL::IO::PyMOL_viewer* pymol_viewer;
    //   Particles_container full_chain_one, full_chain_two;
  
    //   // int last_index, first_index;
    //   std::stringstream ss1, ss2;
    //   typename Alignment_type::iterator it = m_alignment.begin();
    //   boost::filesystem::path path_one(m_file_name_one);
    //   boost::filesystem::path path_two(m_file_name_two);

    //   recover_full_chain(m_particles_one, full_chain_one);
    //   recover_full_chain(m_particles_two, full_chain_two);

    //   out.open(filename.c_str());
    //   pymol_viewer = new SBL::IO::PyMOL_viewer(out);
    //   //pymol_viewer->set_cloning(true);
    //   *pymol_viewer << std::make_pair("Particles 1", std::make_pair(full_chain_one.begin(), full_chain_one.end()));
    //   *pymol_viewer << std::make_pair("Particles 2", std::make_pair(full_chain_two.begin(), full_chain_two.end()));
    //   *pymol_viewer << "cmd.select(\"sele\" , \"chain " << m_chain_one << " and " << path_one.stem().string() << " or " 
    // 		<< "chain " << m_chain_two << " and " << path_two.stem().string() << "\")\n"  
    //                 << "cmd.remove(\"!sele\")\n";
    //   ss1 << it->first;
    //   ss2 << it->second;
    //   it++;
    //   for(; it != m_alignment.end(); it++)
    //     {
    //       ss1 << "+" << it->first;
    //       ss2 << "+" << it->second;
    //     }
    //   *pymol_viewer << "cmd.remove(\"not (alt ''+A)\")";
    //   *pymol_viewer << "cmd.alter(\"all\", \"alt=''\")";
    //   *pymol_viewer << "cmd.select(\"alignment_atoms_A\", \"" << path_one.stem().string() << "///" << ss1.str() << "/CA" << "\")\n";
    //   *pymol_viewer << "cmd.select(\"alignment_atoms_B\", \"" << path_two.stem().string() << "///" << ss2.str() << "/CA" << "\")\n";
    //   *pymol_viewer << "cmd.select(\"motif_A\", \"" << path_one.stem().string() << "///" << ss1.str() << "/\")\n";
    //   *pymol_viewer << "cmd.select(\"motif_B\", \"" << path_two.stem().string() << "///" << ss2.str() << "/\")\n";
    //   *pymol_viewer << "cmd.pair_fit(\"alignment_atoms_A\", \"alignment_atoms_B\")\n";
    //   *pymol_viewer << "cmd.hide(\"lines\", \"all\")\n";
    //   *pymol_viewer << "cmd.show(\"cartoon\", \"all\")\n";
    //   *pymol_viewer << "cmd.color(\"wheat\",\"" << path_one.stem().string() << "\")\n";
    //   *pymol_viewer << "cmd.color(\"grey\",\"" << path_two.stem().string() << "\")\n";
    //   *pymol_viewer << "cmd.color(\"ruby\",\"alignment_atoms_A\")\n";
    //   *pymol_viewer << "cmd.color(\"skyblue\",\"alignment_atoms_B\")\n";
    //   *pymol_viewer << "cmd.show(\"spheres\",\"alignment_atoms_A\")\n";
    //   *pymol_viewer << "cmd.show(\"spheres\",\"alignment_atoms_B\")\n";
    //   *pymol_viewer << "cmd.set(\"seq_view\", \"on\")\n";
    //   delete pymol_viewer;
    //   out.close();
    // }

    // template<class ModuleTraits, class AlignerAlgorithm>
    // template <class Archive>
    // void 
    // T_Alignment_structures_module<ModuleTraits, AlignerAlgorithm>::
    // serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    // {
    //   std::list<string> domains_one, domains_two;
    //   std::list<Particle_type_ptr> atoms_one, atoms_two, temp_atoms_one, temp_atoms_two;
    //   create_domains_list(domains_one, m_particles_one);
    //   create_domains_list(domains_two, m_particles_two);

    //   get_alignment_atoms_one(atoms_one);
    //   get_alignment_atoms_two(atoms_two);
  
    //   ar & boost::serialization::make_nvp("first_motif_atoms", atoms_one);
    //   ar & boost::serialization::make_nvp("first_motif_domains", domains_one);
    //   ar & boost::serialization::make_nvp("first_motif_number_cc", m_num_cc_one);
    //   ar & boost::serialization::make_nvp("second_motif_atoms", atoms_two);
    //   ar & boost::serialization::make_nvp("second_motif_domains", domains_two);
    //   ar & boost::serialization::make_nvp("second_motif_number_cc", m_num_cc_two);
    //   ar & boost::serialization::make_nvp("alignment_size", this->m_alignment_size);
    //   ar & boost::serialization::make_nvp("lrmsd", this->m_alignment_lRMSD);
    //   ar & boost::serialization::make_nvp("drmsd", this->m_distance_RMSD);
    // }
    
  }//end namespace Modules
}//end namespace SBL

#endif

