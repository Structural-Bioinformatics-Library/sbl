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
#ifndef _ITERATIVE_ALIGNMENT_MODULE_HPP_
#define _ITERATIVE_ALIGNMENT_MODULE_HPP_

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

#ifndef _SBL_MODULES_ALIGNMENT_STRUCTURES_MODULE_HPP_
#include <SBL/Modules/Alignment_structures_module.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Iterative_alignment_module;

    /**
       \sbl_add_module{Structural_motifs, T_Iterative_alignment_module,
       Undefined.,
       Undefined
       }
    */
    template <class ModuleTraits>
    class T_Iterative_alignment_module :
      public SBL::Modules::T_Alignment_structures_module<ModuleTraits, typename ModuleTraits::Iterative_aligner_engine>
    {

      //Types

    public:

      typedef T_Iterative_alignment_module<ModuleTraits>                                          Self;

      typedef typename ModuleTraits::Iterative_aligner_engine                                     Iterative_aligner_engine;

      typedef typename Iterative_aligner_engine::Alignment_type                                   Alignment_type;

      typedef typename ModuleTraits::Shelf                                                        Shelf;

      typedef SBL::Modules::T_Alignment_structures_module<ModuleTraits, Iterative_aligner_engine> Base;

      typedef typename Base::Aligner_algorithm::Seed_type                                         Seed_type;

      typedef typename Base::Aligner_algorithm::Seeder                                            Seeder;





    private:

      std::vector<Seed_type> m_seeds;

      static Shelf*          s_shelf;

      static unsigned        s_current_alignment;

      //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
  
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Iterative_alignment_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Iterative_alignment_module(const Self& other);
  
      //! \endcond
  
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);

      inline std::vector<Seed_type>& get_seeds() {return this->m_seeds; };

      inline void report(const std::string& prefix);

      inline void write_pymol_script(const std::string& filename);

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() const;

      //! Return the shelf
      static inline Shelf*& get_shelf(){return Self::s_shelf; };

      // //! \copydoc SBL::Modules::Module_base::get_name
      // inline std::string get_name(void)const;
  
    };//end class T_Iterative_alignment_module

    //Implementation

    template <class ModuleTraits>
    typename T_Iterative_alignment_module<ModuleTraits>::Shelf*
    T_Iterative_alignment_module<ModuleTraits>::s_shelf;

    template <class ModuleTraits>
    unsigned
    T_Iterative_alignment_module<ModuleTraits>::s_current_alignment = 1;
    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    T_Iterative_alignment_module<ModuleTraits>::
    T_Iterative_alignment_module(void)
      : Base()
    {
    }

    template <class ModuleTraits>
    T_Iterative_alignment_module<ModuleTraits>::
    T_Iterative_alignment_module(const Self& other)
      : Base()
    {
    }

    //! \endcond

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Iterative_alignment_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description program_options("Iterative alignment");
      Base::Aligner_algorithm::add_options(program_options);
      return program_options;
    }

    template <class ModuleTraits>
    void
    T_Iterative_alignment_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {

      //Initialize the seeder with the current seeds
      //this->get_aligner_algorithm().get_seeder() = new Seeder();
      this->get_aligner_algorithm().get_seeder().get_seeds() = this->m_seeds;

      //Initialize the engine
      this->initialize_engine();

      //Align
      this->get_alignment_engine()->align();
    }

    template <class ModuleTraits>
    void
    T_Iterative_alignment_module<ModuleTraits>::
    report(const std::string& prefix)
    { std::stringstream sstream;
      sstream << prefix << Self::s_current_alignment++ << "_iterative"; 
      Base::report(sstream.str());
      sstream << "_alignment.py";
      this->write_pymol_script(sstream.str());
    };

    template<class ModuleTraits>
    void
    T_Iterative_alignment_module<ModuleTraits>::
    write_pymol_script(const std::string& filename)
    {
      std::ofstream out;
      SBL::IO::PyMOL_viewer* pymol_viewer;
      Alignment_type alignment = this->get_alignment_engine()->get_alignment();

      std::stringstream ss1, ss2;
      typename Alignment_type::iterator it = alignment.begin();
      boost::filesystem::path path_one(Self::s_shelf->file_name_one);
      boost::filesystem::path path_two(Self::s_shelf->file_name_two);

      out.open(filename.c_str());
      pymol_viewer = new SBL::IO::PyMOL_viewer(out);

      //load the pdb files
      *pymol_viewer << "cmd.load(\"" << boost::filesystem::canonical(path_one).string() << "\")\n";
      *pymol_viewer << "cmd.load(\"" << boost::filesystem::canonical(path_two).string() << "\")\n"; 
      //give correct radiuses to atoms
      *pymol_viewer << std::make_pair("Particles 1", std::make_pair(this->get_first_structure()->begin(), this->get_first_structure()->end()));
      *pymol_viewer << std::make_pair("Particles 2", std::make_pair(this->get_second_structure()->begin(), this->get_second_structure()->end()));

      //select the correct chains
      *pymol_viewer << "cmd.select(\"sele\" , \"chain " << Self::s_shelf->chain_one << " and " << path_one.stem().string() << " or "
		    << "chain " << Self::s_shelf->chain_two << " and " << path_two.stem().string() << "\")\n"  
		    << "cmd.remove(\"!sele\")\n";

      //record alignment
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

      //select atoms for alignment only CA
      *pymol_viewer << "cmd.select(\"alignment_atoms_A\", \"" << path_one.stem().string() << "///" << ss1.str() << "/CA" << "\")\n";
      *pymol_viewer << "cmd.select(\"alignment_atoms_B\", \"" << path_two.stem().string() << "///" << ss2.str() << "/CA" << "\")\n";

      //select all atoms from alignment residues
      *pymol_viewer << "cmd.select(\"motif_A\", \"" << path_one.stem().string() << "///" << ss1.str() << "/\")\n";
      *pymol_viewer << "cmd.select(\"motif_B\", \"" << path_two.stem().string() << "///" << ss2.str() << "/\")\n";

      //align
      *pymol_viewer << "cmd.pair_fit(\"alignment_atoms_A\", \"alignment_atoms_B\")\n";

      //set colors and visualization parameters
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
    }


  }//end namespace Modules
}//end namespace SBL

#endif

