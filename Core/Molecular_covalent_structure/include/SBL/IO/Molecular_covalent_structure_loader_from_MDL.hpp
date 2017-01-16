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
//                
//                

#ifndef _SBL_MODELS_MOLECULAR_COVALENT_STRUCTURE_LOADER_FROM_MDL_HPP_
#define _SBL_MODELS_MOLECULAR_COVALENT_STRUCTURE_LOADER_FROM_MDL_HPP_

/** \file Molecular_covalent_structure_loader_from_MDL.hpp
   \brief Loader for covalent structures from MDL files.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_BUILDER_FOR_MOLECULES_HPP_
#include <SBL/CSB/Molecular_covalent_structure_builder_for_molecules.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class MolecularCovalentStructure>
    class T_Molecular_covalent_structure_loader_from_MDL;

    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure_loader_from_MDL,
       Loader for covalent structures from MDL files,

       Loader for covalent structures from MDL files.

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
       }
    */
    template <class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<> >
    class T_Molecular_covalent_structure_loader_from_MDL : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure> Self;

      typedef SBL::IO::Loader_base                                        Base;

    private:

      typedef typename MolecularCovalentStructure::Particle_info      Particle_info;
      
      typedef SBL::CSB::T_Particle_info_builder<Particle_info>        Info_builder;

      //! \name Attributes
      //! @{

    private:

      //! File names for mdl, one per conformations ensemble.
      static std::vector<std::string>                    s_mdl_file_names;
     
      //! Collection of loaded structures.
      std::vector<MolecularCovalentStructure>            m_structures;

      Info_builder                                       m_info_builder;
      
      //! @}
      //! \name Parameters
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

      //! Return the name of the input file when only one is given.
      inline const std::string& get_input_file_name(void)const;

      //! Return the name of the ith input file.
      inline const std::string& get_input_file_name(unsigned i)const;

      //! \brief Add manually the name of an input MDL file.
      static inline void add_input_file_name(const std::string& file_name);

      //! @}
      //! \name Access
      //! @{
    
    public:

      //! Number of loaded covalent structures.
      inline unsigned get_number_of_loaded_covalent_structures(void)const;

      //! ith covalent structure (const).
      inline const MolecularCovalentStructure& get_covalent_structure(unsigned i)const;

      //! ith covalent structure.
      inline MolecularCovalentStructure& get_covalent_structure(unsigned i);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline bool load(unsigned verbose = false, std::ostream& out = std::cout);

      inline std::string get_output_prefix(void)const;

      inline std::string get_name(void)const;

      inline bool check_options(std::string& message)const;

      //! @}
      //! \name Internal
      //! @{
    
    private:
      
      inline std::string get_output_prefix_from_mdl(const std::string& file_name)const;

      inline bool check_options(const std::string& file_name, std::string& message)const;

      inline bool load_covalent_structure_from_mdl(const std::string& mdl_file_name);
      
      inline void statistics(std::ostream& out);

      //! @}

    };//end class T_Molecular_covalent_structure_loader_from_MDL

    //Implementation

    template <class MolecularCovalentStructure>
    std::vector<std::string> T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::s_mdl_file_names;

    template <class MolecularCovalentStructure>
    boost::program_options::options_description
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    add_options(void)const
    {
      boost::program_options::options_description options("Covalent structures loader");
      options.add_options()
	("cs-mdl-files",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_mdl_file_names),
	 "MDL files from which covalent structures are deduced.");
            
      return options;
    }

    template <class MolecularCovalentStructure>
    void
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    add_input_file_name(const std::string& file_name)
    {
      Self::s_mdl_file_names.push_back(file_name);
    }

    template <class MolecularCovalentStructure>
    unsigned
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    get_number_of_loaded_covalent_structures(void)const
    {
      return this->m_structures.size();
    }

    template <class MolecularCovalentStructure>
    const MolecularCovalentStructure&
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    get_covalent_structure(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_structures[i];
    }

    template <class MolecularCovalentStructure>
    MolecularCovalentStructure&
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    get_covalent_structure(unsigned i)
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_structures[i];
    }
    
    template <class MolecularCovalentStructure>
    std::string
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    get_output_prefix_from_mdl(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_cs_mdl_files_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class MolecularCovalentStructure>
    std::string
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned i = 0; i < Self::s_mdl_file_names.size(); i++)
	prefix_oss << this->get_output_prefix_from_mdl(Self::s_mdl_file_names[i]);

      return prefix_oss.str();
    }

    template <class MolecularCovalentStructure>
    std::string
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    get_name(void)const
    {
      return "SBL::IO::T_Molecular_covalent_structure_loader_from_MDL";
    }

    template <class MolecularCovalentStructure>
    bool
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    check_options(const std::string& file_name, std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      if(file_name.compare("") == 0)
	{
	  oss << " You have to provide a input file name.";
	  message = oss.str();
	  return false;
	}
      else
	{
	  std::ifstream in(file_name.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << file_name << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

      return true;
    }

    template <class MolecularCovalentStructure>
    bool
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    check_options(std::string& message)const
    {
      for(unsigned i = 0; i < Self::s_mdl_file_names.size(); i++)
	if(!this->check_options(Self::s_mdl_file_names[i], message))
	  return false;
  
      return true;
    }

    template <class MolecularCovalentStructure>
    bool
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    load_covalent_structure_from_mdl(const std::string& mdl_file_name)
    {
      this->m_structures.push_back(MolecularCovalentStructure());
      std::ifstream in(mdl_file_name.c_str());
      unsigned mode = 0;//0 header, 1 passed the counts
      unsigned nb_atoms = 0;
      unsigned nb_bonds = 0;
      boost::regex counts("M\\s+V30\\s+COUNTS\\s+(\\d+)\\s+(\\d+)\\s+(\\d+)\\s+(\\d+)\\s+(\\d+)", boost::regbase::normal | boost::regbase::icase);
      boost::regex atoms("M\\s+V30\\s+BEGIN\\s+ATOM", boost::regbase::normal | boost::regbase::icase);
      boost::regex atom("M\\s+V30\\s+(\\d+)\\s+([^\\s]+)", boost::regbase::normal | boost::regbase::icase);
      boost::regex bonds("M\\s+V30\\s+BEGIN\\s+BOND", boost::regbase::normal | boost::regbase::icase);
      boost::regex bond("M\\s+V30\\s+(\\d+)\\s+(\\d+)\\s+(\\d+))", boost::regbase::normal | boost::regbase::icase);
      while(!in.eof())
	{
	  std::string line = "";
	  std::getline(in, line);
	  
	  if(mode == 0)
	    {
	      boost::match_results< std::string::const_iterator > matches;
	      if(boost::regex_match(line, matches, counts))
		{
		  nb_atoms = boost::lexical_cast<unsigned>(matches[1]);
		  nb_bonds = boost::lexical_cast<unsigned>(matches[2]);
		}
	      mode = 1;
	      continue;
	    }
	  	  
	  boost::match_results< std::string::const_iterator > matches_atoms;
	  boost::match_results< std::string::const_iterator > matches_bonds;
	  if(boost::regex_match(line, matches_atoms, atoms))
	    {
	      for(unsigned i = 0; i < nb_atoms; i++)
		{
		  boost::match_results< std::string::const_iterator > matches;
		  std::getline(in, line);
		  if(boost::regex_match(line, matches, atom))
		    {
		      //add a particle
		      unsigned index = boost::lexical_cast<unsigned>(matches[1]);
		      std::string name = boost::lexical_cast<std::string>(matches[2]);
		      this->m_structures.back().add_particle(this->m_info_builder(name, index));
		    }
		}
	    }
	  else if(boost::regex_match(line, matches_bonds, bonds))
	    {
	      for(unsigned i = 0; i < nb_bonds; i++)
		{
		  boost::match_results< std::string::const_iterator > matches;
		  std::getline(in, line);
		  if(boost::regex_match(line, matches, bond))
		    {
		      //add a bond
		      unsigned index = boost::lexical_cast<unsigned>(matches[1]);
		      unsigned i1 = boost::lexical_cast<unsigned>(matches[2]);
		      unsigned i2 = boost::lexical_cast<unsigned>(matches[3]);
		      this->m_structures.back().add_bond(i1-1, i2-1);
		    }
		}
	    }
	}
      in.close();
      
      return true;
    }

    template <class MolecularCovalentStructure>
    bool
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    load(unsigned verbose, std::ostream& out)
    {
      std::string message;
      if(!this->check_options(message))
	{
	  std::cerr << message << std::endl;
	  return false;
	}
      for(unsigned i = 0; i < Self::s_mdl_file_names.size(); i++)
	if(!this->load_covalent_structure_from_mdl(Self::s_mdl_file_names[i]))
	  {
	    std::cerr << "Problem while parsing file " << Self::s_mdl_file_names[i] << std::endl;
	    return false;
	  }
      if(verbose)
	{
	  out << "Covalent Structure File Loader statistics: " << std::endl;
	  this->statistics(out);
	}
      
      return true;
    }

    template <class MolecularCovalentStructure>
    void
    T_Molecular_covalent_structure_loader_from_MDL<MolecularCovalentStructure>::
    statistics(std::ostream& out)
    {
      out << "Number of loaded covalent structures: " << this->get_number_of_loaded_covalent_structures() << std::endl;
      out << "Details for each covalent structure :" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_loaded_covalent_structures(); i++)
	{
	  out << "-- structure " << (i+1) << ":" << std::endl;
      	  out << "-- -- Number of particles: " << this->get_covalent_structure(i).get_number_of_particles() << std::endl;
      	  out << "-- -- Number of bonds: " << this->get_covalent_structure(i).get_number_of_bonds() << std::endl;
	}

    }

  }//end namespace IO

}//end namespace SBL

#endif
