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
#ifndef _SBL_MODELS_NAME_ANNOTATOR_FOR_ATOMS_HPP_
#define _SBL_MODELS_NAME_ANNOTATOR_FOR_ATOMS_HPP_

/** \file Name_annotator_for_atoms.hpp
   \brief Model of ParticleAnnotator for attributing a name to an atom.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li ESBTL

   \li CGAL

   \li boost/serialization
*/

#ifndef _SBL_IO_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _SBL_MODELS_DEFAULT_ANNOTATED_NAME_FOR_ATOMS_HPP_
#include <SBL/Models/Default_annotated_name_for_atoms.hpp>
#endif

namespace SBL
{

  namespace Models
  {


    //List of classes
    struct Name_annotation_for_atom;
    class Name_annotator_for_atoms_setter_default;
    template <class SetAnnotatedName>
    struct T_Name_annotator_for_atoms;

    /**
       \sbl_add_package_internal_class{ParticleAnnotator,
   
       \struct T_Name_and_radius_annotations

       \brief Base annotations for a default atom (name and radius).
       }
    */
    struct Name_annotation_for_atom
    {
      std::string name;
    };//end struct Name_annotation_for_atom

    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 

       \class Name_annotator_for_atoms_setter_default

       \brief Default annotated name setter\, using the method set_annotated_name of the input particle.
       }
    */
    class Name_annotator_for_atoms_setter_default
    {
    public:
      template <class Particle>
      inline void operator()(Particle& p, const std::string& annotated_name)const
      {
	p.get_annotations().name = annotated_name;
      }
    };

    /**
       \sbl_add_package_main_class{ParticleAnnotator, T_Name_annotator_for_atoms,
       Model of ParticleAnnotator for attributing a name to an atom.,

       \details The file containing the annotations loaded by this
       annotator has no header information. The key is a composition
       of the residue name with the atom name from the PDB file.  By
       default\, the following names are provided\, depending on the key
       (residue name\, PDB atom name):

       \li Cali (Carbon aliphatic)

       \li Caro (Carbon aromatic)

       \li Cpep (Carbon peptide)

       \li Nhbd (Nitrate H-bond)

       \li Naro (Nitrate aromatic)

       \li NchP (???)

       \li Ohbd (Oxygen H-bond)

       \li Opep (Oxygen peptide)

       \li OchM (???)

       \li Owat (Oxygen water)

       \li Sh   (???)

       \li Pdna (Phospate dna)

       \li Opd  (???)

       \li Orib (Oxygen ribosom)

       \li Unk  (Other atoms)

       
       \tparam SetAnnotatedName Functor taking a particle and a name and setting the name to the particle.
       }
    */
    template <class SetAnnotatedName = Name_annotator_for_atoms_setter_default>
    struct T_Name_annotator_for_atoms : public SBL::IO::Loader_base
    {

    public:

      typedef T_Name_annotator_for_atoms<SetAnnotatedName> Self;

      typedef SBL::IO::Loader_base                    Base;

    private:

      static std::string                 s_annotated_names_file_name;

      std::map<std::string, std::string> m_annotated_names_map;

    public:

      inline T_Name_annotator_for_atoms(void)
	: Base()
      {
	Base::set_loader_instance_name("Name Annotator");
      }

      inline ~T_Name_annotator_for_atoms(void)
      {
      }

      inline bool set_options(boost::program_options::options_description& options)const
      {
	options.add_options()
	  ("annotated-names",boost::program_options::value<std::string>(&Self::s_annotated_names_file_name),"Annotated names file name");
	return true;
      }

      inline boost::program_options::options_description add_options(void) override
      {
	boost::program_options::options_description options(Base::get_loader_instance_name().c_str());
	this->set_options(options);
	return options;
      }

      inline bool check_options(std::string& message) const override
      {
	if(Self::s_annotated_names_file_name.compare("") == 0)
	  return true;
	std::ifstream in(Self::s_annotated_names_file_name.c_str());
	if(!in.is_open())
	  {
	    message = "Error: cannot open annotated names file: " + Self::s_annotated_names_file_name;
	    return false;
	  }
	else
	  in.close();
	return true;
      }

      inline std::string get_output_prefix(void) const override
      {
	if(Self::s_annotated_names_file_name.compare("") == 0)
	  return "";
	boost::filesystem::path path(Self::s_annotated_names_file_name);
	std::ostringstream prefix_oss;
	prefix_oss << "_annotated_names_"  << path.stem().string() << "_";
	return prefix_oss.str();
      }

      inline bool load(unsigned verbose, std::ostream& out) override
      {
	if(Self::s_annotated_names_file_name.compare("") == 0)
	  {
	    Default_annotated_name_for_atoms()(this->m_annotated_names_map);
	    return true;
	  }

	std::ifstream in(Self::s_annotated_names_file_name.c_str());


	while(!in.eof())
	  {
	    std::string name;
	    std::string annotated_name;
	    in >> name;
	    if(in.eof())
	      continue;
	    in >> annotated_name;
	    this->m_annotated_names_map.insert(std::make_pair(name, annotated_name));
	  }
	in.close();
	return true;
      }

      inline Base* get_annotator(const std::string& name)
      {
	if(name.compare(Base::get_loader_instance_name()) == 0)
	  return this;
	else
	  return NULL;
      }

      inline std::string get_name(void) const override
      { 
	return "SBL::Models::T_Name_annotator_for_atoms";
      }

      std::string operator[](const std::string& name)const
      {
	if(this->m_annotated_names_map.find(name) == this->m_annotated_names_map.end())
	  return "Unk";
	else
	  return this->m_annotated_names_map.find(name)->second;
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
	SetAnnotatedName()(p, (*this)[p.residue_name() + p.atom_name()]);
      }

    };

    template <class SetAnnotatedName>
    std::string T_Name_annotator_for_atoms<SetAnnotatedName>::s_annotated_names_file_name = "";

  }//end namespace Models

}//end namespace SBL


namespace boost
{
  namespace serialization
  {
    template <class Archive>
    void serialize(Archive& ar, SBL::Models::Name_annotation_for_atom& annotation, boost::serialization::version_type version)
    {
      ar & boost::serialization::make_nvp("name", annotation.name);
    }
  }
}

#endif
