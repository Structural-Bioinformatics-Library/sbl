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
//                 Romain TETLEY <romain.tetley@inria.fr>
//                
//                
#ifndef _SBL_MODELS_DOMAIN_ANNOTATOR_FOR_PARTICLES_HPP_
#define _SBL_MODELS_DOMAIN_ANNOTATOR_FOR_PARTICLES_HPP_

/** \file Domain_annotator_for_particles.hpp
    \brief Model of ParticleAnnotator for attributing a domain to atoms.
    \author Romain TETLEY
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

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif

#ifndef _SBL_MODELS_DEFAULT_RADII_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_
#include <SBL/Models/Default_radii_for_particles_with_annotated_name.hpp>
#endif

#ifndef _TUPLE_HPP
#define _TUPLE_HPP
#include "boost/tuple/tuple.hpp"
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class Annotations>
    struct T_Domain_annotator_for_particles;
    /**
       \addPackageComponent{ParticleAnnotator, Domain_annotator_for_particles,
       Model of ParticleAnnotator for attributing a radius to an atom.,

       \tparam SetRadius Functor taking a particle and a radius and setting the radius to the particle.

       \tparam NT Number type used for representing the radius.
       }
    */
    template <class Annotations>
    struct T_Domain_annotator_for_particles : public SBL::IO::Loader_base
    {

    public:

      typedef T_Domain_annotator_for_particles<Annotations>                  Self;

      typedef SBL::IO::Loader_base                                           Base;

      typedef std::vector< boost::tuple<std::string, unsigned, unsigned> >   Ranges_container; 


    private:

      static std::vector<std::string>        s_domain_file_names;

      unsigned                               m_current_molecule;

      std::vector<Ranges_container>          m_domain_maps;

    public:

      inline T_Domain_annotator_for_particles(void)
        : Base()
      {
        m_current_molecule = 0;
      }

      inline ~T_Domain_annotator_for_particles(void)
      {
      }

      inline bool set_options(boost::program_options::options_description& options)const
      {
        options.add_options()
          ("domain",boost::program_options::value<std::vector<std::string> >(&Self::s_domain_file_names),"Domain information file name");
        return true;
      }

      inline boost::program_options::options_description add_options(void)const
      {
        boost::program_options::options_description options("Domain Annotator");
        this->set_options(options);
        return options;
      }

      inline bool check_options(std::string& message)const
      {
        if (Self::s_domain_file_names.size() == 0)
          return true;
        for(unsigned i = 0; i < Self::s_domain_file_names.size(); i++)
          {
            std::ifstream in(Self::s_domain_file_names[i].c_str());
            if(!in.is_open())
              {
                message = "Error: cannot open domain file: " + Self::s_domain_file_names[i];
                return false;
              }
            else
              in.close();
          }
        return true;
      }

      inline std::string get_output_prefix(void)const
      {
        boost::filesystem::path path(Self::s_domain_file_names[m_current_molecule]);
        std::ostringstream prefix_oss;
        prefix_oss << "_domain_"  << path.stem().string() << "_";
        return prefix_oss.str();
      }
      
      inline bool load(unsigned verbose, std::ostream& out)
      {
        if(Self::s_domain_file_names.size() == 0)
          {
            return true;
          }
	
        for(unsigned i = 0; i < s_domain_file_names.size(); i++)
          {
            std::ifstream d_file(s_domain_file_names[i].c_str());
            int number_of_ranges;
            std::string domain_name;
            int range_begin, range_end;
            int counter;
            Ranges_container new_domain_map;
            while(!d_file.eof())
              {
                d_file >> domain_name;
                d_file >> number_of_ranges;
                for(counter = 0; counter < number_of_ranges; counter++)
                  {
                    d_file >> range_begin;
                    d_file >> range_end;
                    new_domain_map.push_back(boost::make_tuple(domain_name, range_begin, range_end));
                  }
              }
            m_domain_maps.push_back(new_domain_map);
            d_file.close();
          }

        return true;
      }
      
      inline void set_current_molecule(unsigned i)
      { 
        m_current_molecule = i;
      }
      
      inline void add_path(std::string added_path)
      {
        if (s_domain_file_names.size() < 2)
          s_domain_file_names.push_back(added_path);
      }

      inline std::string get_name(void)const
      { 
        return "SBL::Models::T_Domain_annotator_for_particles";
      }

      inline std::string operator[](unsigned residue_sequence_number)const
      {
        if(m_domain_maps.size() == 0)
          return "NA";
        for(typename Ranges_container::const_iterator it = m_domain_maps[m_current_molecule].begin(); it != m_domain_maps[m_current_molecule].end(); it++)
          if(residue_sequence_number >= boost::get<1>(*it) && residue_sequence_number <= boost::get<2>(*it))
            return boost::get<0>(*it);
        return "NA";
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
        p.get_annotations().domain = (*this)[p.residue_sequence_number()];
      }

    };
    
    template <class Annotations>
    std::vector<std::string>
    T_Domain_annotator_for_particles<Annotations>::s_domain_file_names;

  }//end namespace Models

}//end namespace SBL

#endif
