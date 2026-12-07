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
#ifndef _SBL_MODELS_NO_PARTICLE_ANNOTATOR_HPP_
#define _SBL_MODELS_NO_PARTICLE_ANNOTATOR_HPP_

/** \file No_particle_annotator.hpp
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
    class No_particle_annotator;

    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 
       \class No_particle_annotator
       \brief Annotator that does not do anything.
       }
    */
    /**[concept-particle-annotator]*/
    class No_particle_annotator : public SBL::IO::Loader_base
    {

    public:

      typedef No_particle_annotator Self;

      typedef SBL::IO::Loader_base  Base;

      //Requirements from the loader base

      inline bool check_options(std::string& message)const{return true;}

      inline std::string get_output_prefix(void)const{return "";}

      inline bool load(unsigned verbose, std::ostream& out){return true;}

      inline std::string get_name(void)const{return "SBL::Models::No_particle_annotator";}

      //Functor: takes a particle as input and do nothing

      template <class Particle> inline void operator()(Particle& p)const{}

      //Get annotator: this annotator should never been accessed: return always NULL

      inline Base* get_annotator(const std::string& name){return NULL;}
    };
    /**[concept-particle-annotator]*/

  }//end namespace Models

}//end namespace SBL

#endif
