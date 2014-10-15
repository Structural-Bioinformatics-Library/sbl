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

#ifndef _SBL_MODULES_LOADER_BASE_HPP_
#include <SBL/Modules/Loader_base.hpp>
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
    struct No_particle_annotator;

    /**
       \addPackageInternalComponent{ParticleAnnotator,
   
       \struct No_particle_annotator

       \brief Annotator that does nnot do anything.
       }
    */
    struct No_particle_annotator : public SBL::Modules::Loader_base
    {

    public:

      typedef No_particle_annotator      Self;

      typedef SBL::Modules::Loader_base  Base;

    public:

      inline No_particle_annotator(void)
	: Base()
      {
      }

      inline ~No_particle_annotator(void)
      {
      }

      inline bool check_options(std::string& message)const
      {
	return true;
      }

      inline std::string get_output_prefix(void)const
      {
	return "";
      }

      inline bool load(bool verbose, std::ostream& out)
      {
	return true;
      }

      inline std::string get_name(void)const
      { 
	return "SBL::Models::No_particle_annotator";
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
      }

    };

  }//end namespace Models

}//end namespace SBL

#endif
