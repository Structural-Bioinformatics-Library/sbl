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
// Author(s)     : Christine Roth
//                 Frédéric Cazals
//                 Tom Dreyfus
//                 
// Contact       : sbl-contact@inria.fr
//

#ifndef _SAMPLE_GENERATOR_MODULE_HPP_
#define _SAMPLE_GENERATOR_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <boost/format.hpp>

#include <boost/serialization/nvp.hpp>

#include <SBL/Models/Sample_manipulators.hpp>

#include <boost/random.hpp>

#include <boost/generator_iterator.hpp>

#include <limits>

#include <CGAL/Box_intersection_d/Box_d.h>


namespace SBL
{

  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    class T_Sample_generator_module;

    enum Generator_mode
      {
	GENERATOR_DEFAULT,
	GENERATOR_BOUNDING_BOX,
	GENERATOR_FROM_FILE
      };
  }

}

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::Modules::Generator_mode& generator_mode)
  {
    std::string s;
    in >> s;
    if(s.compare("default") == 0)
      generator_mode = SBL::Modules::GENERATOR_DEFAULT;
    else if(s.compare("bbox") == 0)
      generator_mode = SBL::Modules::GENERATOR_BOUNDING_BOX;
    else if(s.compare("file") == 0)
      generator_mode = SBL::Modules::GENERATOR_FROM_FILE;
    else
      {
        assert(false);
      }
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::Modules::Generator_mode& accept_mode)
  {
    switch(accept_mode)
      {
      case SBL::Modules::GENERATOR_DEFAULT : out << "default"; break;
      case SBL::Modules::GENERATOR_BOUNDING_BOX : out << "bbox"; break;
      case SBL::Modules::GENERATOR_FROM_FILE : out << "file"; break;
      default : assert(false);
      }
    return out;
  }
}


namespace SBL
{
  namespace Modules
  {

    
    /**
       \sbl_add_package_main_class{Landscape_explorer, T_Sample_generator_module,
       Module generating a sample by extension to a given one
       Requirements are...

       }
    */
    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    class T_Sample_generator_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION> Self;

      typedef SBL::Modules::Module_base                                 Base;

      typedef typename ModuleTraits::Sample_random_generator            Sample_random_generator;
      
      typedef typename ModuleTraits::EL_sample_type                     EL_sample_type;

      typedef typename ModuleTraits::FT                                 FT;

      typedef CGAL::Box_intersection_d::Box_d<FT, SAMPLE_DIMENSION>     Bounding_box;
      
      typedef boost::mt19937                                            RNG_type;

      //Attributes

    private:

      //Parameters
      
      static Generator_mode             s_generator_mode;

      static std::string                s_generator_file;
      
      //Output

      EL_sample_type*                   m_generated_sample;

      //Internal

      //Random Number Generator
      RNG_type                    m_rng;

      //Distribution for the random numbers
      boost::uniform_real<>       m_distribution;

      //Dice to roll random numbers
      boost::variate_generator<RNG_type, boost::uniform_real<> > m_dice;
      
      Sample_random_generator           m_generator;

      Bounding_box                      m_bbox;

      std::vector<EL_sample_type*>      m_generated_samples;

      int                               m_generated_index;

    public:

      inline T_Sample_generator_module(void);

      inline T_Sample_generator_module(const Self& other);

      inline ~T_Sample_generator_module(void);
      

      //! @}
      //! \name Accessors 
      //! @{

    public:

      inline EL_sample_type*& get_generated_sample(void);

      inline void update_bounding_box(EL_sample_type* sample);
      
      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(bool verbose = true, std::ostream& out = std::cout);

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

     //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

    //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      ///! \copydoc SBL::Module_base::add_options
      inline boost::program_options::options_description add_options(void)const;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;
      
      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void)const;
      
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);
      
      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! @}
      //! \name Internal
      //! @{

      private:

      inline EL_sample_type* generate_default(void);

      inline EL_sample_type* generate_bounding_box(void);

      inline void load_samples_file(void);

      inline EL_sample_type* generate_from_file(void);

      //! @}

    };//end class T_Sample_generator_module

    //Immplementation

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    SBL::Modules::Generator_mode
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::s_generator_mode = GENERATOR_DEFAULT;

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    std::string
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::s_generator_file = "";

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::T_Sample_generator_module(void)
	: Base(),
	  m_generated_sample(NULL),
	  m_generator(),
	  m_rng(std::time(NULL)),
	  m_distribution(boost::uniform_real<>(0,1)),
	  m_dice(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution)),
	  m_bbox(false),
	  m_generated_samples(),
	  m_generated_index(-1)
      {
      }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::T_Sample_generator_module(const Self& other)
      : Base(other),
	m_generated_sample(NULL),
	m_generator(),
	m_rng(std::time(NULL)),
	m_distribution(boost::uniform_real<>(0,1)),
	m_dice(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution)),
	m_bbox(false),
	m_generated_samples(),
	m_generated_index(-1)
    {
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::~T_Sample_generator_module(void)
    {
      while(!this->m_generated_samples.empty())
	{
	  delete this->m_generated_samples.back();
	  this->m_generated_samples.pop_back();
	}
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    typename T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::EL_sample_type*&
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    get_generated_sample(void)
    {
      return this->m_generated_sample;
    }


    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    void
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    run(bool verbose, std::ostream& out)
    {
      switch(Self::s_generator_mode)
	{
	case GENERATOR_DEFAULT     : this->m_generated_sample = this->generate_default(); break;
	case GENERATOR_BOUNDING_BOX: this->m_generated_sample = this->generate_bounding_box(); break;
	case GENERATOR_FROM_FILE   : this->m_generated_sample = this->generate_from_file(); break;
	}
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    void
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    statistics(std::ostream& out)
    {

    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>*
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    std::string
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    get_name(void)const
    {
      return "Landscape_explorer";
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    boost::program_options::options_description
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    add_options(void)const
    {
      boost::program_options::options_description options("Sample Generator");

      options.add_options()
	("generator-mode", boost::program_options::value<Generator_mode>(&Self::s_generator_mode)->default_value(GENERATOR_DEFAULT), "Generator mode:\n   -- default\n   -- bbox\n   -- file")
        ("generator-file", boost::program_options::value<std::string>(&Self::s_generator_file)->default_value(""), "If file mode, path to the file listing the samples.");

      return options;
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    bool
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    check_options(std::string& message)const
    {
      return true;
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    std::string
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    get_output_prefix(void)const
    {
      return "";
    }
    
    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    void
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    report(const std::string& prefix)
    {
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    bool
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    void
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    update_bounding_box(EL_sample_type* sample)
    {
      if(Self::s_generator_mode != GENERATOR_BOUNDING_BOX)
	return;

      FT coordinates[SAMPLE_DIMENSION];
      for(unsigned i = 0; i < SAMPLE_DIMENSION; i++)
	coordinates[i] = (*sample)[i];
      this->m_bbox.extend(coordinates);
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    typename T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::EL_sample_type*
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    generate_default(void)
    {
      this->m_generated_samples.push_back(new EL_sample_type(this->m_generator()));
      this->m_generated_index = this->m_generated_samples.size() - 1;
      return this->m_generated_samples[this->m_generated_index];
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    typename T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::EL_sample_type*
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    generate_bounding_box(void)
    {
      if(this->m_generated_samples.empty())
	return this->generate_default();

      std::list<FT> coordinates;
      for(unsigned i = 0; i < SAMPLE_DIMENSION; i++)
	{
	  FT radius = (this->m_bbox.max_coord(i) - this->m_bbox.min_coord(i))/2;
	  FT a = this->m_bbox.min_coord(i) - radius;
	  FT b = this->m_bbox.max_coord(i) + radius;
	  FT x = this->m_dice();
	  coordinates.push_back((b - a + 1)*x + a);  
	}
      this->m_generated_samples.push_back(new EL_sample_type(coordinates.size(), coordinates.begin(), coordinates.end()));
      this->m_generated_index = this->m_generated_samples.size() - 1;
      
      return  this->m_generated_samples[this->m_generated_index];
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    void
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    load_samples_file(void)
    {
      std::ifstream in(Self::s_generator_file.c_str());
      while(!in.eof())
	{
	  unsigned dimension;
	  in >> dimension;
	  if(in.eof())
	    continue;

	  std::list<FT> coordinates;
	  for(unsigned i = 0; i < dimension; i++)
	    {
	      FT x;
	      in >> x;
	      coordinates.push_back(x);
	    }	  
	  this->m_generated_samples.push_back(new EL_sample_type(coordinates.size(), coordinates.begin(), coordinates.end()));
	}
      in.close();
      this->m_generated_index = -1;
    }

    template <class ModuleTraits, unsigned SAMPLE_DIMENSION>
    typename T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::EL_sample_type*
    T_Sample_generator_module<ModuleTraits, SAMPLE_DIMENSION>::
    generate_from_file(void)
    {
      if(this->m_generated_samples.empty())
	this->load_samples_file();
      
      this->m_generated_index++;
      return this->m_generated_samples[this->m_generated_index % this->m_generated_samples.size()];
    }

  }//end namespace Modules

}//end namespace SBL

#endif
