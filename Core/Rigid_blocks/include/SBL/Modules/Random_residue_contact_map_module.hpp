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
#ifndef _RANDOM_RESIDUE_CONTACT_MAP_MODULE_HPP_
#define _RANDOM_RESIDUE_CONTACT_MAP_MODULE_HPP_

/**
   \file Random_residue_contact_map_module.hpp

   \brief Module building a random residue contact map of a given structure. 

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

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _BOOST_RANDOM_HPP_
#define _BOOST_RANDOM_HPP_
#include <boost/random.hpp>
#endif

#ifndef _BOOST_RANDOM_RANDOM_DEVICE_HPP_
#define _BOOST_RANDOM_RANDOM_DEVICE_HPP_
#include <boost/random/random_device.hpp>
#endif

#ifndef _SBL_CADS_RANDOM_SUB_GRAPH_
#define _SBL_CADS_RANDOM_SUB_GRAPH_
#include <SBL/CADS/Random_subgraph.hpp>
#endif

namespace SBL
{

  namespace Modules
  {
    //List of classes
    template <class ModuleTraits> class T_Random_residue_contact_map_module;

    /**
       \addModule{Random_residue_contact_map_module, T_Random_residue_contact_map_module,
       Module building random residue contact maps of a set of particles.,

       \details It is designed such that the input must be a
       collection of particles with the type derived from
       \refPackage{ModuleTraits}\, depending on the type of the
       output \eql{\alpha}-complex:

       \li <a
       href="http://doc.cgal.org/latest/Alpha_shapes_3/classCGAL_1_1Alpha__shape__3.html">Alpha_shape_3</a>
       or <a
       href="http://doc.cgal.org/latest/Alpha_shapes_3/classCGAL_1_1Fixed__alpha__shape__3.html">Fixed_alpha_shape_3</a>
       : the input is a collection of particles represented by
       weighted points (<a
       href="http://doc.cgal.org/latest/Triangulation_2/classCGAL_1_1Weighted__point.html">Weighted_point</a>)\,
       that is a 3D point (the center of a particle represented as a
       3D sphere) with an associated weight (the squared radius of the
       3D sphere).

       \li
       SBL::CSB::T_Alpha_complex_of_molecular_model<\refPackage{ParticleTraits}>:
       the input is a collection of particles represented by the class
       Particle_base defined in \refPackage{ParticleTraits}.

       The input collection of particles can be set using the method
       T_Alpha_complex_of_molecular_model_module::get_particles\, that
       return a reference over the container of particles. Note also
       that the 3D triangulation underlying the output
       \eql{\alpha}-complex can be parametrized using the method
       T_Alpha_complex_of_molecular_model_module::get_triangulation. This
       is particularly useful when an additional radius has to be set
       to all the particles when using the class
       SBL::CSB::T_Alpha_complex_of_molecular_model\, for example in
       the case of the \refdef{def-SAS-model\,solvent accessible model}.
      

       \tparam ModuleTraits Traits class defining the types
       T_Alpha_complex_of_molecular_model_module::Alpha_complex and
       T_Alpha_complex_of_molecular_model_module::Particles_container.
       }
    */

    template <class ModuleTraits>
    class T_Random_residue_contact_map_module : public SBL::Modules::Module_base
    {
  
      //Types
  
    public:
  
      typedef T_Random_residue_contact_map_module<ModuleTraits>               Self;
  
      typedef SBL::Modules::Module_base                                       Base;  

      //! \name Traits Requirements
      //! @{
  
    public:
  
      //! \brief Representation of the input structure.
      //! \details Should contain residues which have been previously ordered
      //! using a structural conservation criterion. Typically this is done by
      //! computing a Pairwise structural alignment and the so called Distance Difference
      //! Matrix. The value type is a wrapper over a residue. Requirements:
      //! \li Should have begin(), end() and size() functions.
      //! \li The objects it contains should have an accessor to the residue
      //! and its C-alpha rank. 
      typedef typename ModuleTraits::Structure                             Structure;

      typedef typename ModuleTraits::Incremental_residue_contact_map       Residue_contact_map;

      typedef typename Residue_contact_map::Contact_history_map            Graph;

      typedef typename boost::graph_traits<Graph>::vertex_descriptor       Graph_vertex;

      typedef std::vector<Graph_vertex>                                    Connected_component;

      typedef SBL::CADS::T_Random_subgraph<Graph>                          Random_subgraph_computer; 

      //! @}
      //! \name Attributes
      //! @{

    private:
  
      //! Particle container which contains only the C alpha carbons of the structures.
      Structure*                                                  m_structure;
  
      //! The residue contact history upon inserting the amino acids in the order of their Calpha 
      Residue_contact_map                                         m_contact_map;

      //! The random blocks
      std::vector<Structure>                                      m_random_blocks;

      //! The lower bound for the size range of random contact maps
      static unsigned                                             s_lower_bound;

      //! The upper bound for the size range of random contact maps
      static unsigned                                             s_upper_bound;

      //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
  
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Random_residue_contact_map_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Random_residue_contact_map_module(const Self& other);
  
      //! \endcond
  
      //! @}
      //! \name Input Accessors
      //! @{

      //! Returns a pointer on the models (used to initialize the data).
      Structure*& get_structure() {return this->m_structure; };

      //! @}
      //! \name Output Accessors
      //! @{

      std::vector<Structure>& get_random_blocks() {return this->m_random_blocks; };
  
      //! @}
      //! \name Modifiers
      //! @{

      void set_file_name(std::string name){this->m_file_name = name; }
  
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
  
      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;
  
      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;
  
      //! @}
      //! \name Optional Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::get_options(void)const
      inline const boost::program_options::options_description* get_options(void)const;
  
      //! \copydoc SBL::Modules::Module_base::get_options(void)
      inline boost::program_options::options_description*& get_options(void);

  
      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() const;
  
      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;
  
      // //! \copydoc SBL::Modules::Module_base::get_output_prefix
      // inline std::string get_output_prefix(void)const;
  
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);
  
      //! @}
      //! \name Internal Methods
      //! @{

    public:

      inline void create_random_blocks(void);

      inline void create_random_block(unsigned cc_size, Structure& pc, Random_subgraph_computer& rsc);

  
    };//end class T_Random_residue_contact_map_module

    //Implementation
    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    unsigned T_Random_residue_contact_map_module<ModuleTraits>::s_lower_bound = 20;


    template <class ModuleTraits>
    unsigned T_Random_residue_contact_map_module<ModuleTraits>::s_upper_bound = 100;


    template <class ModuleTraits>
    T_Random_residue_contact_map_module<ModuleTraits>::
    T_Random_residue_contact_map_module(void)
      : Base()
    {
    };

    template <class ModuleTraits>
    T_Random_residue_contact_map_module<ModuleTraits>::
    T_Random_residue_contact_map_module(const Self& other)
      : Base()
    {
    };

    //! \endcond

    template <class ModuleTraits>
    void
    T_Random_residue_contact_map_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_contact_map.get_structure() = this->m_structure;
      this->m_contact_map.create_residue_contact_history_map();
      this->create_random_blocks();
    };

    template <class ModuleTraits>
    bool
    T_Random_residue_contact_map_module<ModuleTraits>::
    is_runnable(void)const
    {
      return m_structure->size() > 0;
    };

    template <class ModuleTraits>
    void
    T_Random_residue_contact_map_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Number or residues: " << m_structure->size() << std::endl;
      out << "Number of contacts: " << boost::num_edges(m_contact_map.get_residue_contact_map()) << std::endl;
    };

    template <class ModuleTraits>
    T_Random_residue_contact_map_module<ModuleTraits>*
    T_Random_residue_contact_map_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    };

    template <class ModuleTraits>
    std::string
    T_Random_residue_contact_map_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Random_residue_contact_map_module";
    };

    template <class ModuleTraits>
    const boost::program_options::options_description*
    T_Random_residue_contact_map_module<ModuleTraits>::
    get_options(void)const
    {
      return Base::get_options();
    };

    template <class ModuleTraits>
    boost::program_options::options_description*&
    T_Random_residue_contact_map_module<ModuleTraits>::
    get_options(void)
    {
      return Base::get_options();
    };

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Random_residue_contact_map_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Random residue contact map");
      options.add_options()
        ("lower", 
         boost::program_options::value<unsigned>(&this->s_lower_bound)->default_value(20), 
         "Lower bound for the range of random block sizes.")
        ("upper", 
         boost::program_options::value<unsigned>(&this->s_upper_bound)->default_value(100), 
         "Lower bound for the range of random block sizes.");

      return options;
    };

    template <class ModuleTraits>
    bool
    T_Random_residue_contact_map_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    };

    // template <class ModuleTraits>
    // std::string
    // T_Random_residue_contact_map_module<ModuleTraits>::
    // get_output_prefix(void)const
    // {
    //   if(this->get_options() == NULL)
    //     return "";
    //   else
    //     {
    //       std::ostringstream oss;
    //       oss << this->m_alpha;
    //       std::string alpha = oss.str();
    //       int i = alpha.find_first_of('.');
    //       if(i != std::string::npos)
    // 	alpha = alpha.replace(i, 1, "_dot_");
    //       return "_alpha_"  + alpha + "_";
    //     }
    // }

    template <class ModuleTraits>
    void
    T_Random_residue_contact_map_module<ModuleTraits>::
    report(const std::string& prefix)
    {
    };
  
    template <class ModuleTraits>
    void
    T_Random_residue_contact_map_module<ModuleTraits>::
    create_random_blocks()
    {
      boost::random::random_device dev;
      boost::random::mt19937 rng(dev);
      unsigned nb_vertices = boost::num_vertices(this->m_contact_map.get_residue_contact_map());
      Random_subgraph_computer rsc(rng, nb_vertices);

      for(unsigned i = this->s_lower_bound; i <= this->s_upper_bound; i += 5)
        {
          //perform 10 repetitions each time
          for(unsigned j = 0; j < 10; j++)
            {
              Structure block;
              
              this->create_random_block(i, block , rsc);
              
              this->m_random_blocks.push_back(block);
            }
        }
    };

    template <class ModuleTraits>
    void
    T_Random_residue_contact_map_module<ModuleTraits>::
    create_random_block(unsigned cc_size, Structure& pc, Random_subgraph_computer& rsc) 
    {
      Connected_component cc;

      //Build the random subgraph
      rsc(this->m_contact_map.get_residue_contact_map(), std::back_inserter(cc), cc_size);

      //Get the particles from the subgraph
      typename Connected_component::iterator it;
      for(it = cc.begin(); it != cc.end(); it++)
        pc.push_back((this->m_contact_map.get_residue_contact_map())[*it]); 
  
    };

  }//end namespace Modules
} //end namespace SBL
#endif
