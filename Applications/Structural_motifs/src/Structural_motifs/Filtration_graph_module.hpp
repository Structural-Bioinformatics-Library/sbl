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
#ifndef _SBL_CSB_FILTRATION_GRAPH_MODULE_HPP_
#define _SBL_CSB_FILTRATION_GRAPH_MODULE_HPP_

/**
   \file Filtration_graph_module.hpp

   \brief Module building the filtration graph of a given structure.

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

namespace SBL
{

  namespace Modules
  {


    //List of classes
    template <class ModuleTraits, class GraphBuilder> class T_Filtration_graph_module;

    /**
       \sbl_add_module{Structural_motifs,T_Filtration_graph_module,
       Module building the so called incremental residue contact map of a set of particles.,
       Module building the so called incremental residue contact map of a set of particles
       \details

       \tparam ModuleTraits Traits class defining the types T_Alpha_complex_of_molecular_model_module::Alpha_complex and T_Alpha_complex_of_molecular_model_module::Particles_container.
       }
    */

    template <class ModuleTraits, class GraphBuilder>
    class T_Filtration_graph_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef GraphBuilder                                                    Graph_builder;

      typedef T_Filtration_graph_module<ModuleTraits, Graph_builder>          Self;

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
      typedef typename ModuleTraits::Structure                                Structure;

      typedef typename GraphBuilder::Filtration_graph                         Filtration_graph;

      typedef typename GraphBuilder::Ordered_residue_pairs                    Ordered_residue_pairs;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Particle container which contains the residues of the structures.
      Structure*                                                              m_structure;

      //! The file name, solely for scripting purposes
      std::string                                                             m_file_name;

      //! The contact map
      Graph_builder                                                           m_graph_builder;

      static bool                                                             s_use_scores;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Filtration_graph_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Filtration_graph_module(const Self& other);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{

      //! Returns a pointer on the models (used to initialize the data).
      inline Structure*& get_structure() {return this->m_structure; };

      //! Returns a reference to the ordered residue pairs from the graph builder
      inline Ordered_residue_pairs& get_ordered_residue_pairs(void) {return this->m_graph_builder.get_ordered_residue_pairs(); };

      //! @}
      //! \name Output Accessors
      //! @{

      inline Filtration_graph*& get_graph(){return this->m_graph_builder.get_graph(); };

      //! @}
      //! \name Modifiers
      //! @{

      void set_file_name(std::string name){this->m_file_name = name; }

      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:
  
      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;
  
      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;
  
      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;
  
      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;
  
      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;
  
      //! @}
      //! \name Optional Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::get_options
      inline const boost::program_options::options_description* get_options(void)const;
  
      //! \copydoc SBL::Modules::Module_base::get_options
      inline boost::program_options::options_description*& get_options(void);

  
      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() override;
  
      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;
  
      // //! \copydoc SBL::Modules::Module_base::get_output_prefix
      // inline std::string get_output_prefix(void) const override;
  
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

    };//end class T_Filtration_graph_module

    //Implementation
    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class GraphBuilder>
    bool T_Filtration_graph_module<ModuleTraits, GraphBuilder>::s_use_scores = false;


    template <class ModuleTraits, class GraphBuilder>
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    T_Filtration_graph_module(void)
      : Base()
    {
      m_structure = NULL;
    };

    template <class ModuleTraits, class GraphBuilder>
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    T_Filtration_graph_module(const Self& other)
      : Base()
    {
      m_structure = NULL;
    };

    //! \endcond

    template <class ModuleTraits, class GraphBuilder>
    void
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_graph_builder.get_structure() = this->m_structure;
      this->m_graph_builder.build_graph(Self::s_use_scores);
    };

    template <class ModuleTraits, class GraphBuilder>
    bool
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    is_runnable(void)const
    {
      return (m_structure->size() > 0) && (this->m_graph_builder.is_ready());
    };

    template <class ModuleTraits, class GraphBuilder>
    void
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    statistics(std::ostream& out)
    {
      this->m_graph_builder.statistics(out);
    };

    template <class ModuleTraits, class GraphBuilder>
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>*
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    clone(void)const
    {
      return new Self(*this);
    };

    template <class ModuleTraits, class GraphBuilder>
    std::string
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    get_name(void)const
    {
      return "SBL::Modules::T_Filtration_graph_module";
    };

    template <class ModuleTraits, class GraphBuilder>
    const boost::program_options::options_description*
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    get_options(void)const
    {
      return Base::get_options();
    };

    template <class ModuleTraits, class GraphBuilder>
    boost::program_options::options_description*&
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    get_options(void)
    {
      return Base::get_options();
    };

    template <class ModuleTraits, class GraphBuilder>
    boost::program_options::options_description
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    add_options(void)
    {
      boost::program_options::options_description options("Rigid components graph builder");
      options.add_options()
        ("use-score", 
         boost::program_options::bool_switch(&this->s_use_scores)->default_value(false), 
         "Enable the use of the Sij scores instead of the ranks.");

      return options;
    };

    template <class ModuleTraits, class GraphBuilder>
    bool
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    };

    // template <class ModuleTraits, class GraphBuilder>
    // std::string
    // T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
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

    template <class ModuleTraits, class GraphBuilder>
    void
    T_Filtration_graph_module<ModuleTraits, GraphBuilder>::
    report(const std::string& prefix)
    {
      
    };


  }//end namespace Modules
}//end namespace SBL

 
#endif
