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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//
//

#ifndef _KPAX_WORKFLOW_HPP_
#define _KPAX_WORKFLOW_HPP_

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_MODULES_ALIGNMENT_STRUCTURES_MODULE_HPP_
#include <SBL/Modules/Alignment_structures_module.hpp>
#endif


//Standard libraries

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_MATH_H_
#define _STL_MATH_H_
#include <math.h>
#endif

//List of classes
template <class Traits>
class T_Kpax_workflow;

template <class Traits>
class T_Kpax_workflow
{

  //Types

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                  Workflow_vertex;

  typedef typename Traits::Covalent_structure_loader                            File_loader;

  typedef typename Traits::Conformations_loader                                 Conformations_loader;

  typedef typename Traits::Structure                                            Structure;

  typedef typename Traits::Covalent_structure                                   Covalent_structure;

  typedef typename Covalent_structure::Covalent_structure_graph                 Covalent_structure_graph;

  typedef typename Covalent_structure::Particle_rep                             Covalent_structure_graph_vertex;

  typedef typename Traits::Conformation                                         Conformation;

  typedef typename Traits::Alignment_engine                                     Alignment_engine;

  typedef typename Traits::Canonize_conformation                                Canonize_conformation;

  typedef typename Traits::Particles_iterator                                   Particles_iterator;

  // A predicate for filter iterators
  class Is_Calpha;

  typedef boost::filter_iterator<Is_Calpha, Particles_iterator>                 Calpha_iterator;

  //Modules

  private:

  typedef SBL::Modules::T_Alignment_structures_module<Traits, Alignment_engine> Alignment_module;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  Workflow_vertex                             m_alignment_module;

  static File_loader*                         s_file_loader;

  Structure                                   m_chain_one;

  Structure                                   m_chain_two;

  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Kpax_workflow(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Public methods
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing the start vertex on the stack
  inline void start(int argc, char *argv[]);

  //! Initialize the workflow
  inline void initialize(void);

public:

  //! Build a custom prefix for the output names
  inline std::string make_prefixed_filename(const std::string& name);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

private:

  inline void load_chain(Structure& chain, const Covalent_structure& S, const Conformation& C);

  inline void get_conformation(Conformation& C, const Covalent_structure& S);

  inline void load_chain_one(void);

  inline void load_chain_two(void);

  //
  //! @}
  //

};//end class T_Kpax_workflow

//Implementation

template <class Traits>
typename T_Kpax_workflow<Traits>::File_loader*
T_Kpax_workflow<Traits>::s_file_loader;

//Constructors

template <class Traits>
T_Kpax_workflow<Traits>::
T_Kpax_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("KPAX is a structural alignment algorithm introduced by Dave Ritchie (2012).\n" + specific_help);
  this->build();
}

//Classes

template <class Traits>
class T_Kpax_workflow<Traits>::
  Is_Calpha
{

private:

  const Covalent_structure_graph& m_graph;

public:

  Is_Calpha(const Covalent_structure_graph& graph) : m_graph(graph) {};

public:

  //The operator just checks if the current particle is a Calpha carbon
  bool operator()(Covalent_structure_graph_vertex v) const
  {
    return (strcmp((this->m_graph[v].atom_name).c_str(), "CA") == 0);
  }

};

//Methods

template <class Traits>
void
T_Kpax_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.load();
  this->initialize();
  this->m_workflow.start();
}

template <class Traits>
void
T_Kpax_workflow<Traits>::
load_chain(Structure& chain, const Covalent_structure& S, const Conformation& C)
{
  //Functor to compute the canonized segment
  Canonize_conformation op;

  Is_Calpha predicate(S.get_graph());

  Calpha_iterator it(predicate, S.particles_begin(), S.particles_end());
  Calpha_iterator begin(predicate, S.particles_begin(), S.particles_end());
  Calpha_iterator end(predicate, S.particles_end(), S.particles_end());

  for(; it != end; it++)
    {
      std::string atom_name = (S.get_graph())[*it].atom_name; 
      //Search for the Calpha carbons
      assert(strcmp(atom_name.c_str(), "CA") == 0);
      if(strcmp(atom_name.c_str(), "CA") != 0)
        continue;

      //Add the residue and compute the canonized segment
      //At the moment n = 3 everywhere. We might change that later
      const typename Traits::Atom* a = (S.get_graph())[*it].atom;

      chain.push_back(((S.get_graph())[*it].atom)->residue());
      typename Structure::Canonized_segment cs = op(S, C, *it, 3, false);
      typename Structure::Canonized_segment va = op(S, C, *it, 3, true);
      chain.back().set_segment(cs);
      chain.back().set_virtual_atoms(va);

      //To check for breaks
      // if(it == begin) continue;
      // unsigned resid = (S.get_graph())[*it].res_id;
      // it--;

      // if((S.get_graph())[*it].res_id != (resid - 1))
      //   chain.back().set_break_flag();
      // it++;
    }
}

template <class Traits>
void
T_Kpax_workflow<Traits>::
get_conformation(Conformation& C, const Covalent_structure& S)
{
  C.assign(std::distance(S.particles_begin(), S.particles_end())*3, 0);

  for(typename Covalent_structure::Particles_iterator it = S.particles_begin();
      it != S.particles_end();
      it++)
    {
      C[S.get_model_position(*it)*3] = S.get_graph()[*it].atom->x();
      C[S.get_model_position(*it)*3+1] = S.get_graph()[*it].atom->y();
      C[S.get_model_position(*it)*3+2] = S.get_graph()[*it].atom->z();
    }
  // for(typename Covalent_structure::Particles_iterator it = S.particles_begin();
  //     it != S.particles_end();
  //     it++)
  //   {
  //     C.push_back(((S.get_graph())[*it].atom)->x());
  //     C.push_back(((S.get_graph())[*it].atom)->y());
  //     C.push_back(((S.get_graph())[*it].atom)->z());
  //   }
}

template <class Traits>
void
T_Kpax_workflow<Traits>::
load_chain_one(void)
{
  Conformation C;

  //We get the covalent structure and the conformation
  const Covalent_structure& S = s_file_loader->get_covalent_structure(0);
  this->get_conformation(C, S);

  //We load the chain
  load_chain(this->m_chain_one, S, C);
}

template <class Traits>
void
T_Kpax_workflow<Traits>::
load_chain_two(void)
{
  Conformation C;

  //We get the covalent structure and the conformation
  const Covalent_structure& S = s_file_loader->get_covalent_structure(1);
  this->get_conformation(C, S);

  //We load the chain
  load_chain(this->m_chain_two, S, C);
}

template <class Traits>
void
T_Kpax_workflow<Traits>::
initialize(void)
{
  Alignment_module& alignment = (Alignment_module&) this->m_workflow.get_module(m_alignment_module);

  //load the chains
  this->load_chain_one();

  this->load_chain_two();

  //add it to the alignment engine module
  alignment.get_first_structure() = &this->m_chain_one;
  alignment.get_second_structure() = &this->m_chain_two;
}

template <class Traits>
std::string
T_Kpax_workflow<Traits>::
make_prefixed_filename(const std::string& name)
{
  std::string prefix = this->m_workflow.get_output_prefix();
  std::ostringstream filename;
  filename << prefix << "_" << name;
  return filename.str();
}


template <class Traits>
void
T_Kpax_workflow<Traits>::
build(void)
{
  this->m_alignment_module = this->m_workflow.template register_module<Alignment_module>("KPAX");
  this->s_file_loader = this->m_workflow.template add_loader<File_loader>("Covalent structure loader");
  this->m_workflow.set_end_module(m_alignment_module);
  this->m_workflow.set_start_module(m_alignment_module);
}

#endif
