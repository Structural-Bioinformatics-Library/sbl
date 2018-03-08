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
#ifndef _MOTIF_DISTANCE_COMPUTER_MODULE_HPP_
#define _MOTIF_DISTANCE_COMPUTER_MODULE_HPP_

/**
   \file Motif_distance_computer_module.hpp

   \brief Module computing the motif distance between two structures. 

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

#ifndef _SBL_CSB_CALPHA_RANK_COMPUTER_HPP_
#include <SBL/CSB/Calpha_rank_computer.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SET_HPP_
#include <boost/serialization/set.hpp>
#endif

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Motif_distance_computer_module;


    template <class ModuleTraits>
    class T_Motif_distance_computer_module : public SBL::Modules::Module_base
    {
      //Types

    public:

      typedef ModuleTraits                                                  Module_traits;

      typedef T_Motif_distance_computer_module<Module_traits>               Self;

      typedef SBL::Modules::Module_base                                     Base;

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
      typedef typename Module_traits::Structure                            Structure;

      typedef typename ModuleTraits::Motif_distance_computer               Motif_distance_computer;

      typedef typename Motif_distance_computer::Seed_iterator              Seed_iterator;

      typedef std::pair<Structure*, Structure*>                            Motif_pairing;


      typedef boost::archive::xml_oarchive                                 Archive;
  
    private:

      //! The motif distance computer
      Motif_distance_computer                                              m_motif_distance_computer;

      //! The motif distance
      double                                                               m_motif_distance;

      //! All the motifs found 
      std::vector<Motif_pairing>                                           m_structural_motifs;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      inline T_Motif_distance_computer_module(void);

      inline T_Motif_distance_computer_module(const Self& other);

      //! \endcond
  
      //! @}
      //! \name Input Accessors
      //! @{

      inline void add_motif_pair(Motif_pairing pair) {this->m_structural_motifs.push_back(pair); };

      //! @}
      //! \name Output Accessors
      //! @{

      inline double get_motif_distance() {return this->m_motif_distance; };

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

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      // //! \copydoc SBL::Modules::Module_base::get_output_prefix
      // inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);

    public:

      //! @}
      //! \name Internal public methods
      //! @{

      inline void compute_seeds(const Structure& struct_1, const Structure& struct_2);

      template <class OutputIterator>
      inline void get_all_seeds(OutputIterator out);

      template <class OutputIterator>
      inline void get_all_component_seeds(unsigned i, OutputIterator out);

      inline unsigned get_num_components() {return this->m_motif_distance_computer.get_num_components(); };

      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);
      //! @}

    };//end class T_Motif_distance_computer_module

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    T_Motif_distance_computer_module<ModuleTraits>::
    T_Motif_distance_computer_module(void)
      : Base()
    {
    };

    template <class ModuleTraits>
    T_Motif_distance_computer_module<ModuleTraits>::
    T_Motif_distance_computer_module(const Self& other)
      : Base()
    {
    };

    //! \endcond

    template <class ModuleTraits>
    bool
    T_Motif_distance_computer_module<ModuleTraits>::
    is_runnable(void) const
    {
      return this->m_structural_motifs.size() > 0;
    };


    template <class ModuleTraits>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      for(typename std::vector<Motif_pairing>::iterator it = this->m_structural_motifs.begin();
          it != this->m_structural_motifs.end();
          it++)
        this->m_motif_distance_computer.add_structural_motif(it->first, it->second);

      this->m_motif_distance = this->m_motif_distance_computer.compute_distance();
    };

    template <class ModuleTraits>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      std::cout << "Number of structural motifs: " << this->m_structural_motifs.size() << std::endl;
      std::cout << "Number of motif graph components: " << this->m_motif_distance_computer.get_num_components() << std::endl;
      std::cout << "Flexible lRMSD: " << this->m_motif_distance << std::endl;
    };

    template <class ModuleTraits>
    typename T_Motif_distance_computer_module<ModuleTraits>::
    Self*
    T_Motif_distance_computer_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Motif_distance_computer_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Motif_distance_computer_module";
    };

    template <class ModuleTraits>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "motif_graph.xml").c_str());

      { // To make sure the archive closes
        Archive ar(out);
        ar & boost::serialization::make_nvp("combined_lrmsd_module", *this);
      }// To make sure the archive closes

      out.close();
    };

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Motif_distance_computer_module<ModuleTraits>::
    add_options(void)const
    {
      return boost::program_options::options_description();
    }

    template <class ModuleTraits>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    compute_seeds(const Structure& struct_1, const Structure& struct_2)
    {
      this->m_motif_distance_computer(struct_1, struct_2);
    };

    template <class ModuleTraits>
    template <class OutputIterator>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    get_all_seeds(OutputIterator out)
    {
      std::copy(this->m_motif_distance_computer.seeds_begin(), this->m_motif_distance_computer.seeds_end(), out);
    };

    template <class ModuleTraits>
    template <class OutputIterator>
    void
    T_Motif_distance_computer_module<ModuleTraits>::
    get_all_component_seeds(unsigned i, OutputIterator out)
    {
      assert(i < this->m_motif_distance_computer.get_num_components());
      Seed_iterator it = this->m_motif_distance_computer.seeds_begin(i);
      std::copy(this->m_motif_distance_computer.seeds_begin(i), this->m_motif_distance_computer.seeds_end(i), out);
    };

    template<class ModuleTraits>
    void 
    T_Motif_distance_computer_module<ModuleTraits>::
    serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("combined_lrmsd", this->m_motif_distance);
      ar & boost::serialization::make_nvp("motif_graph", this->m_motif_distance_computer);
    };

  }//end namespace Modules

}//end namespace SBL

#endif
