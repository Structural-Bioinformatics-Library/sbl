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
#ifndef _SBL_MODULES_TERTIARY_QUATERNARY_STRUCTURE_ANNOTATOR_MODULE_HPP_
#define _SBL_MODULES_TERTIARY_QUATERNARY_STRUCTURE_ANNOTATOR_MODULE_HPP_

/**
\file Tertiary_quaternary_structure_annotator_module.hpp
   \brief Module building the Biochemical Interfaces Graph of a molecular structure.
   \author  Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: ??\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_CSB_TERTIARY_QUATERNARY_STRUCTURE_ANNOTATOR_HPP_
#include <SBL/CSB/Tertiary_quaternary_structure_annotator.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif
#ifndef _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#define _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#include <boost/graph/adj_list_serialize.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#include <SBL/IO/ChimeraX_viewer.hpp>
#endif

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _SBL_IO_POINT_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Point_3_molecular_view.hpp>
#endif

#ifndef _SBL_IO_TEXT_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Text_molecular_view.hpp>
#endif

namespace SBL
{
  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits> 
    class T_Tertiary_quaternary_structure_annotator_module; 

    /**
       \sbl_add_package_main_class{Tertiary_quaternary_structure_annotator,  T_Tertiary_quaternary_structure_annotator_module,
       Module building the Biochemical Interfaces Graph of a molecular structure.,

       \details 

       \tparam ModuleTraits Traits class defining the types T_Tertiary_quaternary_structure_annotator_module::Particle_traits from the concept \sbl_ref_package{ParticleTraits} \,  and T_Tertiary_quaternary_structure_annotator_module::Label_traits from the concept \sbl_ref_package{MolecularSystemLabelsTraits} .
       } 
    */
    template <class ModuleTraits>
    class T_Tertiary_quaternary_structure_annotator_module : public SBL::Modules::Module_base
    {
      //Types

    public:

      typedef T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>    Self;

      typedef SBL::Modules::Module_base                                         Base;

    public:

      typedef typename ModuleTraits::Particle_traits                         Particle_traits;
  
      typedef typename ModuleTraits::Label_traits                            Label_traits;

      typedef SBL::CSB::T_Tertiary_quaternary_structure_annotator<Particle_traits, Label_traits>
      TQS_annotator;

      typedef typename TQS_annotator::Molecular_model                        Molecular_model;
  
      typedef typename TQS_annotator::Interfaces_graph                       Interfaces_graph;

    private:

      typedef boost::graph_traits<Interfaces_graph>                          Graph_traits;

      typedef typename Graph_traits::edge_iterator                           Interfaces_graph_edges_iterator;
      
      //! \name Attributes
      //! @{
    
    private:

      //! Input data structure representing the geometry and the
      //! topology of the molecule.
      const Molecular_model* m_model;

      //! Output Interfaces Graph.
      Interfaces_graph       m_graph;

      static std::string     s_bif_viewer_name;

      static bool            s_internal;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Tertiary_quaternary_structure_annotator_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Tertiary_quaternary_structure_annotator_module(const Self& other);

      //! Deletes the \sbl_eql{\alpha}-complex.
      inline ~T_Tertiary_quaternary_structure_annotator_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      // //! Reference to the representation of the molecule.
      inline const Molecular_model*& get_molecular_model(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output Interfaces Graph.
      inline Interfaces_graph& get_interfaces_graph(void);

      //! Reference to the output Interfaces Graph.
      inline const Interfaces_graph& get_interfaces_graph(void)const;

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

      //! \copydoc SBL::Modules::Module_base::add_options(void)
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Internal Methods
      //! @{

    private:
  
      template <class InputIterator, class MolecularViewer>
      inline void report_interfaces_graph(InputIterator begin, InputIterator end, MolecularViewer& viewer);

      //! @}
  
    };//end class T_Tertiary_quaternary_structure_annotator_module
  
    //Implementation

    //!   \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    std::string T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::s_bif_viewer_name = "none";

    template <class ModuleTraits>
    bool T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::s_internal = false;

    template <class ModuleTraits>
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    T_Tertiary_quaternary_structure_annotator_module(void)
      : Base()
    {
    }

    template <class ModuleTraits>
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    T_Tertiary_quaternary_structure_annotator_module(const Self& other)
      : Base(other)
    {
    }

    template <class ModuleTraits>
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    ~T_Tertiary_quaternary_structure_annotator_module(void)
    {
    }

    //!   \endcond

    template <class ModuleTraits>
    const typename T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::Molecular_model*&
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    get_molecular_model(void)
    {
      return this->m_model;
    }

    template <class ModuleTraits>
    const typename T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::Interfaces_graph&
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    get_interfaces_graph(void)const
    {
      return this->m_graph;
    }

    template <class ModuleTraits>
    typename T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::Interfaces_graph&
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    get_interfaces_graph(void)
    {
      return this->m_graph;
    }

    template <class ModuleTraits>
    void
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_graph.clear();
      TQS_annotator annotator;
      this->m_graph = annotator(*this->m_model, Self::s_internal);
    }

    template <class ModuleTraits>
    bool
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_model != NULL;
    }

    template <class ModuleTraits>
    void
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      unsigned nb_ss_bonds = 0;
      unsigned nb_cov_bonds = 0;
      unsigned nb_missing_bonds = 0;
      unsigned nb_salt_bridges = 0;
      for(Interfaces_graph_edges_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
	switch(boost::get(boost::edge_weight, this->m_graph, *it))
	  {
	  case TQS_annotator::COVALENT_BOND : nb_cov_bonds++;break;
	  case TQS_annotator::SS_BOND : nb_ss_bonds+=boost::get(boost::edge_name, this->m_graph, *it).bonds.size();break;
	  case TQS_annotator::SALT_BRIDGE : nb_salt_bridges+=boost::get(boost::edge_name, this->m_graph, *it).bonds.size();break;
	  case TQS_annotator::MISSING_BOND :nb_missing_bonds++; break;
	  case TQS_annotator::NONE_BOND : break;
	  }
      out << "Found " << (nb_cov_bonds + nb_missing_bonds + nb_ss_bonds + nb_salt_bridges) << " bonds / bridges over " << boost::num_edges(this->m_graph) << " biochemical interfaces : "<< std::endl;
      out << "-- " << nb_cov_bonds << " covalent bonds (by pairs of residues)"<< std::endl;
      out << "-- " << nb_missing_bonds << " missing covalent bonds (by pairs of residues)"<< std::endl;
      out << "-- " << nb_ss_bonds << " ss bonds"<< std::endl;
      out << "-- " << nb_salt_bridges << " salt bridges"<< std::endl;
    }

    template <class ModuleTraits>
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>*
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    get_name(void)const
    {
      return "Tertiary_quaternary_structure_annotator";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Biochemichal Interfaces Finder");
      options.add_options()
	("salt-distance",
	 boost::program_options::value<double>(&TQS_annotator::Salt_bridges_finder::s_threshold)->default_value(4), "Distance threshold for salt bridges -- default 4 A.")
	("salt-use-center-of-mass",
	 boost::program_options::bool_switch(&TQS_annotator::Salt_bridges_finder::s_use_center_of_mass),
	 "Use the center of mass for distance calculations.")
	("internal-biochem-annotations",
	 boost::program_options::bool_switch(&Self::s_internal)->implicit_value(true)->default_value(false), "Add also SS bonds and salt bridges within a vertex")
	("bbif-viewer",
	 boost::program_options::value<std::string>(&Self::s_bif_viewer_name)->default_value("none"), "Viewer for the binary interfaces graph (vmd, pymol, chimerax or none)");
      return options;
    }

    template <class ModuleTraits>
    bool
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      if(Self::s_bif_viewer_name.compare("vmd") != 0 && Self::s_bif_viewer_name.compare("pymol") != 0 && Self::s_bif_viewer_name.compare("chimerax") != 0 && Self::s_bif_viewer_name.compare("none") != 0)
	{
	  message = "Error: molecular viewer should be vmd, pymol, chimerax or none !";
	  return false;
	}
      return Base::check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      if(TQS_annotator::Salt_bridges_finder::s_threshold != 4)
	{
	  std::ostringstream oss;
	  oss << TQS_annotator::Salt_bridges_finder::s_threshold;
	  std::string v = oss.str();
	  std::size_t i = v.find_first_of('.');
	  if(i != std::string::npos)
	    v = v.replace(i, 1, "dot");
	  prefix += "_salt_distance_" + v + "_";
	}
      if(TQS_annotator::Salt_bridges_finder::s_use_center_of_mass)
	prefix += "_use_center_of_mass_";
      if(Self::s_internal)
	prefix += "_internal_";
      return prefix;
    }

    template <class ModuleTraits>
    template <class InputIterator, class MolecularViewer>
    void
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    report_interfaces_graph(InputIterator begin, InputIterator end, MolecularViewer& viewer)
    {
      //Draw the SS bonds
      std::list<std::pair<typename CGAL::Cartesian<double>::Point_3, typename CGAL::Cartesian<double>::Point_3> > ss_bonds;
      for(Interfaces_graph_edges_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
      	if(boost::get(boost::edge_weight, this->m_graph, *it) == TQS_annotator::SS_BOND)
      	  {
      	    typename TQS_annotator::Bond_rep_set& br = boost::get(boost::edge_name, this->m_graph, *it);
      	    for(typename std::list<typename TQS_annotator::Bond_rep>::const_iterator jt = br.bonds.begin(); jt != br.bonds.end(); jt++)
      	      {
      		//Find the sulfures for each residue.
      		const typename Molecular_model::Chain::Atom* p1 = NULL;
      		const typename Molecular_model::Chain::Atom* p2 = NULL;
      		for(InputIterator kt = begin; kt != end; kt++)
      		  {
      		    if(kt->chain_identifier() == jt->chain_id_1 &&
      		       kt->residue_sequence_number() == jt->res_id_1 && 
      		       kt->insertion_code() == jt->ins_code_1 && 
      		       kt->element().compare("S") == 0)
      		      p1 = &*kt;
      		    if(kt->chain_identifier() == jt->chain_id_2 &&
      		       kt->residue_sequence_number() == jt->res_id_2 && 
      		       kt->insertion_code() == jt->ins_code_2 && 
      		       kt->element().compare("S") == 0)
      		      p2 = &*kt;
      		    if(p1 != NULL && p2 != NULL)
      		      break;
      		  }
      		ss_bonds.push_back(std::make_pair(typename CGAL::Cartesian<double>::Point_3(p1->x(), p1->y(), p1->z()),
      						  typename CGAL::Cartesian<double>::Point_3(p2->x(), p2->y(), p2->z())));
      	      }
      	  }
        
      viewer.set_graphics_color("red");
      viewer << std::make_pair("S-S", std::make_pair(ss_bonds.begin(), ss_bonds.end()));
      viewer.finalize_molecule();
  
      // Draw the salt bridges
      std::list<std::pair<typename CGAL::Cartesian<double>::Point_3, typename CGAL::Cartesian<double>::Point_3> > salt_bridges;
      for(Interfaces_graph_edges_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
      	if(boost::get(boost::edge_weight, this->m_graph, *it) == TQS_annotator::SALT_BRIDGE)
      	  {
      	    typename TQS_annotator::Bond_rep_set& br = boost::get(boost::edge_name, this->m_graph, *it);
      	    for(typename std::list<typename TQS_annotator::Bond_rep>::const_iterator jt = br.bonds.begin(); jt != br.bonds.end(); jt++)
      	      {
      		//Find the atoms involved on the DE and RKH residues
		const typename Molecular_model::Chain::Atom* p1 = NULL;
      		const typename Molecular_model::Chain::Atom* p2 = NULL;
      		for(InputIterator kt = begin; kt != end; kt++)
      		  {
      		    if(kt->chain_identifier() == jt->chain_id_1 &&
      		       kt->residue_sequence_number() == jt->res_id_1 && 
      		       kt->insertion_code() == jt->ins_code_1 && 
      		       (kt->atom_name().compare("OD2") == 0 ||
      			kt->atom_name().compare("OE2") == 0))
      		      p1 = &*kt;
      		    if(kt->chain_identifier() == jt->chain_id_2 &&
      		       kt->residue_sequence_number() == jt->res_id_2 &&  
      		       kt->insertion_code() == jt->ins_code_2 && 
      		       (kt->atom_name().compare("NH1") == 0 || kt->atom_name().compare("NH2") == 0 ||
      			kt->atom_name().compare("NZ") == 0 ||
      			kt->atom_name().compare("ND1") == 0) || kt->atom_name().compare("NE2"))
      		      p2 = &*kt;
      		    if(p1 != NULL && p2 != NULL)
      		      break;
      		  }
      		salt_bridges.push_back(std::make_pair(typename CGAL::Cartesian<double>::Point_3(p1->x(), p1->y(), p1->z()),
      						      typename CGAL::Cartesian<double>::Point_3(p2->x(), p2->y(), p2->z())));
      	      }
      	  }
      viewer.set_graphics_color("blue");
      viewer << std::make_pair("S-B", std::make_pair(salt_bridges.begin(), salt_bridges.end()));
      viewer.finalize_molecule();

    }

    template <class ModuleTraits>
    void
    T_Tertiary_quaternary_structure_annotator_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      SBL::Modules::Module_base::check_filesystem_directory_exists(prefix);
      
      // Dumping the dot file for graphviz
      std::ofstream out((prefix + "_biochemical_interfaces_graph.dot").c_str());
      TQS_annotator::print(this->m_graph, out);
      out.close();

      std::ofstream out_xml((prefix + "_biochemical_interfaces_graph.xml").c_str());
      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);
      *xml  << boost::serialization::make_nvp("interfaces_graph", this->m_graph);
      delete xml;
      out_xml.close();

      if(Self::s_bif_viewer_name.compare("vmd") == 0)
	{
	  std::ofstream* vmd_out = new std::ofstream((prefix + "_biochemical_interfaces_graph.vmd").c_str());
	  SBL::IO::VMD_viewer* vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
	  vmd_viewer->set_cloning(true);
	  this->report_interfaces_graph(this->m_model->atoms_begin(), this->m_model->atoms_end(), *vmd_viewer);
	  delete vmd_viewer;
	  delete vmd_out;
	}
      else if(Self::s_bif_viewer_name.compare("pymol") == 0)
	{
	  std::ofstream* pymol_out = new std::ofstream((prefix + "_biochemical_interfaces_graph.py").c_str());
	  SBL::IO::PyMOL_viewer* pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
	  this->report_interfaces_graph(this->m_model->atoms_begin(), this->m_model->atoms_end(), *pymol_viewer);
	  // delete pymol_viewer;
	  delete pymol_out;

	}
      else if(Self::s_bif_viewer_name.compare("chimerax") == 0)
	{
	  std::ofstream* chimerax_out = new std::ofstream((prefix + "_biochemical_interfaces_graph_chimerax.py").c_str());
	  SBL::IO::ChimeraX_viewer* chimerax_viewer = new SBL::IO::ChimeraX_viewer(*chimerax_out);
	  this->report_interfaces_graph(this->m_model->atoms_begin(), this->m_model->atoms_end(), *chimerax_viewer);
	  // delete chimerax_viewer;
	  delete chimerax_out;

	}
    }
    
  }//end namespace Modules
  
}//end namespace SBL

#endif
