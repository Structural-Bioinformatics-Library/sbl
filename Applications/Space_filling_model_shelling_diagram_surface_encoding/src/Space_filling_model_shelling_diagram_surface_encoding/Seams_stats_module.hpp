#ifndef _SEAMS_STATS_MODULE_HPP_
#define _SEAMS_STATS_MODULE_HPP_

/**
   \file Seams_stats_module.hpp

   \brief Compute the length of the seams(circle arcs) between labels

   \author Simon Marillet
 */

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_MAP_HPP_
#define _BOOST_SERIALIZATION_MAP_HPP_
#include <boost/serialization/map.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_VECTOR_HPP_
#define _BOOST_SERIALIZATION_VECTOR_HPP_
#include <boost/serialization/vector.hpp>
#endif

#ifndef _MOLECULAR_SYSTEM_H_
#define _MOLECULAR_SYSTEM_H_
#include <ESBTL/molecular_system.h>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class  T_Seams_stats_module;
    /**
       \addModule{, T_Seams_stats_module, Module computing the length
       of the seams (i.e. circle arcs) between the labeled parts of the
       partners,

       Requires the boundaries of ther partners and the correponsing
       Is_in_patch predicate.
       
       }
    */
    template <class ModuleTraits>
    class  T_Seams_stats_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Seams_stats_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                               Base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:
      
      //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
      typedef typename ModuleTraits::Union_of_balls_boundary_3     Boundary;

      //! Predicate checking that an input face of the boundary has its ball on a given patch.
      typedef typename ModuleTraits::Is_in_patch       Is_in_patch;      

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input boundary of all the 3D balls.
      Boundary*                   m_boundary;

      //! Input predicate checking that a face on the boundary corresponds to a ball in a given patch.
      Is_in_patch*                                 m_is_in_patch;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{


    public:

      //! Constructs the module with default parameters, and no input / output.
      inline T_Seams_stats_module(void);


      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Seams_stats_module(const Self& other);

      //! \endcond
      
      //! @}
      //! \name Input Accessors
      //! @{
    
    public:
      
      //! Reference to a pointer over the input boundary.
      inline Boundary*& get_boundary(void);

      //! Reference to a pointer over the predicate representing the input patch.
      inline Is_in_patch*& get_is_in_patch(void);
      
    public:
      //! \name Mandatory Requirements
      //! @{

      //! Runs the module following the input options.
      void run(bool verbose = true, std::ostream& out = std::cout);

      //! Checks that al the input options were set
      bool is_runnable(void)const;

      //! Reports high-level statistics on the module.
      void statistics(std::ostream& out);

      //! Clones the object using the copy constructor.
      Self* clone(void)const;

      //! Returns the name of the package.
      std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
      
    public:

      inline void report(const std::string& prefix);

      //! @}

    };//end class Module_base
    
    // Implementation

    template <class ModuleTraits>
    T_Seams_stats_module<ModuleTraits>::
    T_Seams_stats_module(void):
      m_boundary(NULL),
      m_is_in_patch(NULL)
    {}

    template <class ModuleTraits>
    T_Seams_stats_module<ModuleTraits>::
    T_Seams_stats_module(const Self& other):
      m_boundary(other.m_boundary),
      m_is_in_patch(other.m_is_in_patch)
    {}

    template <class ModuleTraits>
    typename T_Seams_stats_module<ModuleTraits>::Boundary*&
    T_Seams_stats_module<ModuleTraits>::
    get_boundary(void)
    {
      return this->m_boundary; 
    }

    template <class ModuleTraits>
    typename T_Seams_stats_module<ModuleTraits>::Is_in_patch*&
    T_Seams_stats_module<ModuleTraits>::
    get_is_in_patch(void)
    {
      return this->m_is_in_patch; 
    }
    
    template <class ModuleTraits>
    void
    T_Seams_stats_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {}

    template <class ModuleTraits>
    bool
    T_Seams_stats_module<ModuleTraits>::
    is_runnable(void)const
    {
      // check that we have our initial data
      if(this->m_boundary == NULL || this->m_is_in_patch == NULL)
	return false;

      // check that there is at least one face in the data
      if(this->m_boundary->faces_begin() == this->m_boundary->faces_end())
	return false;

      // check that at least one face in the data belongs to the patch
      for(typename Boundary::Face_iterator 
	    it = this->m_boundary->faces_begin(); it != this->m_boundary->faces_end(); it++)
	if((*this->m_is_in_patch)(it))
	  return true;

      return false;
    }

    template <class ModuleTraits>
    T_Seams_stats_module<ModuleTraits>*
    T_Seams_stats_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    void
    T_Seams_stats_module<ModuleTraits>::
    statistics(std::ostream& out)
    {}

    template <class ModuleTraits>
    std::string
    T_Seams_stats_module<ModuleTraits>::
    get_name(void)const
    {
      return ("SBL::Modules::T_Seams_stats_module");
    }

    
    template <class ModuleTraits>
    void
    T_Seams_stats_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      typename Boundary::Halfedge_iterator start = this->m_boundary->halfedges_begin(),
	                                   end   = this->m_boundary->halfedges_end(),
	                                   it;
      typedef  CGAL::Exact_spherical_kernel_3                                SK;
      // Inexact computations fail because it triggers assertion for exact computations
      // typedef CGAL::Simple_cartesian<double>                          K;
      // typedef CGAL::Algebraic_kernel_for_spheres_2_3<K::FT>           AK;
      // typedef CGAL::Spherical_kernel_3<K, AK>                         SK;
      
      // Necessary to compute the circular arc length with the right orientation (not provided by CGAL)
      typedef SBL::GT::T_Spherical_kernel_extension_3<SK> Spherical_kernel_extension_3;
      typedef typename Spherical_kernel_extension_3::T_Construct_circular_arc_squared_length_3<> Construct_circular_arc_squared_length_3;
      Construct_circular_arc_squared_length_3 construct_squared_length;

      typedef typename ModuleTraits::Particle_traits::Molecular_system::Atom Atom;

      // number / length of edges  between a pair of labels
      std::map<std::pair<std::string, std::string>, double> frontiers_between_labels_lengths;
      std::map<std::string, double> frontier_length_by_residue;

      // iterate over the boundary's halfedges
      for(it = start; it != end; ++it)
	{ 
	  // get opposite halfedge (and therefore the opposite particle)
	  typename Boundary::Halfedge_iterator opposite = it->opposite();
	  if ((*this->m_is_in_patch)(it->face()))
	    {
	      std::string label1 = ModuleTraits::Partner_labels_traits::to_string(it->face()->get_dual_simplex()->get_particle().get_partner_label());
	      std::string label2 = ModuleTraits::Partner_labels_traits::to_string(opposite->face()->get_dual_simplex()->get_particle().get_partner_label());
	      CGAL::internal::Circular_arc_3<SK> circular_arc = this->m_boundary->template get_circular_arc<SK>(it);
	      int labels_cmp_value = label1.compare(label2);
	      
	      // reorder
	      if(labels_cmp_value > 0)
		label1.swap(label2);

	      // atoms have different labels: we have a frontier
	      if (labels_cmp_value != 0)
		{
		  double frontier_length = CGAL::sqrt(construct_squared_length(circular_arc));
		  
		  frontiers_between_labels_lengths[std::make_pair(label1, label2)] += frontier_length;

		  // no need to take car of the the opposite atom
		  // since it will be visited along with the opposite
		  // halfedge
		  const Atom &atom = it->face()->get_dual_simplex()->get_particle();
		  std::stringstream ss;
		  ss << atom.chain_identifier() << "_"
		     << atom.residue_sequence_number() << "_"
		     << atom.insertion_code();
		  // const Atom &atom2 = opposite->face()->get_dual_simplex()->get_particle();
		    frontier_length_by_residue[ss.str()] += frontier_length;
		  // frontier_length_by_residue[std::make_pair(atom2.residue_sequence_number(), atom2.insertion_code())] += frontier_length;
		}
	    }
	}

      // divide by 2 because we iterates over halfedges and
      // therefore counted halfedges instead of edges
      for (std::map<std::pair<std::string, std::string>, double>::iterator it = frontiers_between_labels_lengths.begin(); 
	   it != frontiers_between_labels_lengths.end(); ++it)
	{ it->second /=  2; }

      std::stringstream fss_length;
      fss_length << prefix << "_frontiers_between_labels_lengths.xml";
      std::ofstream ofs_length(fss_length.str().c_str());
      assert(ofs_length.good());
      // scope to close the archive before the file handle
      {
	boost::archive::xml_oarchive oa(ofs_length);
	oa << boost::serialization::make_nvp("frontiers_between_labels_lengths", frontiers_between_labels_lengths);
      }
      ofs_length.close();

      std::stringstream fss_by_residue_length;
      fss_by_residue_length << prefix << "_frontiers_between_labels_by_residue_lengths.xml";
      std::ofstream ofs_by_residue_length(fss_by_residue_length.str().c_str());
      assert(ofs_by_residue_length.good());
      // scope to close the archive before the file handle
      {
	boost::archive::xml_oarchive oa(ofs_by_residue_length);
	oa << boost::serialization::make_nvp("frontier_length_by_residue", frontier_length_by_residue);
      }
      ofs_by_residue_length.close(); 
    }

  }//end namespace Modules

}//end namespace SBL

#endif
