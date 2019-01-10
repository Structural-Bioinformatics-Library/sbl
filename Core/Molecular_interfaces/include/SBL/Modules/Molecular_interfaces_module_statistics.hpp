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
#ifndef _MOLECULAR_INTERFACES_MODULE_STATISTICS_HPP_
#define _MOLECULAR_INTERFACES_MODULE_STATISTICS_HPP_

/**
   \file Molecular_interfaces_module_statistics.hpp

   \brief Statistics over components of a molecular interface:

   \author Frederic Cazals and Tom Dreyfus
 */

#ifndef _SBL_GT_DELAUNAY_TRIANGULATION_EXTENSION_3_HPP_
#include <SBL/GT/Delaunay_triangulation_extension_3.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class MolecularStructureClassifier>
    class T_Molecular_interfaces_module_statistics;

    /**
       \sbl_add_package_internal_class{Molecular_interfaces,
       \class T_Molecular_interfaces_module_statistics

       \brief Application's module_statistics for building the alpha-complex of a molecular model..
       }
    */
    template <class MolecularStructureClassifier>
    class T_Molecular_interfaces_module_statistics
    {

      //Types

    public:

      typedef T_Molecular_interfaces_module_statistics<MolecularStructureClassifier> Self;

      typedef typename MolecularStructureClassifier::Molecular_geometric_model_classifier             Molecular_geometric_model_classifier;

      typedef typename Molecular_geometric_model_classifier::Alpha_complex                            Alpha_complex;

      typedef SBL::GT::T_Delaunay_triangulation_extension_3<Alpha_complex>                  Alpha_complex_extension;

      typedef typename Alpha_complex_extension::Get_area_of_dual_of_edge                    Get_area;

      typedef typename Alpha_complex_extension::Get_squared_length_of_dual_of_facet         Get_squared_length;

      typedef typename MolecularStructureClassifier::Molecular_structure_traits             Molecular_structure_traits;

      typedef typename Molecular_structure_traits::Particle_traits                          Particle_traits;

      typedef typename Molecular_structure_traits::Partner_labels_traits                    Partner_labels_traits;

      typedef typename Molecular_structure_traits::Partner_labels_forest                    Partner_labels_forest;

      //! \name Statistics
      //! @{
      
    public:
      
      //! Compute the number of buried particles of thealpha-complex in the range [begin, end).
      template <class InputIterator>
      inline unsigned get_number_of_buried_particles(const Alpha_complex& A,
						     InputIterator begin, InputIterator end)const;
      
      //! Compute the area of the Voronoi interface defined by the range of contacts in [begin, end).
      template <class InputIterator>
      inline double compute_area(const Alpha_complex& A,
				 InputIterator begin, InputIterator end,
				 typename Partner_labels_traits::Label label)const;
      
      //! Compute the perimeter of the Voronoi interface defined by the interface boundaries in [begin, end).
      template <class InputIterator>
      inline double compute_perimeter(const Alpha_complex& A,
				      InputIterator begin, InputIterator end)const;
      
      //! \brief Compute the curvature of two Voronoi faces incident to an input Voronoi edge.
      //! \details The two Voronoi faces are determined by the two first,
      //! and two last particles representing the Voronoi edge. The
      //! orientation of the Delauny edges dual of the Voronoi faces is
      //! determined such that the source is the particle having the input
      //! label.
      template <class Contact3>
      inline double compute_curvature(const typename Partner_labels_traits::Label label,	
				      const Contact3& v_edge,
				      const Alpha_complex& A,
				      const Partner_labels_forest& partners_forest)const;
      
      //! \brief Compute the curvatures of the interface define by the input range of Voronoi edges, seen from the input label side.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator compute_curvatures(const typename Partner_labels_traits::Label label,
					       InputIterator begin, InputIterator end,
					       const Alpha_complex& A,
					       bool is_signed,
					       OutputIterator out)const;
      
      //! \brief Compute the mean curvature of the interface define by the input range of Voronoi edges, seen from the input label side.
      template <class InputIterator>
      inline double compute_mean_signed_curvature(const typename Partner_labels_traits::Label label,
						  InputIterator begin, InputIterator end,
						  const Alpha_complex& A)const;
      
      //! \brief Compute the mean curvature of the interface define by the input range of Voronoi edges, seen from the input label side.
      template <class InputIterator>
      inline double compute_mean_unsigned_curvature(const typename Partner_labels_traits::Label label,
						    InputIterator begin, InputIterator end,
						    const Alpha_complex& A)const;
      //! @}
      //! \name Output
      //! @{
      
    public:

      template <class Interface, class InputIterator, class Archive>
      inline void dump_mean_curvatures_per_cc(const Interface& interface,
					      InputIterator begin, InputIterator end,
					      const Alpha_complex& A,
					      Archive& ar, const std::string& tag)const;

      template <class Interface, class Archive>
      inline void dump_mean_curvatures(const Interface& interface,
				       const Alpha_complex& A,
				       Archive& ar)const;
      
      //! Serialize in an archive the area of the Voronoi interface defined by contacts in [begin, end).
      template <class InputIterator, class Archive>
      inline void dump_areas(const Alpha_complex& A,
			     InputIterator begin, InputIterator end,
			     typename Partner_labels_traits::Label label,
			     Archive& ar)const;
      
      //! Serialize in an archive the perimeter of the Voronoi interface defined by the interface boundaries in [begin, end).
      template <class InputIterator, class Archive>
      inline void dump_perimeters(const Alpha_complex& A,
				  InputIterator begin, InputIterator end,
				  Archive& ar)const;

      //! @}
      
    };//end class T_Molecular_interfaces_module_statistics
  
    //Implementation
      
    template<class MolecularStructureClassifier>
    template <class InputIterator>
    unsigned 
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    get_number_of_buried_particles(const Alpha_complex& A,
				   InputIterator begin, InputIterator end)const
    {
      int k = 0;
      for(InputIterator it = begin; it != end; it++)
	if(A.classify(*it) == Alpha_complex::INTERIOR)
	  k++;
      return k;
    }
      
    template<class MolecularStructureClassifier>
    template <class InputIterator>
    double
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    compute_area(const Alpha_complex& A,
		 InputIterator begin, InputIterator end,
		 typename Partner_labels_traits::Label label)const
    {
      Get_area get_area(A);
      typename Alpha_complex::FT area = 0;
      for(InputIterator it = begin; it != end; it++)
	{
	  bool compute_area = false;
	  if(boost::get<0>(*it)->get_particle().is_partner())
	    {
	      typename Partner_labels_traits::Label label_1 = boost::get<0>(*it)->get_particle().get_partner_label();
	      while(label_1 != label &&
		    label_1 != Partner_labels_traits::get_parent_of(label_1))
		label_1 = Partner_labels_traits::get_parent_of(label_1);
	      if(label_1 == label)
		compute_area = true;
	    }
	  if(!compute_area && boost::get<1>(*it)->get_particle().is_partner())
	    {
	      typename Partner_labels_traits::Label label_2 = boost::get<1>(*it)->get_particle().get_partner_label();
	      while(label_2 != label &&
		    label_2 != Partner_labels_traits::get_parent_of(label_2))
		label_2 = Partner_labels_traits::get_parent_of(label_2);
	      if(label_2 == label)
		compute_area = true;
	    }
	  if(compute_area) 
	    {
	      typename Alpha_complex::Cell_handle c;
	      int i, j;
	      A.is_edge(boost::get<0>(*it), boost::get<1>(*it), c, i, j);
	      typename Alpha_complex::Edge e(c, i, j);
	      assert(!A.is_infinite(e));
	      area += get_area(e);
	    }
	}
      return CGAL::to_double(area);
      
    }      
    
    template<class MolecularStructureClassifier>
    template <class InputIterator>
    double
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    compute_perimeter(const Alpha_complex& A,
		      InputIterator begin, InputIterator end)const
    {
      Get_squared_length get_squared_length(A);
      double perimeter = 0;
      for(InputIterator it = begin; it != end; it++)
	{
	  typename Alpha_complex::Cell_handle c;
	  int i, j, k;
	  A.is_facet(boost::get<0>(*it), boost::get<1>(*it), boost::get<2>(*it), c, i, j, k);
	  typename Alpha_complex::Facet f(c, 6 - (i + j + k));
	  assert(!A.is_infinite(f));
	  perimeter += CGAL::sqrt(CGAL::to_double(get_squared_length(f)));
	}
      return perimeter;
    }
    
    template<class MolecularStructureClassifier>
    template <class Contact3>
    double
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    compute_curvature(const typename Partner_labels_traits::Label label,	
		      const Contact3& v_edge,
		      const Alpha_complex& A,
		      const Partner_labels_forest& partners_forest)const
    {

      typename Alpha_complex::Particle_vertex_handle p = boost::get<0>(v_edge);
      typename Alpha_complex::Particle_vertex_handle q = boost::get<1>(v_edge);
      typename Alpha_complex::Particle_vertex_handle r = boost::get<2>(v_edge);

      //Check that the orientation of Delaunay edges is correct (from input label to others).
      bool reversed_orientation = false;
      if(!q->get_particle().is_partner() || (q->get_particle().get_partner_label() != label && !partners_forest.is_ancestor(label, q->get_particle().get_partner_label())))
	{
	  assert(p->get_particle().is_partner() && (p->get_particle().get_partner_label() == label || partners_forest.is_ancestor(label, p->get_particle().get_partner_label())));
	  assert(r->get_particle().is_partner() && (r->get_particle().get_partner_label() == label || partners_forest.is_ancestor(label, r->get_particle().get_partner_label())));
	  reversed_orientation = true;
	}

      typename Alpha_complex::Cell_handle cell;
      int i, j, k;

      //p, q, and r define a facet of the alpha-complex.
      if(!A.is_facet(p, q, r, cell, i, j, k))
	assert(false);

      typename Alpha_complex::Facet facet(cell, 6 - (i + j + k));

      //we do not compute the curvature of a facet that is not interior since the dual is infinite...
      if(A.classify(facet) != Alpha_complex::INTERIOR)
	return 0;

      //todo: take account of orientation.
      typename Alpha_complex::Edge edge_1(cell, j, i);
      typename Alpha_complex::Edge edge_2(cell, j, k);

      //Length of the Voronoi edge dual of the facet.
      double length_edge = CGAL::sqrt(CGAL::to_double(Get_squared_length(A)(facet)));

      //Length of the edges dual of the Voronoi faces.
      double length_face_1 = CGAL::sqrt(CGAL::to_double((p->point().point() - q->point().point()).squared_length()));
      double length_face_2 = CGAL::sqrt(CGAL::to_double((r->point().point() - q->point().point()).squared_length()));

      //Dot product of the edges dual of the Voronoi faces.
      double dot_product = CGAL::to_double((p->point().point() - q->point().point())*(r->point().point() - q->point().point()));

      //Angle and curvature
      double angle = (reversed_orientation ? -1 : 1)*std::acos(dot_product / (length_face_1*length_face_2));
      return angle*length_edge;
    }
    
    template<class MolecularStructureClassifier>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    compute_curvatures(const typename Partner_labels_traits::Label label,
		       InputIterator begin, InputIterator end,
		       const Alpha_complex& A,
		       bool is_signed,
		       OutputIterator out)const
    {
      Partner_labels_forest partners_forest;
      for(InputIterator it = begin; it != end; it++)
	{
	  bool particle_one_in_partner   = (boost::get<0>((*it).first)->get_particle().is_partner() && 
					    (boost::get<0>((*it).first)->get_particle().get_partner_label() == label || 
					     partners_forest.is_ancestor(label, boost::get<0>((*it).first)->get_particle().get_partner_label())));
	  bool particle_two_in_partner   = (boost::get<1>((*it).first)->get_particle().is_partner() && 
					    (boost::get<1>((*it).first)->get_particle().get_partner_label() == label || 
					     partners_forest.is_ancestor(label, boost::get<1>((*it).first)->get_particle().get_partner_label())));
	  bool particle_three_in_partner = (boost::get<2>((*it).first)->get_particle().is_partner() && 
					    (boost::get<2>((*it).first)->get_particle().get_partner_label() == label || 
					     partners_forest.is_ancestor(label, boost::get<2>((*it).first)->get_particle().get_partner_label())));
	  if(particle_two_in_partner || (particle_one_in_partner && particle_three_in_partner))
	    {
	      double curvature = this->compute_curvature(label, (*it).first, A, partners_forest);
	      if(!is_signed && curvature < 0)
		curvature *= -1;
	      *out = curvature;
	      out++;
	    }
	}

      return out;

    }
      
    template<class MolecularStructureClassifier>
    template <class InputIterator>
    double
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    compute_mean_signed_curvature(const typename Partner_labels_traits::Label label,
				  InputIterator begin, InputIterator end,
				  const Alpha_complex& A)const
    {
      std::vector<double> signed_curvatures;
      this->compute_curvatures(label, begin, end, A, true, std::back_inserter(signed_curvatures));
      return std::accumulate(signed_curvatures.begin(), signed_curvatures.end(), 0.);
    }
      
    template<class MolecularStructureClassifier>
    template <class InputIterator>
    double
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    compute_mean_unsigned_curvature(const typename Partner_labels_traits::Label label,
				    InputIterator begin, InputIterator end,
				    const Alpha_complex& A)const
    {
      std::vector<double> unsigned_curvatures;
      this->compute_curvatures(label, begin, end, A, false, std::back_inserter(unsigned_curvatures));
      return std::accumulate(unsigned_curvatures.begin(), unsigned_curvatures.end(), 0.);
    }

    template<class MolecularStructureClassifier>
    template <class Interface, class InputIterator, class Archive>
    void
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    dump_mean_curvatures_per_cc(const Interface& interface,
				InputIterator begin, InputIterator end,
				const Alpha_complex& A,
				Archive& ar, const std::string& tag)const
    {
      double mean_signed_curvature_cc_1 = this->compute_mean_signed_curvature(interface.get_first_partner(), begin, end, A);
      double mean_signed_curvature_cc_2 = this->compute_mean_signed_curvature(interface.get_second_partner(), begin, end, A);
      double mean_unsigned_curvature_cc_1 = this->compute_mean_unsigned_curvature(interface.get_first_partner(), begin, end, A);
      double mean_unsigned_curvature_cc_2 = this->compute_mean_unsigned_curvature(interface.get_second_partner(), begin, end, A);
      std::string 
	signed_1_label =  "mean_signed_curvature_of_" + Partner_labels_traits::to_string(interface.get_first_partner()) + tag;
      std::string
	signed_2_label = "mean_signed_curvature_of_" + Partner_labels_traits::to_string(interface.get_second_partner()) + tag;
      std::string
	unsigned_1_label = "mean_unsigned_curvature_of_" + Partner_labels_traits::to_string(interface.get_first_partner()) + tag;
      std::string
	unsigned_2_label = "mean_unsigned_curvature_of_" + Partner_labels_traits::to_string(interface.get_second_partner()) + tag;
      ar << boost::serialization::make_nvp(signed_1_label.c_str(), mean_signed_curvature_cc_1);
      ar << boost::serialization::make_nvp(signed_2_label.c_str(), mean_signed_curvature_cc_2);
      ar << boost::serialization::make_nvp(unsigned_1_label.c_str(), mean_unsigned_curvature_cc_1);
      ar << boost::serialization::make_nvp(unsigned_2_label.c_str(), mean_unsigned_curvature_cc_2);
    }

    template<class MolecularStructureClassifier>
    template <class Interface, class Archive>
    void
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    dump_mean_curvatures(const Interface& interface,
			 const Alpha_complex& A,
			 Archive& ar)const
    {
      unsigned i = 0;
      for(typename Interface::Connected_components_iterator it = interface.connected_components_begin();
	  it != interface.connected_components_end(); it++, i++)
	{
	  std::ostringstream oss; oss << "_" << i;
	  this->dump_mean_curvatures_per_cc(interface, (*it).not_frontier_begin(), (*it).not_frontier_end(), A, ar, oss.str());
	}
      this->dump_mean_curvatures_per_cc(interface, interface.not_frontier_begin(), interface.not_frontier_end(), A, ar, "total");
    }

    template<class MolecularStructureClassifier>
    template <class InputIterator, class Archive>
    void
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    dump_areas(const Alpha_complex& A,
	       InputIterator begin, InputIterator end,
	       typename Partner_labels_traits::Label label,
	       Archive& ar)const
    {
      std::list<double> areas;
      double total_area = 0;
      bool is_infinite = false;
      for(InputIterator it = begin; it != end; it++)
	{
	  if(this->compute_perimeter(A, (*it).frontier_begin(), (*it).frontier_end()) < 0)
	    {
	      is_infinite = true;
	      areas.back() = -1;
	    }
	  else
	    {
	      areas.push_back(this->compute_area(A, (*it).contacts_begin(), (*it).contacts_end(), label));
	      total_area += areas.back();
	    }
	}
      if(is_infinite)
	total_area = -1;
      std::string lstr = "_with_" + Partner_labels_traits::to_string(label);
      std::string tot_area_str = "total_spherical_area" + lstr;
      std::string area_cc_str = "spherical_area_per_connected_component" + lstr;
      ar << boost::serialization::make_nvp(tot_area_str.c_str(), total_area);
      ar << boost::serialization::make_nvp(area_cc_str.c_str(), areas);

    }

    template<class MolecularStructureClassifier>
    template <class InputIterator, class Archive>
    void
    T_Molecular_interfaces_module_statistics<MolecularStructureClassifier>::
    dump_perimeters(const Alpha_complex& A,
		    InputIterator begin, InputIterator end,
		    Archive& ar)const
    {
      std::list<double> perimeters;
      double total_perimeter = 0;
      bool is_infinite = false;
      for(InputIterator it = begin; it != end; it++)
	{
	  perimeters.push_back(this->compute_perimeter(A, (*it).frontier_begin(), (*it).frontier_end()));
	  if(perimeters.back() < 0)
	    is_infinite = true;
	  else
	    total_perimeter += perimeters.back();
	}
      if(is_infinite)
	total_perimeter = -1;
      ar << boost::serialization::make_nvp("total_perimeter", total_perimeter);
      ar << boost::serialization::make_nvp("perimeter_per_connected_component", perimeters);
    }

  }//end namespace Modules

}//end namespace SBL

#endif
