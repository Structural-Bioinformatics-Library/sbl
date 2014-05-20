#ifndef _SPACE_FILLING_MODEL_INTERFACE_STATISTICS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_STATISTICS_HPP_

/**
\file Space_filling_model_interface_statistics.hpp

   \brief Definition of some statistics on an interface.

   \author Tom Dreyfus

 */

//List of classes
template <class SpaceFillingModelInterfaceTraits> class T_Space_filling_model_interface_toolbox;


/**
   \addPackageInternalComponent{Space_filling_model_interface, 

   \class T_Space_filling_model_interface_toolbox

   \brief Toolbox for computing some statistics on an interface.

   \tparam SpaceFillingModelInterfaceTraits Traits class defining the types used in the package.
   } 
  */
template <class SpaceFillingModelInterfaceTraits>
class T_Space_filling_model_interface_toolbox
{

  //Types

private:

  typedef T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> Self;

  struct Is_less_particle;

  //! \name Computations
  //! @{

private:
  
  //! Compute the area of the surface of exposed atoms of partner label at the interface defined by [begin, end).
  template <class InputIterator>
  inline double compute_buried_surface_area(InputIterator begin, InputIterator end)const;

public:

  //! Compute the number of buried particles of thealpha-complex in the range [begin, end).
  template <class InputIterator>
  inline unsigned get_number_of_buried_particles(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
						 InputIterator begin, InputIterator end)const;
  
  //! Compute the area of the Voronoi interface defined by the range of contacts in [begin, end).
  template <class InputIterator>
  inline double compute_area(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			     InputIterator begin, InputIterator end,
			     typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label)const;
  
  //! Compute the perimeter of the Voronoi interface defined by the interface boundaries in [begin, end).
  template <class InputIterator>
  inline double compute_perimeter(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
				  InputIterator begin, InputIterator end)const;
  
  //! \brief Compute the curvature of two Voronoi faces incident to an input Voronoi edge.
  //! \details The two Voronoi faces are determined by the two first,
  //! and two last particles representing the Voronoi edge. The
  //! orientation of the Delauny edges dual of the Voronoi faces is
  //! determined such that the source is the particle having the input
  //! label.
  template <class Contact3>
  inline double compute_curvature(const typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,	
				  const Contact3& v_edge,
				  const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A)const;

  //! \brief Compute the curvatures of the interface define by the input range of Voronoi edges, seen from the input label side.
  template <class InputIterator, class OutputIterator>
  inline OutputIterator compute_curvatures(const typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
					   InputIterator begin, InputIterator end,
					   const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
					   bool is_signed,
					   OutputIterator out)const;
  
  //! \brief Compute the mean curvature of the interface define by the input range of Voronoi edges, seen from the input label side.
  template <class InputIterator>
  inline double compute_mean_signed_curvature(const typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
					      InputIterator begin, InputIterator end,
					      const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A)const;
  
  //! \brief Compute the mean curvature of the interface define by the input range of Voronoi edges, seen from the input label side.
  template <class InputIterator>
  inline double compute_mean_unsigned_curvature(const typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
						InputIterator begin, InputIterator end,
						const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A)const;

  //! @}
  //! \name Output
  //! @{

private:
  
  //! Serialize in an archive the buried surface area of the partner defined by particles in [begin, end).
  template <class InputIterator, class Archive>
  inline void dump_buried_surface_areas(InputIterator begin, InputIterator end,
					typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
					Archive& ar)const;

public:

  template <class MolecularInterface, class InputIterator, class Archive>
  inline void dump_mean_curvatures_per_cc(const MolecularInterface& interface,
					  InputIterator begin, InputIterator end,
					  const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
					  Archive& ar, const std::string& tag )const;

  template <class MolecularInterface, class Archive>
  inline void dump_mean_curvatures(const MolecularInterface& interface,
				   const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
				   Archive& ar)const;
  
  //! Serialize in an archive the area of the Voronoi interface defined by contacts in [begin, end).
  template <class InputIterator, class Archive>
  inline void dump_areas(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			 InputIterator begin, InputIterator end,
			 typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
			 Archive& ar)const;
  
  //! Serialize in an archive the perimeter of the Voronoi interface defined by the interface boundaries in [begin, end).
  template <class InputIterator, class Archive>
  inline void dump_perimeters(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			      InputIterator begin, InputIterator end,
			      Archive& ar)const;

  //! @}

};//end class T_Space_filling_model_interface_toolbox

//Implementation

//! Predicate comparing two given particles.
template <class SpaceFillingModelInterfaceTraits>
struct T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
  Is_less_particle
{

  //Types

public:

  typedef Is_less_particle Self;

  //! \name Functors
  //! @{

public:

  //! Compare two particles using their naturel ordering.
  inline bool operator()(const typename SpaceFillingModelInterfaceTraits::Particle_traits::Particle_base* p, 
			 const typename SpaceFillingModelInterfaceTraits::Particle_traits::Particle_base* q)const
  {
    return *p < *q;
  } 

  //! @}

};//end struct Is_less_particle

template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator>
unsigned
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
get_number_of_buried_particles(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			       InputIterator begin, InputIterator end)const
{
  int k = 0;
  for(InputIterator it = begin; it != end; it++)
    if(A.classify(*it) == SpaceFillingModelInterfaceTraits::Alpha_complex::INTERIOR)
      k++;
  return k;
}

template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator>
double 
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
compute_area(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
	     InputIterator begin, InputIterator end,
	     typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label)const
{
  typename SpaceFillingModelInterfaceTraits::Get_area get_area(A);
  typename SpaceFillingModelInterfaceTraits::Alpha_complex::FT area = 0;
  for(InputIterator it = begin; it != end; it++)
    {
      bool compute_area = false;
      typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label_1;
      typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label_2;
      if((*it).get<0>()->is_partner())
	{
	  typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label_1 = (*it).get<0>()->get_partner_label();
	  while(label_1 != label &&
		label_1 != SpaceFillingModelInterfaceTraits::Partner_label_traits::get_parent_of(label_1))
	    label_1 = SpaceFillingModelInterfaceTraits::Partner_label_traits::get_parent_of(label_1);
	  if(label_1 == label)
	    compute_area = true;
	}
      if(!compute_area && (*it).get<1>()->is_partner())
	{
	  typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label_2 = (*it).get<1>()->get_partner_label();
	  while(label_2 != label &&
		label_2 != SpaceFillingModelInterfaceTraits::Partner_label_traits::get_parent_of(label_2))
	    label_2 = SpaceFillingModelInterfaceTraits::Partner_label_traits::get_parent_of(label_2);
	  if(label_2 == label)
	    compute_area = true;
	}
      if(compute_area) 
	{
	  typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle c;
	  int i, j;
	  A.is_edge((*it).get<0>(), (*it).get<1>(), c, i, j);
	  typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge e(c, i, j);
	  assert(!A.is_infinite(e));
	  area += get_area(e);
	}
    }
  return CGAL::to_double(area);
}

template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator>
double 
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
compute_buried_surface_area(InputIterator begin, InputIterator end)const
{
  std::set<typename SpaceFillingModelInterfaceTraits::Particle_traits::Particle_base*, Is_less_particle> particles;
  for(InputIterator it = begin; it != end; it++)
    particles.insert(&**it);
  double area = 0;
  // typename SpaceFillingModelInterfaceTraits::Union_of_balls_volume_3::FT_output area = 0;
  // for(typename SpaceFillingModelInterfaceTraits::Union_of_balls_volume_3::Union_of_balls_boundary_3::Face_iterator 
  // 	it = volume.get_boundary().faces_begin(); it != volume.get_boundary().faces_end(); it++)
  //   if(it->is_exterior() && 
  //      particles.find(&*it->get_dual_simplex()) != particles.end())
  //     {
  // 	area += volume.area(it);
  //     }

  return CGAL::to_double(area);
}
  
template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator>
double 
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
compute_perimeter(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
		  InputIterator begin, InputIterator end)const
{
  typename SpaceFillingModelInterfaceTraits::Get_squared_length get_squared_length(A);
  double perimeter = 0;
  for(InputIterator it = begin; it != end; it++)
    {
      typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle c;
      int i, j, k;
      A.is_facet((*it).get<0>(), (*it).get<1>(), (*it).get<2>(), c, i, j, k);
      typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet f(c, 6 - (i + j + k));
      assert(!A.is_infinite(f));
      perimeter += CGAL::sqrt(CGAL::to_double(get_squared_length(f)));
    }
  return perimeter;
}
  
template <class SpaceFillingModelInterfaceTraits>
template <class Contact3>
double 
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
compute_curvature(const typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
		  const Contact3& v_edge,
		  const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A)const
{
  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest forest;

  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Particle_handle p = v_edge.get<0>();
  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Particle_handle q = v_edge.get<1>();
  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Particle_handle r = v_edge.get<2>();

  //Check that the orientation of Delaunay edges is correct (from input label to others).
  bool reversed_orientation = false;
  if(!q->is_partner() || (q->get_partner_label() != label && !forest.is_ancestor(label, q->get_partner_label())))
    {
      assert(p->is_partner() && (p->get_partner_label() == label || forest.is_ancestor(label, p->get_partner_label())));
      assert(r->is_partner() && (r->get_partner_label() == label || forest.is_ancestor(label, r->get_partner_label())));
      reversed_orientation = true;
    }

  typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle cell;
  int i, j, k;

  //p, q, and r define a facet of the alpha-complex.
  if(!A.is_facet(p, q, r, cell, i, j, k))
    assert(false);

  typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet facet(cell, 6 - (i + j + k));

  //we do not compute the curvature of a facet that is not interior since the dual is infinite...
  if(A.classify(facet) != SpaceFillingModelInterfaceTraits::Alpha_complex::INTERIOR)
    return 0;

  //todo: take account of orientation.
  typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge edge_1(cell, j, i);
  typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge edge_2(cell, j, k);

  //Length of the Voronoi edge dual of the facet.
  double length_edge = CGAL::sqrt(CGAL::to_double(typename SpaceFillingModelInterfaceTraits::Get_squared_length(A)(facet)));

  //Length of the edges dual of the Voronoi faces.
  double length_face_1 = CGAL::sqrt(CGAL::to_double((p->point().point() - q->point().point()).squared_length()));
  double length_face_2 = CGAL::sqrt(CGAL::to_double((r->point().point() - q->point().point()).squared_length()));

  //Dot product of the edges dual of the Voronoi faces.
  double dot_product = (p->point().point() - q->point().point())*(r->point().point() - q->point().point());

  //Angle and curvature
  double angle = (reversed_orientation ? -1 : 1)*std::acos(dot_product / (length_face_1*length_face_2));
  return angle*length_edge;
}
  
template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator, class OutputIterator>
OutputIterator
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
compute_curvatures(const typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
		   InputIterator begin, InputIterator end,
		   const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A, bool is_signed,
		   OutputIterator out)const
{
  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest forest;
  for(InputIterator it = begin; it != end; it++)
    {
      bool particle_one_in_partner   = ((*it).first.get<0>()->is_partner() && 
					((*it).first.get<0>()->get_partner_label() == label || 
					 forest.is_ancestor(label, (*it).first.get<0>()->get_partner_label())));
      bool particle_two_in_partner   = ((*it).first.get<1>()->is_partner() && 
					((*it).first.get<1>()->get_partner_label() == label || 
					 forest.is_ancestor(label, (*it).first.get<1>()->get_partner_label())));
      bool particle_three_in_partner = ((*it).first.get<2>()->is_partner() && 
					((*it).first.get<2>()->get_partner_label() == label || 
					 forest.is_ancestor(label, (*it).first.get<2>()->get_partner_label())));
      if(particle_two_in_partner || (particle_one_in_partner && particle_three_in_partner))
	{
	  double curvature = this->compute_curvature(label, (*it).first, A);
	  if(!is_signed && curvature < 0)
	    curvature *= -1;
	  *out = curvature;
	  out++;
	}
    }

  return out;
}
  
template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator>
double
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
compute_mean_unsigned_curvature(const typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
				InputIterator begin, InputIterator end,
				const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A)const
{
  std::vector<double> unsigned_curvatures;
  this->compute_curvatures(label, begin, end, A, false, std::back_inserter(unsigned_curvatures));
  // return std::accumulate(unsigned_curvatures.begin(), unsigned_curvatures.end(), 0.) / unsigned_curvatures.size();
  return std::accumulate(unsigned_curvatures.begin(), unsigned_curvatures.end(), 0.);
}
  
template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator>
double
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
compute_mean_signed_curvature(const typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
			      InputIterator begin, InputIterator end,
			      const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A)const
{
  std::vector<double> signed_curvatures;
  this->compute_curvatures(label, begin, end, A, true, std::back_inserter(signed_curvatures));
  // return std::accumulate(signed_curvatures.begin(), signed_curvatures.end(), 0.) / signed_curvatures.size();
  return std::accumulate(signed_curvatures.begin(), signed_curvatures.end(), 0.);
}

template <class SpaceFillingModelInterfaceTraits>
template <class MolecularInterface, class InputIterator, class Archive>
void 
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
dump_mean_curvatures_per_cc(const MolecularInterface& interface,
			    InputIterator begin, InputIterator end,
			    const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			    Archive& ar, const std::string& tag)const
{
  double mean_signed_curvature_cc_1 = this->compute_mean_signed_curvature(interface.get_first_partner(), begin, end, A);
  double mean_signed_curvature_cc_2 = this->compute_mean_signed_curvature(interface.get_second_partner(), begin, end, A);
  double mean_unsigned_curvature_cc_1 = this->compute_mean_unsigned_curvature(interface.get_first_partner(), begin, end, A);
  double mean_unsigned_curvature_cc_2 = this->compute_mean_unsigned_curvature(interface.get_second_partner(), begin, end, A);
  std::string 
    signed_1_label =  "mean_signed_curvature_of_" + SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(interface.get_first_partner()) + tag;
  std::string
    signed_2_label = "mean_signed_curvature_of_" + SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(interface.get_second_partner()) + tag;
  std::string
    unsigned_1_label = "mean_unsigned_curvature_of_" + SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(interface.get_first_partner()) + tag;
  std::string
    unsigned_2_label = "mean_unsigned_curvature_of_" + SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(interface.get_second_partner()) + tag;
  ar << boost::serialization::make_nvp(signed_1_label.c_str(), mean_signed_curvature_cc_1);
  ar << boost::serialization::make_nvp(signed_2_label.c_str(), mean_signed_curvature_cc_2);
  ar << boost::serialization::make_nvp(unsigned_1_label.c_str(), mean_unsigned_curvature_cc_1);
  ar << boost::serialization::make_nvp(unsigned_2_label.c_str(), mean_unsigned_curvature_cc_2);
}

template <class SpaceFillingModelInterfaceTraits>
template <class MolecularInterface, class Archive>
void 
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
dump_mean_curvatures(const MolecularInterface& interface,
		     const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
		     Archive& ar)const
{
  unsigned i = 0;
  for(typename MolecularInterface::Connected_components_iterator it = interface.connected_components_begin();
      it != interface.connected_components_end(); it++, i++)
    {
      std::ostringstream oss; oss << "_" << i;
      this->dump_mean_curvatures_per_cc(interface, (*it).not_frontier_begin(), (*it).not_frontier_end(), A, ar, oss.str());
    }
  this->dump_mean_curvatures_per_cc(interface, interface.not_frontier_begin(), interface.not_frontier_end(), A, ar, "total");
}

template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator, class Archive>
void 
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
dump_buried_surface_areas(InputIterator begin, InputIterator end,
			  typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
			  Archive& ar)const
{
  std::list<double> areas;
  double total_area = 0;
  for(InputIterator it = begin; it != end; it++)
    {
      areas.push_back(this->compute_buried_surface_area((*it).particles_begin(label), (*it).particles_end(label)));
      total_area += areas.back();
    }
  std::string lstr = "_of_" + SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(label);
  std::string tot_area_str = "total_buried_surface_area" + lstr;
  std::string area_cc_str = "buried_surface_area_per_connected_component" + lstr;
  ar << boost::serialization::make_nvp(tot_area_str.c_str(), total_area);
  ar << boost::serialization::make_nvp(area_cc_str.c_str(), areas);
}

template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator, class Archive>
void 
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
dump_areas(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
	   InputIterator begin, InputIterator end,
	   typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label,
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
  std::string lstr = "_with_" + SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(label);
  std::string tot_area_str = "total_area" + lstr;
  std::string area_cc_str = "area_per_connected_component" + lstr;
  ar << boost::serialization::make_nvp(tot_area_str.c_str(), total_area);
  ar << boost::serialization::make_nvp(area_cc_str.c_str(), areas);
}

template <class SpaceFillingModelInterfaceTraits>
template <class InputIterator, class Archive>
void 
T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits>::
dump_perimeters(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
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

#endif
