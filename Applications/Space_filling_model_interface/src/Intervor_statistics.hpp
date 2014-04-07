#ifndef _INTERVOR_STATISTICS_HPP_
#define _INTERVOR_STATISTICS_HPP_

//List of classes
template <class IntervorTraits> class T_Intervor_toolbox;
template <class IntervorTraits> class T_Bicolor_interface_output;
template <class IntervorTraits> class T_Mediated_interface_output;
template <class IntervorTraits> class T_Tricolor_interface_output;

template <class IntervorTraits>
class T_Intervor_toolbox
{
  struct Is_less_particle
  {
    inline bool operator()(const typename IntervorTraits::Particle_traits::Particle_base* p, 
			   const typename IntervorTraits::Particle_traits::Particle_base* q)const
    {return *p < *q;} 
  };
public:

  template <class InputIterator>
  inline unsigned get_number_of_buried_particles(const typename IntervorTraits::Alpha_complex& A,
						 InputIterator begin, InputIterator end)const;
  
  //Compute the area of the surface of exposed atoms of partner label
  //at the interface defined by [begin, end)
  template <class InputIterator>
  inline double compute_buried_surface_area(InputIterator begin, InputIterator end)const;
  
  template <class InputIterator>
  inline double compute_area(const typename IntervorTraits::Alpha_complex& A,
			     InputIterator begin, InputIterator end,
			     typename IntervorTraits::Partner_label_traits::Label label)const;
  
  template <class InputIterator>
  inline double compute_perimeter(const typename IntervorTraits::Alpha_complex& A,
				  InputIterator begin, InputIterator end)const;
  
  template <class InputIterator, class Archive>
  inline void dump_buried_surface_areas(InputIterator begin, InputIterator end,
					typename IntervorTraits::Partner_label_traits::Label label,
					Archive& ar)const;
  
  template <class InputIterator, class Archive>
  inline void dump_areas(const typename IntervorTraits::Alpha_complex& A,
			 InputIterator begin, InputIterator end,
			 typename IntervorTraits::Partner_label_traits::Label label,
			 Archive& ar)const;
  
  template <class InputIterator, class Archive>
  inline void dump_perimeters(const typename IntervorTraits::Alpha_complex& A,
			      InputIterator begin, InputIterator end,
			      Archive& ar)const;

};

template <class IntervorTraits>
class T_Bicolor_interface_output
{

private:

  const typename IntervorTraits::Bicolor_interface& m_bi;

  const typename IntervorTraits::Alpha_complex&     m_A;

  bool                                              m_bsa;

public:

  T_Bicolor_interface_output(const typename IntervorTraits::Bicolor_interface& bi,
			     const typename IntervorTraits::Alpha_complex& A);

public:

  friend class access;
      
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class T_Bicolor_interface_output;

template <class IntervorTraits>
class T_Mediated_interface_output
{

private:

  const typename IntervorTraits::Mediated_interface& m_mi;

  const typename IntervorTraits::Alpha_complex&      m_A;

  bool                                               m_bsa;

public:

  T_Mediated_interface_output(const typename IntervorTraits::Mediated_interface& mi,
			      const typename IntervorTraits::Alpha_complex& A);

public:

  friend class access;
      
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class T_Mediated_interface_output;

template <class IntervorTraits>
class T_Tricolor_interface_output
{

private:

  const typename IntervorTraits::Tricolor_interface& m_ti;

  const typename IntervorTraits::Alpha_complex&      m_A;

  bool                                               m_bsa;

public:

  T_Tricolor_interface_output(const typename IntervorTraits::Tricolor_interface& ti,
			      const typename IntervorTraits::Alpha_complex& A);

public:

  friend class access;
      
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class T_Tricolor_interface_output;
  
//Implementation

template <class IntervorTraits>
template <class InputIterator>
unsigned
T_Intervor_toolbox<IntervorTraits>::
get_number_of_buried_particles(const typename IntervorTraits::Alpha_complex& A,
			       InputIterator begin, InputIterator end)const
{
  int k = 0;
  for(InputIterator it = begin; it != end; it++)
    if(A.classify(*it) == IntervorTraits::Alpha_complex::INTERIOR)
      k++;
  return k;
}

template <class IntervorTraits>
template <class InputIterator>
double 
T_Intervor_toolbox<IntervorTraits>::
compute_area(const typename IntervorTraits::Alpha_complex& A,
	     InputIterator begin, InputIterator end,
	     typename IntervorTraits::Partner_label_traits::Label label)const
{
  typename IntervorTraits::Get_area get_area(A);
  typename IntervorTraits::Alpha_complex::FT area = 0;
  for(InputIterator it = begin; it != end; it++)
    {
      bool compute_area = false;
      typename IntervorTraits::Partner_label_traits::Label label_1;
      typename IntervorTraits::Partner_label_traits::Label label_2;
      if((*it).get<0>()->is_partner())
	{
	  typename IntervorTraits::Partner_label_traits::Label label_1 = (*it).get<0>()->get_partner_label();
	  while(label_1 != label &&
		label_1 != IntervorTraits::Partner_label_traits::get_parent_of(label_1))
	    label_1 = IntervorTraits::Partner_label_traits::get_parent_of(label_1);
	  if(label_1 == label)
	    compute_area = true;
	}
      if(!compute_area && (*it).get<1>()->is_partner())
	{
	  typename IntervorTraits::Partner_label_traits::Label label_2 = (*it).get<1>()->get_partner_label();
	  while(label_2 != label &&
		label_2 != IntervorTraits::Partner_label_traits::get_parent_of(label_2))
	    label_2 = IntervorTraits::Partner_label_traits::get_parent_of(label_2);
	  if(label_2 == label)
	    compute_area = true;
	}
      if(compute_area) 
	{
	  typename IntervorTraits::Alpha_complex::Cell_handle c;
	  int i, j;
	  A.is_edge((*it).get<0>(), (*it).get<1>(), c, i, j);
	  typename IntervorTraits::Alpha_complex::Edge e(c, i, j);
	  assert(!A.is_infinite(e));
	  area += get_area(e);
	}
    }
  return CGAL::to_double(area);
}

template <class IntervorTraits>
template <class InputIterator>
double 
T_Intervor_toolbox<IntervorTraits>::
compute_buried_surface_area(InputIterator begin, InputIterator end)const
{
  std::set<typename IntervorTraits::Particle_traits::Particle_base*, Is_less_particle> particles;
  for(InputIterator it = begin; it != end; it++)
    particles.insert(&**it);
  double area = 0;
  // typename IntervorTraits::Union_of_balls_volume_3::FT_output area = 0;
  // for(typename IntervorTraits::Union_of_balls_volume_3::Union_of_balls_boundary_3::Face_iterator 
  // 	it = volume.get_boundary().faces_begin(); it != volume.get_boundary().faces_end(); it++)
  //   if(it->is_exterior() && 
  //      particles.find(&*it->get_dual_simplex()) != particles.end())
  //     {
  // 	area += volume.area(it);
  //     }

  return CGAL::to_double(area);
}
  
template <class IntervorTraits>
template <class InputIterator>
double 
T_Intervor_toolbox<IntervorTraits>::
compute_perimeter(const typename IntervorTraits::Alpha_complex& A,
		  InputIterator begin, InputIterator end)const
{
  typename IntervorTraits::Get_squared_length get_squared_length(A);
  double perimeter = 0;
  for(InputIterator it = begin; it != end; it++)
    {
      typename IntervorTraits::Alpha_complex::Cell_handle c;
      int i, j, k;
      A.is_facet((*it).get<0>(), (*it).get<1>(), (*it).get<2>(), c, i, j, k);
      typename IntervorTraits::Alpha_complex::Facet f(c, 6 - (i + j + k));
      assert(!A.is_infinite(f));
      perimeter += CGAL::sqrt(CGAL::to_double(get_squared_length(f)));
    }
  return perimeter;
}

template <class IntervorTraits>
template <class InputIterator, class Archive>
void 
T_Intervor_toolbox<IntervorTraits>::
dump_buried_surface_areas(InputIterator begin, InputIterator end,
			  typename IntervorTraits::Partner_label_traits::Label label,
			  Archive& ar)const
{
  std::list<double> areas;
  double total_area = 0;
  for(InputIterator it = begin; it != end; it++)
    {
      areas.push_back(this->compute_buried_surface_area((*it).particles_begin(label), (*it).particles_end(label)));
      total_area += areas.back();
    }
  std::string lstr = "_of_" + IntervorTraits::Partner_label_traits::to_string(label);
  std::string tot_area_str = "total_buried_surface_area" + lstr;
  std::string area_cc_str = "buried_surface_area_per_connected_component" + lstr;
  ar << boost::serialization::make_nvp(tot_area_str.c_str(), total_area);
  ar << boost::serialization::make_nvp(area_cc_str.c_str(), areas);
}

template <class IntervorTraits>
template <class InputIterator, class Archive>
void 
T_Intervor_toolbox<IntervorTraits>::
dump_areas(const typename IntervorTraits::Alpha_complex& A,
	   InputIterator begin, InputIterator end,
	   typename IntervorTraits::Partner_label_traits::Label label,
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
  std::string lstr = "_with_" + IntervorTraits::Partner_label_traits::to_string(label);
  std::string tot_area_str = "total_area" + lstr;
  std::string area_cc_str = "area_per_connected_component" + lstr;
  ar << boost::serialization::make_nvp(tot_area_str.c_str(), total_area);
  ar << boost::serialization::make_nvp(area_cc_str.c_str(), areas);
}

template <class IntervorTraits>
template <class InputIterator, class Archive>
void 
T_Intervor_toolbox<IntervorTraits>::
dump_perimeters(const typename IntervorTraits::Alpha_complex& A,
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

template <class IntervorTraits>
T_Bicolor_interface_output<IntervorTraits>::
T_Bicolor_interface_output(const typename IntervorTraits::Bicolor_interface& bi,
			   const typename IntervorTraits::Alpha_complex& A)
  : m_bi(bi),
    m_A(A),
    m_bsa(false)
{
}
      
template <class IntervorTraits>
template<class Archive> 
void
T_Bicolor_interface_output<IntervorTraits>::
save(Archive& ar, const unsigned version)const
{
  T_Intervor_toolbox<IntervorTraits> toolbox;

  std::string first_partner_str = IntervorTraits::Partner_label_traits::to_string(this->m_bi.get_first_partner()).c_str();
  std::string second_partner_str = IntervorTraits::Partner_label_traits::to_string(this->m_bi.get_second_partner()).c_str();
    
  std::string interface_str = first_partner_str + second_partner_str + "_interface";
  std::string stats_str = interface_str + "_statistics";
  typename IntervorTraits::Bicolor_interface_statistics_serialization bis(this->m_bi);
  ar << boost::serialization::make_nvp(stats_str.c_str(), bis);
  unsigned k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_bi.particles_begin(this->m_bi.get_first_partner()), this->m_bi.particles_end(this->m_bi.get_first_partner()));
  std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);
  
  k = this->m_bi.get_number_of_particles(this->m_bi.get_first_partner()) - k;
  std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);
  
  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_bi.particles_begin(this->m_bi.get_second_partner()), this->m_bi.particles_end(this->m_bi.get_second_partner()));
  std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_bi.get_number_of_particles(this->m_bi.get_second_partner()) - k;
  std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  toolbox.dump_perimeters
    (this->m_A, this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(), this->m_bi.get_first_partner(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(), this->m_bi.get_second_partner(), ar);
  if(this->m_bsa)
    {
      toolbox.dump_buried_surface_areas
	(this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(),
	 this->m_bi.get_first_partner(), ar);
      toolbox.dump_buried_surface_areas
	(this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(),
	 this->m_bi.get_second_partner(), ar);
    }
  
  typename IntervorTraits::Bicolor_interface_details_serialization bid(this->m_bi);
  std::string details_str = interface_str + "_details";
  ar << boost::serialization::make_nvp(details_str.c_str(), bid);

}

template <class IntervorTraits>
template<class Archive> 
void
T_Bicolor_interface_output<IntervorTraits>::
load(Archive& ar, const unsigned version)
{
}

template <class IntervorTraits>
T_Mediated_interface_output<IntervorTraits>::
T_Mediated_interface_output(const typename IntervorTraits::Mediated_interface& mi,
			    const typename IntervorTraits::Alpha_complex& A)
  : m_mi(mi),
    m_A(A),
    m_bsa(false)
{
}

template <class IntervorTraits>
template<class Archive> 
void
T_Mediated_interface_output<IntervorTraits>::
save(Archive& ar, const unsigned version)const
{
  T_Intervor_toolbox<IntervorTraits> toolbox;

  std::string first_partner_str = IntervorTraits::Partner_label_traits::to_string(this->m_mi.get_first_partner()).c_str();
  std::string second_partner_str = IntervorTraits::Partner_label_traits::to_string(this->m_mi.get_second_partner()).c_str();
  std::string mediator_str = IntervorTraits::Mediator_label_traits::to_string(this->m_mi.get_mediator()).c_str();

  std::string interface_str = 
    first_partner_str + mediator_str + "-" + second_partner_str + mediator_str  + "_interface";

  std::string stats_str = interface_str + "_statistics";
  typename IntervorTraits::Mediated_interface_statistics_serialization mis(this->m_mi);
  ar << boost::serialization::make_nvp(stats_str.c_str(), mis);
  unsigned k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_mi.particles_begin(this->m_mi.get_first_partner()), this->m_mi.particles_end(this->m_mi.get_first_partner()));
  std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);

  k = this->m_mi.get_number_of_particles(this->m_mi.get_first_partner()) - k;
  std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);

  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_mi.particles_begin(this->m_mi.get_second_partner()), this->m_mi.particles_end(this->m_mi.get_second_partner()));
  std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_mi.get_number_of_particles(this->m_mi.get_second_partner()) - k;
  std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_mi.particles_begin(this->m_mi.get_mediator()), this->m_mi.particles_end(this->m_mi.get_second_partner()));
  std::string nb_buried_m = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_mi.get_number_of_particles(this->m_mi.get_mediator()) - k;
  std::string nb_exposed_m = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  toolbox.dump_perimeters
    (this->m_A, this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(), this->m_mi.get_first_partner(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(), this->m_mi.get_second_partner(), ar);
  if(this->m_bsa)
    {
  toolbox.dump_buried_surface_areas
    (this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(),
     this->m_mi.get_first_partner(), ar);
  toolbox.dump_buried_surface_areas
    (this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(),
     this->m_mi.get_second_partner(), ar);
    }

  typename IntervorTraits::Mediated_interface_details_serialization mid(this->m_mi);
  std::string details_str = interface_str + "_details";
  ar << boost::serialization::make_nvp(details_str.c_str(), mid);

}

template <class IntervorTraits>
template<class Archive> 
void
T_Mediated_interface_output<IntervorTraits>::
load(Archive& ar, const unsigned version)
{
}

template <class IntervorTraits>
T_Tricolor_interface_output<IntervorTraits>::
T_Tricolor_interface_output(const typename IntervorTraits::Tricolor_interface& ti,
			    const typename IntervorTraits::Alpha_complex& A)
  : m_ti(ti),
    m_A(A),
    m_bsa(false)
{
}
      
template <class IntervorTraits>
template<class Archive> 
void
T_Tricolor_interface_output<IntervorTraits>::
save(Archive& ar, const unsigned version)const
{
  T_Intervor_toolbox<IntervorTraits> toolbox;
  std::string first_partner_str = IntervorTraits::Partner_label_traits::to_string(this->m_ti.get_first_partner()).c_str();
  std::string second_partner_str = IntervorTraits::Partner_label_traits::to_string(this->m_ti.get_second_partner()).c_str();
  std::string mediator_str = IntervorTraits::Mediator_label_traits::to_string(this->m_ti.get_mediator()).c_str();

  std::string interface_str = 
    first_partner_str + second_partner_str + mediator_str  + "_interface";

  std::string stats_str = interface_str + "_statistics";
  typename IntervorTraits::Tricolor_interface_statistics_serialization tis(this->m_ti);
  ar << boost::serialization::make_nvp(stats_str.c_str(), tis);
  unsigned k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_ti.particles_begin(this->m_ti.get_first_partner()), this->m_ti.particles_end(this->m_ti.get_first_partner()));
  std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);

  k = this->m_ti.get_number_of_particles(this->m_ti.get_first_partner()) - k;
  std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);

  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_ti.particles_begin(this->m_ti.get_second_partner()), this->m_ti.particles_end(this->m_ti.get_second_partner()));
  std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_ti.get_number_of_particles(this->m_ti.get_second_partner()) - k;
  std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_ti.particles_begin(this->m_ti.get_mediator()), this->m_ti.particles_end(this->m_ti.get_second_partner()));
  std::string nb_buried_m = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_ti.get_number_of_particles(this->m_ti.get_mediator()) - k;
  std::string nb_exposed_m = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  toolbox.dump_perimeters
    (this->m_A, this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(), this->m_ti.get_first_partner(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(), this->m_ti.get_second_partner(), ar);
  if(this->m_bsa)
    {
      toolbox.dump_buried_surface_areas
	(this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(),
	 this->m_ti.get_first_partner(), ar);
      toolbox.dump_buried_surface_areas
	(this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(),
	 this->m_ti.get_second_partner(), ar);
    }

  typename IntervorTraits::Tricolor_interface_details_serialization tid(this->m_ti);
  std::string details_str = interface_str + "_details";
  ar << boost::serialization::make_nvp(details_str.c_str(), tid);

}

template <class IntervorTraits>
template<class Archive> 
void
T_Tricolor_interface_output<IntervorTraits>::
load(Archive& ar, const unsigned version)
{
}

#endif
