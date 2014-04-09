#ifndef _VORLUME_STATISTICS_HPP_
#define _VORLUME_STATISTICS_HPP_

//List of classes
template <class VorlumeTraits> class T_Restriction_output;
template <class VorlumeTraits> class T_Cavity_output;

template <class VorlumeTraits>
class T_Restriction_output
{

private:

  const typename VorlumeTraits::Union_of_balls_volume_3* m_volume;

  typename VorlumeTraits::Union_of_balls_volume_3::Vertex_handle  m_v;

  bool                                                   m_is_interval;

  unsigned                                               m_digits;

public:

  T_Restriction_output(const typename VorlumeTraits::Union_of_balls_volume_3* volume,
		       typename VorlumeTraits::Union_of_balls_volume_3::Vertex_handle v,
		       bool is_interval,
		       unsigned digits);

public:

  friend class access;
      
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class T_Restriction_output;
  
template <class VorlumeTraits>
class T_Cavity_output
{

private:

  const typename VorlumeTraits::Union_of_balls_volume_3* m_volume;

  unsigned                                               m_index;

  bool                                                   m_is_interval;

  unsigned                                               m_digits;

public:

  T_Cavity_output(const typename VorlumeTraits::Union_of_balls_volume_3* volume,
		  unsigned index, bool is_interval, unsigned digits);

public:

  friend class access;
      
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class T_Cavity_output;
  
//Implementation

template <class VorlumeTraits>
T_Restriction_output<VorlumeTraits>::
T_Restriction_output(const typename VorlumeTraits::Union_of_balls_volume_3* volume,
		     typename VorlumeTraits::Union_of_balls_volume_3::Vertex_handle v,
		     bool is_interval,
		     unsigned digits)
  : m_volume(volume),
    m_v(v),
    m_is_interval(is_interval),
    m_digits(digits)
{
  VorlumeTraits::Serialized_vertex::set_alpha_complex
    (const_cast<typename VorlumeTraits::Alpha_complex*>(&volume->get_alpha_complex()));
}
      
template <class VorlumeTraits>
template<class Archive> 
void
T_Restriction_output<VorlumeTraits>::
save(Archive& ar, const unsigned version)const
{
  typename VorlumeTraits::Union_of_balls_volume_3::FT_output 
    area = this->m_volume->area(this->m_v);
  typename VorlumeTraits::Union_of_balls_volume_3::FT_output 
    volume = this->m_volume->volume(this->m_v);

  typename VorlumeTraits::Serialized_vertex v_ser(this->m_v);
  ar << boost::serialization::make_nvp("particle", v_ser);
  bool is_buried = this->m_volume->is_buried(this->m_v);
  ar << boost::serialization::make_nvp("is_buried", is_buried);
  if(this->m_is_interval)
    {
      double inf = volume.inf();
      std::ostringstream oss_inf_vol;
      oss_inf_vol << std::setprecision(this->m_digits) << inf;
      std::string inf_vol = oss_inf_vol.str();
      double sup = volume.sup();
      std::ostringstream oss_sup_vol;
      oss_sup_vol << std::setprecision(this->m_digits) << sup;
      std::string sup_vol = oss_sup_vol.str();
      ar <<  boost::serialization::make_nvp("total_volume_inf", inf_vol);
      ar <<  boost::serialization::make_nvp("total_volume_sup", sup_vol);
      inf = area.inf();
      std::ostringstream oss_inf_area;
      oss_inf_area << std::setprecision(this->m_digits) << inf;
      std::string inf_area = oss_inf_area.str();
      sup = area.sup();
      std::ostringstream oss_sup_area;
      oss_sup_area << std::setprecision(this->m_digits) << sup;
      std::string sup_area = oss_sup_area.str();
      ar <<  boost::serialization::make_nvp("total_area_inf", inf_area);
      ar <<  boost::serialization::make_nvp("total_area_sup", sup_area);
    }
  else
    {
      double d = CGAL::to_double(volume);
      std::ostringstream oss_vol;
      oss_vol << std::setprecision(this->m_digits) << d;
      std::string vol = oss_vol.str();
      ar <<  boost::serialization::make_nvp("total_volume", vol);
      d = CGAL::to_double(area);
      std::ostringstream oss_area;
      oss_area << std::setprecision(this->m_digits) << d;
      std::string area_s = oss_area.str();
      ar <<  boost::serialization::make_nvp("total_area", area_s);
    }
}

template <class VorlumeTraits>
template<class Archive> 
void
T_Restriction_output<VorlumeTraits>::
load(Archive& ar, const unsigned version)
{
}

template <class VorlumeTraits>
T_Cavity_output<VorlumeTraits>::
T_Cavity_output(const typename VorlumeTraits::Union_of_balls_volume_3* volume,
		unsigned index, bool is_interval, unsigned digits)
  : m_volume(volume),
    m_index(index),
    m_is_interval(is_interval),
    m_digits(digits)
{
}
      
template <class VorlumeTraits>
template<class Archive> 
void
T_Cavity_output<VorlumeTraits>::
save(Archive& ar, const unsigned version)const
{
  typename VorlumeTraits::Union_of_balls_volume_3::FT_output 
    area = this->m_volume->area(this->m_index);
  if(this->m_is_interval)
    {
      double inf = area.inf();
      std::ostringstream oss_inf_area;
      oss_inf_area << std::setprecision(this->m_digits) << inf;
      std::string inf_area = oss_inf_area.str();
      double sup = area.sup();
      std::ostringstream oss_sup_area;
      oss_sup_area << std::setprecision(this->m_digits) << sup;
      std::string sup_area = oss_sup_area.str();
      ar <<  boost::serialization::make_nvp("total_area_inf", inf_area);
      ar <<  boost::serialization::make_nvp("total_area_sup", sup_area);
    }
  else
    {
      double d = CGAL::to_double(area);
      std::ostringstream oss_area;
      oss_area << std::setprecision(this->m_digits) << d;
      std::string area_s = oss_area.str();
      ar <<  boost::serialization::make_nvp("total_area", area_s);
    }
}

template <class VorlumeTraits>
template<class Archive> 
void
T_Cavity_output<VorlumeTraits>::
load(Archive& ar, const unsigned version)
{
}


#endif
