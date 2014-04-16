#ifndef _CONFORMATIONAL_CLUSTERING_OUTPUT_SERIALIZATION_HPP_
#define _CONFORMATIONAL_CLUSTERING_OUTPUT_SERIALIZATION_HPP_

//List of classes
template <class ConformationalClusteringTraits, class GetVolume> class T_Conformational_clustering_restriction_output_serialization;
template <class ConformationalClusteringTraits, class GetVolume> class T_Conformational_clustering_cavity_output_serialization;

template <class ConformationalClusteringTraits, class GetVolume>
class T_Conformational_clustering_restriction_output_serialization
{

private:

  const GetVolume* m_volume;

  typename GetVolume::Vertex_handle  m_v;

  bool                                                   m_is_interval;

  unsigned                                               m_digits;

public:

  T_Conformational_clustering_restriction_output_serialization(const GetVolume* volume,
		       typename GetVolume::Vertex_handle v,
		       bool is_interval,
		       unsigned digits);

public:

  friend class access;
      
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class T_Conformational_clustering_restriction_output_serialization;
  
template <class ConformationalClusteringTraits, class GetVolume>
class T_Conformational_clustering_cavity_output_serialization
{

private:

  const GetVolume* m_volume;

  unsigned                                               m_index;

  bool                                                   m_is_interval;

  unsigned                                               m_digits;

public:

  T_Conformational_clustering_cavity_output_serialization(const GetVolume* volume,
		  unsigned index, bool is_interval, unsigned digits);

public:

  friend class access;
      
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class T_Conformational_clustering_cavity_output_serialization;
  
//Implementation

template <class ConformationalClusteringTraits, class GetVolume>
T_Conformational_clustering_restriction_output_serialization<ConformationalClusteringTraits, GetVolume>::
T_Conformational_clustering_restriction_output_serialization(const GetVolume* volume,
		     typename GetVolume::Vertex_handle v,
		     bool is_interval,
		     unsigned digits)
  : m_volume(volume),
    m_v(v),
    m_is_interval(is_interval),
    m_digits(digits)
{
  ConformationalClusteringTraits::Serialized_vertex::set_alpha_complex
    (const_cast<typename ConformationalClusteringTraits::Alpha_complex*>(&volume->get_alpha_complex()));
}
      
template <class ConformationalClusteringTraits, class GetVolume>
template<class Archive> 
void
T_Conformational_clustering_restriction_output_serialization<ConformationalClusteringTraits, GetVolume>::
save(Archive& ar, const unsigned version)const
{
  typename GetVolume::FT_output area = this->m_volume->area(this->m_v);
  typename GetVolume::FT_output volume = this->m_volume->volume(this->m_v);

  typename ConformationalClusteringTraits::Serialized_vertex v_ser(this->m_v);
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

template <class ConformationalClusteringTraits, class GetVolume>
template<class Archive> 
void
T_Conformational_clustering_restriction_output_serialization<ConformationalClusteringTraits, GetVolume>::
load(Archive& ar, const unsigned version)
{
}

template <class ConformationalClusteringTraits, class GetVolume>
T_Conformational_clustering_cavity_output_serialization<ConformationalClusteringTraits, GetVolume>::
T_Conformational_clustering_cavity_output_serialization(const GetVolume* volume,
		unsigned index, bool is_interval, unsigned digits)
  : m_volume(volume),
    m_index(index),
    m_is_interval(is_interval),
    m_digits(digits)
{
}
      
template <class ConformationalClusteringTraits, class GetVolume>
template<class Archive> 
void
T_Conformational_clustering_cavity_output_serialization<ConformationalClusteringTraits, GetVolume>::
save(Archive& ar, const unsigned version)const
{
  typename GetVolume::FT_output area = this->m_volume->area(this->m_index);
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

template <class ConformationalClusteringTraits, class GetVolume>
template<class Archive> 
void
T_Conformational_clustering_cavity_output_serialization<ConformationalClusteringTraits, GetVolume>::
load(Archive& ar, const unsigned version)
{
}


#endif
