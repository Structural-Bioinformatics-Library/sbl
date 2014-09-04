#ifndef _ENERGY_LANDSCAPES_SAMPLE_HPP_
#define _ENERGY_LANDSCAPES_SAMPLE_HPP_

#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>

template <class SampleRep> class T_EL_sample;

namespace ELSampleConcept
{
  template <class SampleRep>
  static T_EL_sample<SampleRep>& get_sample(T_EL_sample<SampleRep>& sample)
  {
    return sample;
  }

  template <class SampleRep>
  static const T_EL_sample<SampleRep>& get_sample(const T_EL_sample<SampleRep>& sample)
  {
    return sample;
  }

  template <class SampleRep>
  static T_EL_sample<SampleRep>& get_sample(T_EL_sample<SampleRep>* sample)
  {
    assert(sample != NULL);
    return *sample;
  }

  template <class SampleRep>
  static const T_EL_sample<SampleRep>& get_sample(const T_EL_sample<SampleRep>* sample)
  {
    assert(sample != NULL);
    return *sample;
  }

  template <class SampleRep>
  static void make_sample(const typename T_EL_sample<SampleRep>::Point_d& p, T_EL_sample<SampleRep>& sample)
  {
    sample.set_point(p);
  }

  template <class SampleRep>
  static void make_sample(const typename T_EL_sample<SampleRep>::Point_d& p, T_EL_sample<SampleRep>*& sample)
  {
    if(sample != NULL)
      delete sample;
    sample = new T_EL_sample<SampleRep>(p);
  }

  template <class InputIterator, class SampleRep>
  static void make_sample(unsigned dimension, InputIterator begin, InputIterator end, T_EL_sample<SampleRep>& sample)
  {
    sample.set_point(typename T_EL_sample<SampleRep>::Point_d(dimension, begin, end));
  }

  template <class InputIterator, class SampleRep>
  static void make_sample(unsigned dimension, InputIterator begin, InputIterator end, T_EL_sample<SampleRep>*& sample)
  {
    if(sample != NULL)
      delete sample;
    sample = new T_EL_sample<SampleRep>(dimension, begin, end);
  }

  template <class SampleRep>
  static void delete_sample(T_EL_sample<SampleRep>& sample)
  {
  }
  template <class SampleRep>
  static void delete_sample(T_EL_sample<SampleRep>*& sample)
  {
    if(sample != NULL)
      delete sample;
    sample = NULL;
  }

  template <class SampleRep>
  static void default_sample(T_EL_sample<SampleRep>& sample)
  {
  }
  template <class SampleRep>
  static void default_sample(T_EL_sample<SampleRep>*& sample)
  {
    sample = NULL;
  }

  template <class SampleRep>
  static double& get_delta_energy_threshold(const T_EL_sample<SampleRep>& sample)
  {
    return T_EL_sample<SampleRep>::s_delta_energy_threshold;
  }
  template <class SampleRep>
  static double& get_delta_energy_threshold(T_EL_sample<SampleRep>* sample)
  {
    return T_EL_sample<SampleRep>::s_delta_energy_threshold;
  }

}//end namespace

template <class SampleRep>
class T_EL_sample : public SampleRep
{


public:

  typedef T_EL_sample<SampleRep>                        Self;
  typedef SampleRep                                     Base;
  typedef SampleRep                                     Sample_rep;
  typedef typename SampleRep::FT                        FT;

protected:

  //!Function value associated with the sample
  FT m_energy;
  bool m_has_energy;

public:

  static double s_delta_energy_threshold;

public:
  T_EL_sample(): Base(), m_has_energy(false){}
public:
  // Construction
  T_EL_sample(const Self& sample): Base(sample), m_energy(sample.m_energy),m_has_energy(sample.m_has_energy){}
  T_EL_sample(const Base& sample, const FT& energy): Base(sample), m_energy(energy), m_has_energy(true){}
  T_EL_sample(const Base& sample): Base(sample), m_has_energy(false){}
  template<class InputIterator>
  T_EL_sample(unsigned dim, InputIterator begin, InputIterator end): Base(dim, begin, end), m_has_energy(false){}
  FT& get_energy() {return m_energy;}
  const FT& get_energy() const {return m_energy;}

  void set_energy(const FT& energy){ 
    m_has_energy = true;
    m_energy = energy;
  }
  bool has_energy()const{
    return m_has_energy;
  }

  friend inline std::ostream& operator <<(std::ostream& out, const Self& s){
    out<<" "<< (Base)s<<" "<<s.get_energy();
    return out;
  }

  //Serialization
      
public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    if(!SBL::IO::is_hierarchical_archive(ar))
      {
	ar & boost::serialization::make_nvp("base", boost::serialization::base_object<Sample_rep>(*this));
	double d = CGAL::to_double(get_energy());
	ar & boost::serialization::make_nvp("energy", d);
	set_energy(d);
	// ar & boost::serialization::make_nvp("energy", get_energy());
      }
    else{
      ar & boost::serialization::make_nvp("sample_index", Base::get_index());
      double d = CGAL::to_double(get_energy());
      ar & boost::serialization::make_nvp("energy", d);
      set_energy(d);
	// ar & boost::serialization::make_nvp("energy", get_energy());
    }

  }

};//end class T_EL_sample

template <class SampleRep>
double T_EL_sample<SampleRep>::s_delta_energy_threshold = 0.01;


#endif
