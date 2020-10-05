#ifndef _SBL_CSB_BURIED_SURFACE_AREA_PARTICLE_VISITOR_HPP_
#define _SBL_CSB_BURIED_SURFACE_AREA_PARTICLE_VISITOR_HPP_

namespace SBL
{

  namespace CSB
  {
    template <class PartnerLabelsTraits, class ParticleTraits>  class T_BSA_record_atomic;
    template <class PartnerLabelsTraits, class ParticleTraits>  class T_BSA_record_pseudoatom;
    

  // Particle is an atom: store atom id and area
  template <class PartnerLabelsTraits, class ParticleTraits>
  class T_BSA_record_atomic{
    protected:

    typedef PartnerLabelsTraits                       Partner_labels_traits;
    typedef typename Partner_labels_traits::Label      Partner_label;
    typedef ParticleTraits Particle_type;
    
    Partner_label m_intervor_partner_label;
    unsigned m_atom_serial_number;
    unsigned m_resid;
    char m_chain_identifier;
    double m_area;

  public:    
    // T_BSA_record_per_particle(Partner_label l, unsigned pid, unsigned rid, char chainid, double a){
    T_BSA_record_atomic(Partner_label l, Particle_type particle, double a){
      
      m_intervor_partner_label = l; 
      
      m_atom_serial_number = particle.atom_serial_number();
      m_resid  = particle.residue_sequence_number();
      m_chain_identifier = particle.chain_identifier();
      
      m_area = a;
      }

    template <class Archive>
    void  serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      std::string intervor_label_AorB = Partner_labels_traits::to_string(m_intervor_partner_label);
      ar & boost::serialization::make_nvp("intervor_AB", intervor_label_AorB);
      ar & boost::serialization::make_nvp("atom_serial_number", this->m_atom_serial_number);
      ar & boost::serialization::make_nvp("residue_sequence_number", this->m_resid);
      
      std::ostringstream oss; oss << this->m_chain_identifier;
      std::string chain_id_str = oss.str();
      ar & boost::serialization::make_nvp("chain_identifier", chain_id_str);
      
      ar & boost::serialization::make_nvp("bsa", this->m_area);
    }
  };


  // Class for pseudo-atom: empty due to the lack of any specific application
  template <class PartnerLabelsTraits, class ParticleTraits>
  class T_BSA_record_pseudoatom{
    protected:
    
    typedef PartnerLabelsTraits                       Partner_labels_traits;
    typedef typename Partner_labels_traits::Label      Partner_label;
    typedef ParticleTraits Particle_type;
    
    double m_area;

  public:
    
    T_BSA_record_pseudoatom(Partner_label l, Particle_type particle, double a){
      m_area = a;
    }
    
    template <class Archive>
    void  serialize(Archive& ar, const unsigned BOOST_PFTO int version)  { 
      ar & boost::serialization::make_nvp("bsa", this->m_area);
    }
  };

  }//end namespace CSB
}//end namespace SBL


#endif
