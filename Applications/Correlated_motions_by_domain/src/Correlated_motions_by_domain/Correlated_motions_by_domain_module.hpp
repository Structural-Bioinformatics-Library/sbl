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
#ifndef _CORRELATED_MOTIONS_BY_DOMAIN_MODULE_HPP_
#define _CORRELATED_MOTIONS_BY_DOMAIN_MODULE_HPP_

/**
\file Correlated_motions_by_domain_module.hpp
   \brief Module computing the rigid motion between domains and comparing the rotations of the rigid motions.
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

#ifndef _SBL_MODELS_ONE_LABEL_TRAITS_HPP_
#include <SBL/Models/One_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_NO_LABEL_TRAITS_HPP_
#include <SBL/Models/No_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_SEQUENCES_SEQAN_HPP_
#include <SBL/CSB/Alignment_engine_sequences_seqan.hpp>
#endif

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_
#include <SBL/CSB/Alignment_engine_structures_apurva.hpp>
#endif

// #ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_KPAX_HPP_
// #include <SBL/CSB/Alignment_engine_structures_kpax.hpp>
// #endif

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_IDENTITY_HPP_
#include <SBL/CSB/Alignment_engine_structures_identity.hpp>
#endif

#ifndef _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#define _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#include <boost/tuple/tuple_comparison.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#include <boost/format.hpp>

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_POINT_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Point_3_molecular_view.hpp>
#endif

#ifndef _SBL_IO_TEXT_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Text_molecular_view.hpp>
#endif

#include <tuple>

#include <boost/assign/list_of.hpp>

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/serialization/nvp.hpp>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include <SBL/CSB/Conformation_traits_vector.hpp>

//List of classes
template <class ModuleTraits>
class T_Correlated_motions_by_domain_module;

/**
   \sbl_add_package_internal_class{Correlated_motions_by_domain,

   \class T_Correlated_motions_by_domain_module

   \brief Module computing the rigid motion between domains and comparing the rotations of the rigid motions.

   \details Module computing the rigid motion between domains and comparing the rotations of the rigid motions.

   \tparam ModuleTraits Traits class defining the types T_Correlated_motions_by_domain_module::Particle_traits\, T_Correlated_motions_by_domain_module::Particles_container\, T_Correlated_motions_by_domain_module::Get_label_identifier.
   }
  */


// We define a four-tuple and the associated serialization operator:
// used to serialize the vector containing the results for all possible comparisons
template<class LabelType> class My_tuple : public boost::tuple<LabelType,LabelType,unsigned,unsigned,double,double,double,double>{
public:
  My_tuple(LabelType d1, LabelType d2, unsigned size1, unsigned size2, double  rmsd1, double rmsd2, double dist_rot, double dist_trsl) :
    boost::tuple<LabelType,LabelType,unsigned,unsigned,double,double,double,double>(d1,d2,size1,size2,rmsd1,rmsd2,dist_rot,dist_trsl) {}

  friend class boost::serialization::access;
  template<class archive>   void serialize(archive& ar, const unsigned int version)
    {
        using boost::serialization::make_nvp;
	ar & boost::serialization::make_nvp("Domain1", get<0>(*this)  );
	ar & boost::serialization::make_nvp("Domain2", get<1>(*this)  );
	
	ar & boost::serialization::make_nvp("Size1", get<2>(*this)  );
	ar & boost::serialization::make_nvp("Size2", get<3>(*this)  );
	
	ar & boost::serialization::make_nvp("lRMSD1" , get<4>(*this)  );
	ar & boost::serialization::make_nvp("lRMSD2" , get<5>(*this)  );

	ar & boost::serialization::make_nvp("Distance-rotation" , get<6>(*this)  );
	ar & boost::serialization::make_nvp("Distance-translation" , get<7>(*this)  );
  }
};







template <class ModuleTraits>
class T_Correlated_motions_by_domain_module : public SBL::Modules::Module_base
{

  //Types

public:

  typedef T_Correlated_motions_by_domain_module<ModuleTraits>            Self;
  typedef SBL::Modules::Module_base                                      Base;

public:

  //! \copydoc T_Correlated_motions_by_domain_traits::Particle_traits
  typedef typename ModuleTraits::Particle_traits                         Particle_traits;

  //! \copydoc T_Correlated_motions_by_domain_traits::Particles_container
  typedef typename ModuleTraits::Particles_container                     Particles_container;

//! \copydoc T_Correlated_motions_by_domain_traits::Label_traits
  typedef typename ModuleTraits::Label_traits                            Label_traits;

  //! \copydoc T_Correlated_motions_by_domain_traits::Get_label_identifier
  typedef typename ModuleTraits::Get_label_identifier                    Get_label_identifier;

private:

  //! Type of the partner's identifier.
  typedef typename Get_label_identifier::result_type                     Identifier_type;

  //! Representation of a particle
  typedef typename Particle_traits::Particle_type                        Particle_type;
  typedef std::vector<double>                                             Conformation;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                 LRMSD;
  typedef SBL::GT::T_Point_cloud_rigid_registration_3<double>            Registration;
  typedef typename Registration::Point_3                                 Point_3;

  class Alignment_item
  {
    public:
    
    Particle_type* particle;
    Alignment_item(Particle_type& p) : particle(&p) {}
    char get_name(void)const
    {
      std::map<std::string, char>::const_iterator it = Self::s_t_to_o.find(particle->residue_name());
      if (it == Self::s_t_to_o.end())
	return 'X';
      return it->second;
    }
    std::string get_residue_name() const {return particle->residue_name();}
    int residue_sequence_number(void)const{return particle->residue_sequence_number();}
    char chain_identifier(void)const{return particle->chain_identifier();}
    
    double x(void)const {return particle->x();}
    double y(void)const {return particle->y();}
    double z(void)const {return particle->z();}

    friend  std::ostream& operator<<(std::ostream& out, const Alignment_item& ai){
      out << boost::format("(%s,%d)") % ai.get_residue_name() % ai.residue_sequence_number();
      return out;
    }
  };

  class Structure : public std::vector<Alignment_item>
  {
  public:
    typedef Alignment_item               Alignment_unit;
    typedef char                         Alignment_unit_name;
    typedef int                          Alignment_unit_rep;
    
    std::ostream& operator<<(std::ostream& out){
      for(unsigned i=0; i<this->size(); i++)
	out << (*this)[i];
      return out;
      }
  };

  //! Sequence alignment algorithm
  typedef typename SBL::CSB::T_Alignment_engine_sequences_seqan<Structure>     Alignment_engine_seqan;

  //! Alignment engine with Apurva
  typedef typename SBL::CSB::T_Alignment_engine_structures_apurva<Structure>  Alignment_engine_apurva;

  //! Identity alignment engine
  typedef SBL::CSB::T_Alignment_engine_structures_identity<Structure>   Alignment_engine_identity;

  //! \name Attributes
  //! @{

private:

  //! Input container of first particles.
  Particles_container*   m_particles_1;

  //! Input container of second particles.
  Particles_container*   m_particles_2;

  //! Alignment engine type (precomp, seqan, apurva, identity)
  static std::string     s_alignment_type;
  static std::string     s_alignment_file;
  
  Alignment_engine_identity* m_aligner_identity;  
  Alignment_engine_apurva* m_aligner_apurva;
  Alignment_engine_seqan* m_aligner_seqan;
  
  Structure m_struct_1;
  Structure m_struct_2;

  static const std::map<std::string, char> s_t_to_o;

  //! Input functor identifying the labels of a Particle_type
  Get_label_identifier  m_label_identifier;

  //! Alignemnt i.e. pairs of particle types
  std::vector<std::pair<Particle_type*, Particle_type*> > m_alignment;
  std::size_t m_nb_misaligned;
  std::size_t m_nb_aligned;

  // Min size for a motif/domain to be considered
  unsigned m_min_motif_size;

  //! Mapping  a label to the associated Ca
  std::map<Identifier_type, std::vector<Point_3> > m_domains_1;
  std::map<Identifier_type, std::vector<Point_3> > m_domains_2;
  std::map<Identifier_type, unsigned> m_domains_sizes;

  //! Output DS: for each domain, identified by its label,  we store translation / rotation / lrmsd
  std::map<Identifier_type, typename Registration::Matrix> m_rotations;
  std::map<Identifier_type, typename Registration::Vector_3> m_translations;
  std::map<Identifier_type, double> m_lrmsds;

  //! Final DS for the triples  (domain label, domain label, distance)
  // typedef std::pair<Identifier_type, Identifier_type, double> Domain_label_rotation_distance;
  // typedef boost::tuple<Identifier_type, Identifier_type, double> Cmp_result;
  typedef My_tuple<Identifier_type> Cmp_result;
  std::vector< Cmp_result > m_cmp_results;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Constructs the module with default parameters, and no input / output..
  inline T_Correlated_motions_by_domain_module(void);

  //! Constructs the module by cloning the parameters but not the input / output
  inline T_Correlated_motions_by_domain_module(const Self& other);

  //! Deletes the \sbl_eql{\alpha}-complex.
  inline ~T_Correlated_motions_by_domain_module(void);

  //! \endcond

  //! @}
  //! \name Input Accessors
  //! @{

public:

  //! Reference to the first container of particles.
  inline Particles_container*& get_first_particles(void) { return this->m_particles_1;}

  //! Reference to the second container of particles.
  inline Particles_container*& get_second_particles(void){return this->m_particles_2;}

  //! Reference to the functor labeling the particles in the first container.
  inline Get_label_identifier& get_label_identifier(void) {return this->m_label_identifier;}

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
  inline Self* clone(void) const;

  //! \copydoc SBL::Modules::Module_base::get_name
  inline std::string get_name(void) const override;

private:
  inline std::vector<std::pair<Particle_type*, Particle_type*> > align(void);

  void prepare_domains();
  void compute_transformations();
  void compute_transformations_correlations();

  friend class boost::serialization::access;
  template<class archive>   void serialize(archive& ar, const unsigned int version){
	using boost::serialization::make_nvp;

	// Global information on the alignment
	unsigned s = m_alignment.size();
	ar & boost::serialization::make_nvp("Alignment-size", s);

	// Individual comparisons
	ar & make_nvp("Cmp_results", m_cmp_results);
    }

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

};//end class T_Correlated_motions_by_domain_module

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS
template <class ModuleTraits> std::string T_Correlated_motions_by_domain_module<ModuleTraits>::s_alignment_type = "identity";
template <class ModuleTraits> std::string T_Correlated_motions_by_domain_module<ModuleTraits>::s_alignment_file = "";

template <class ModuleTraits>
const std::map<std::string, char>
T_Correlated_motions_by_domain_module<ModuleTraits>::s_t_to_o =
  boost::assign::map_list_of("ALA",'A') ("CYS",'C') ("ASP",'D')
  ("GLU",'E') ("PHE",'F') ("GLY",'G') ("HIS",'H') ("ILE",'I')
  ("LYS",'K') ("LEU",'L') ("MET",'M') ("ASN",'N') ("PRO",'P')
  ("GLN",'Q') ("ARG",'R') ("SER",'S') ("THR",'T') ("VAL",'V')
  ("TRP",'W') ("TYR",'Y');

template <class ModuleTraits>
T_Correlated_motions_by_domain_module<ModuleTraits>::
T_Correlated_motions_by_domain_module(void)
  : Base(),
    m_particles_1(NULL),
    m_particles_2(NULL),
    m_aligner_identity(NULL),
    m_aligner_apurva(NULL),
    m_aligner_seqan(NULL)
{
}

template <class ModuleTraits>
T_Correlated_motions_by_domain_module<ModuleTraits>::
T_Correlated_motions_by_domain_module(const Self& other)
  : Base(other),
    m_particles_1(NULL),
    m_particles_2(NULL),
    m_aligner_identity(NULL),
    m_aligner_apurva(NULL),
    m_aligner_seqan(NULL)
{
}

template <class ModuleTraits>
T_Correlated_motions_by_domain_module<ModuleTraits>::
~T_Correlated_motions_by_domain_module(void)
{
  if(this->m_aligner_identity != NULL)    delete this->m_aligner_identity;
  this->m_aligner_identity = NULL;  
 
  if(this->m_aligner_seqan != NULL)    delete this->m_aligner_seqan;
  this->m_aligner_seqan = NULL;

  if(this->m_aligner_apurva != NULL)     delete this->m_aligner_apurva;
  this->m_aligner_apurva = NULL;
}

//!   \endcond

// template <class ModuleTraits>
// typename T_Correlated_motions_by_domain_module<ModuleTraits>::Particles_container*&
// T_Correlated_motions_by_domain_module<ModuleTraits>::
// get_first_particles(void)
// {
//   return this->m_particles_1;
// }

// template <class ModuleTraits>
// typename T_Correlated_motions_by_domain_module<ModuleTraits>::Particles_container*&
// T_Correlated_motions_by_domain_module<ModuleTraits>::
// get_second_particles(void)
// {
//   return this->m_particles_2;
// }


// template <class ModuleTraits>
// typename T_Correlated_motions_by_domain_module<ModuleTraits>::Get_label_identifier&
// T_Correlated_motions_by_domain_module<ModuleTraits>::
// get_label_identifier(void)
// {
//   return this->m_label_identifier;
// }






template <class ModuleTraits>
void T_Correlated_motions_by_domain_module<ModuleTraits>::prepare_domains()
{

  // Using the alignment, collect atoms (Ca) making up the domains.
  // Note that a domain may not be contiguous along the sequence: final size of domain is thus
  // only known once the whole alignment has been processed.
  for(std::size_t i = 0; i < m_alignment.size(); i++){
    
    // Id of domain
    Identifier_type id = this->m_label_identifier(* m_alignment[i].first);

    typename std::map<Identifier_type, std::vector<Point_3> >::iterator find_1 = m_domains_1.find(id);
    // Create/insert container for Ca of this domain, and update find_1 for the next instruction
    if(find_1 == m_domains_1.end()) find_1 = m_domains_1.insert(std::make_pair(id, std::vector<Point_3>())).first;
    // Expand container of known domain
    find_1->second.push_back(Point_3(m_alignment[i].first->x(), m_alignment[i].first->y(), m_alignment[i].first->z()));

    typename std::map<Identifier_type, std::vector<Point_3> >::iterator find_2 = m_domains_2.find(id);
    // Create/insert container for Ca of this domain, and update find_2 for the next instruction
    if(find_2 == m_domains_2.end()) find_2 = m_domains_2.insert(std::make_pair(id, std::vector<Point_3>())).first;
    // Expand container of known domain
    find_2->second.push_back(Point_3(m_alignment[i].second->x(), m_alignment[i].second->y(), m_alignment[i].second->z()));
  }

  // Check sizes of domains and removing those whose size is < m_min_motif_size
  std::cerr << "Process alignment of size  " << m_alignment.size() << "\n";
  
  std::vector<unsigned> small_domains_sizes;
  std::vector<Identifier_type> small_domains_names;

  typename std::map<Identifier_type, std::vector<Point_3> >::iterator 
    itb = m_domains_1.begin(), ite = m_domains_1.end();
  unsigned num_aa = 0;
  for(; itb != ite; itb++) {
    unsigned s = (*itb).second.size(); num_aa += s;
    m_domains_sizes.insert( std::make_pair( (*itb).first, s ) );
    
    if ( (*itb).second.size() < m_min_motif_size) {
      small_domains_sizes.push_back( (*itb).second.size() );
      small_domains_names.push_back( (*itb).first );
      }
    }
  // check that all aligned a.a. are in some domain
  assert(num_aa == m_alignment.size());


  if (small_domains_sizes.size() > 0)
    std::cout << "\nSmall domains with <= " <<  m_min_motif_size << " a.a. removed:";
  for(unsigned k = 0; k < small_domains_names.size(); k++){
    std::cout << boost::format("(%s, %d) ") % small_domains_names[k] % small_domains_sizes[k];

    typename std::map<Identifier_type, std::vector<Point_3> >::iterator
      it1 = m_domains_1.find( small_domains_names[k] );
    assert( it1 != m_domains_1.end() );     m_domains_1.erase( it1 );

    typename std::map<Identifier_type, std::vector<Point_3> >::iterator
      it2 = m_domains_2.find( small_domains_names[k] );
    assert( it2 != m_domains_2.end() );     m_domains_2.erase( it2 );
  }
  std::cout << "\n\n";
}


template <class ModuleTraits>
void T_Correlated_motions_by_domain_module<ModuleTraits>::compute_transformations()
{

  // Creation of the transformation matrices, one for each domain
  // Plus storage of lrmsds

  LRMSD distance;
typename std::map<Identifier_type, std::vector<Point_3> >::iterator 
  itb = m_domains_1.begin(), ite = m_domains_1.end();
  for(; itb != ite; itb++)
    {
      Identifier_type id = itb->first;// id is common to both structures
      // Registration from which we extract the rotation matrix
      Registration registration(itb->second, m_domains_2[id]);
      
      m_rotations.insert(std::make_pair(id, registration.get_rotation()));
      // displacement of the domain centroids (frame independent): what get_translation() returned before 2025-01
      m_translations.insert(std::make_pair(id, registration.get_centroid_displacement()));
      // std::cerr << registration.get_translation()  << "\n";
      // Also compute the lrmsd on the fly
      Conformation c1, c2;
      for(std::size_t i = 0; i < itb->second.size(); i++)
	{
	  c1.push_back(itb->second[i].x());
	  c1.push_back(itb->second[i].y());
	  c1.push_back(itb->second[i].z());
	  c2.push_back(m_domains_2[id][i].x());
	  c2.push_back(m_domains_2[id][i].y());
	  c2.push_back(m_domains_2[id][i].z());
	}
      double dist = distance(c1, c2);
      // std::cerr << "lrmsd for label " << id << " is " << dist << "\n";
      m_lrmsds.insert(std::make_pair(id, dist));
    }
}

template <class ModuleTraits>
void T_Correlated_motions_by_domain_module<ModuleTraits>::compute_transformations_correlations()
{
  std::vector< Identifier_type > tags;

  typename std::map<Identifier_type, typename Registration::Matrix>::iterator
    itb =  m_rotations.begin(), ite = m_rotations.end();
  for(; itb != ite; itb++) tags.push_back( (*itb).first );
  unsigned n = tags.size();

  std::cout << boost::format("Processing %d labels ie %d pairs\n") % n % (n*(n-1)/2);
  for(unsigned i = 0; i < n; i++){
    // rotation of i-th tag
    typename Registration::Matrix   Mi = m_rotations[tags[i]];
    typename Registration::Vector_3 Ti = m_translations[tags[i]];

    typename Registration::Matrix   I = Registration::Matrix::Identity( Mi.rows(), Mi.cols() );
    
    for(unsigned j = 0; j < i; j++){
      // rotation of j-th tag
      typename Registration::Matrix   Mj = m_rotations[tags[j]];
      typename Registration::Vector_3 Tj = m_translations[tags[j]];

      // See paper Metrics for 3D rotations: comparison and analysis, Huyin, J Math Imaging Vis, 2009
      typename Registration::Matrix p = I - Mi*(Mj.transpose());
      
      typename Registration::Vector_3 v = Ti-Tj;

      // m_cmp_results.push_back( boost::make_tuple( tags[i], tags[j], p.norm() ) );
      Cmp_result r = Cmp_result(tags[i], tags[j],  // domains
				
				m_domains_sizes[tags[i]],
				m_domains_sizes[tags[j]],
				
				m_lrmsds[ tags[i] ], m_lrmsds[ tags[j] ],  // their lrmsd
				p.norm(),  // distance between rotations
				sqrt(v.squared_length()) ); // distance between translations
      m_cmp_results.push_back(r);
     }
  }
}





template <class ModuleTraits>
void T_Correlated_motions_by_domain_module<ModuleTraits>::run(unsigned verbose, std::ostream& out)
{
  m_min_motif_size = 4;

  if(this->m_aligner_identity != NULL)    delete this->m_aligner_identity;
  this->m_aligner_identity = NULL;

  if(this->m_aligner_seqan != NULL)    delete this->m_aligner_seqan;
  this->m_aligner_seqan = NULL;
  
  if(this->m_aligner_apurva != NULL)    delete this->m_aligner_apurva;
  this->m_aligner_apurva = NULL;
  
  m_alignment = this->align();
  this->prepare_domains();
  this->compute_transformations();
  this->compute_transformations_correlations();
}

template <class ModuleTraits>
inline std::vector<std::pair<typename T_Correlated_motions_by_domain_module<ModuleTraits>::Particle_type*,
			     typename T_Correlated_motions_by_domain_module<ModuleTraits>::Particle_type*> >
T_Correlated_motions_by_domain_module<ModuleTraits>::align(void)
{
  this->m_struct_1.clear();
  for(std::size_t i = 0; i < this->m_particles_1->size(); i++)
    if((*this->m_particles_1)[i].atom_name().compare("CA") == 0)
      this->m_struct_1.push_back(Alignment_item((*this->m_particles_1)[i]));
  this->m_struct_2.clear();
  for(std::size_t i = 0; i < this->m_particles_2->size(); i++)
    if((*this->m_particles_2)[i].atom_name().compare("CA") == 0)
      this->m_struct_2.push_back(Alignment_item((*this->m_particles_2)[i]));

  typename Alignment_engine_seqan::Alignment_type res;
 if(Self::s_alignment_type.compare("identity") == 0)
    {
      this->m_aligner_identity = new Alignment_engine_identity(this->m_struct_1, this->m_struct_2);
      this->m_aligner_identity->align();
      res = this->m_aligner_identity->get_alignment();
    }
  else if(Self::s_alignment_type.compare("seqan") == 0)
    {
      this->m_aligner_seqan = new Alignment_engine_seqan(this->m_struct_1, this->m_struct_2);
      this->m_aligner_seqan->align();
      res = this->m_aligner_seqan->get_alignment();
    }
  else if(Self::s_alignment_type.compare("apurva") == 0)
    {
      this->m_aligner_apurva = new Alignment_engine_apurva(this->m_struct_1, this->m_struct_2);
      this->m_aligner_apurva->align();
      res = this->m_aligner_apurva->get_alignment();
    }
  else if(Self::s_alignment_type.compare("precomp") == 0)
    {
      if(Self::s_alignment_file.compare("") == 0)
	{
	  std::cerr << "Error : you have to specify an alignment file with option precomp" << std::endl;
	  exit(EXIT_FAILURE);
	}
      std::map<unsigned, unsigned> res_id_to_index_map_one;
      std::map<unsigned, unsigned> res_id_to_index_map_two;

      for(std::size_t i = 0; i < this->m_struct_1.size(); i++)
        res_id_to_index_map_one[this->m_struct_1[i].residue_sequence_number()] = i;

      for(std::size_t i = 0; i < this->m_struct_2.size(); i++)
        res_id_to_index_map_two[this->m_struct_2[i].residue_sequence_number()] = i;
      std::ifstream in(Self::s_alignment_file.c_str());
      std::string line;
      while(std::getline(in, line))
        {
          std::stringstream ss(line);
          unsigned i, j;
          ss >> i;
          ss >> j;
          res.push_back(std::make_pair(res_id_to_index_map_one[i], res_id_to_index_map_two[j]));
        }
      in.close();
    }
  else
    {
      assert(false);
      std::cerr << "Alignment algorithm can only be precomp, seqan or apurva but is set to " << Self::s_alignment_type << std::endl;
      exit(EXIT_FAILURE);

    }

  // convert the output of the alignemnt into a vector of pairs of particles
  std::vector<std::pair<Particle_type*, Particle_type*> > alignment;
  this->m_nb_misaligned = 0;
  for(std::size_t i = 0; i < res.size(); i++)
    {
      //skip residues that are misaligned
      if(res[i].first < 0 || res[i].second < 0)
	this->m_nb_misaligned++;
      else
	alignment.push_back(std::make_pair(this->m_struct_1[res[i].first].particle, this->m_struct_2[res[i].second].particle));
    }
  this->m_nb_aligned = alignment.size();
  return alignment;

}

template <class ModuleTraits>
bool
T_Correlated_motions_by_domain_module<ModuleTraits>::
is_runnable(void)const
{
  return
    this->m_particles_1 != NULL && !this->m_particles_1->empty() &&
    this->m_particles_2 != NULL && !this->m_particles_2->empty();
}

template <class ModuleTraits>
void
T_Correlated_motions_by_domain_module<ModuleTraits>::
statistics(std::ostream& out)
{
  out << "-- Number of aligned residues : " << this->m_nb_aligned << std::endl;
  out << "-- Number of misaligned residues : " << this->m_nb_misaligned << std::endl;
}

template <class ModuleTraits>
T_Correlated_motions_by_domain_module<ModuleTraits>*
T_Correlated_motions_by_domain_module<ModuleTraits>::
clone(void)const
{
  return new Self(*this);
}

template <class ModuleTraits>
std::string
T_Correlated_motions_by_domain_module<ModuleTraits>::
get_name(void)const
{
  return "Correlated_motions_by_domain";
}

template <class ModuleTraits>
boost::program_options::options_description
T_Correlated_motions_by_domain_module<ModuleTraits>::
add_options(void)
{
  boost::program_options::options_description options("Comodo");
  options.add_options()
    //("alignment", boost::program_options::value<std::string>(&Self::s_alignment_type)->default_value("seqan"),"Alignment algorithm (seqan is default, precomp, apurva)")
    ("alignment", boost::program_options::value<std::string>(&Self::s_alignment_type)->default_value("seqan"),"Alignment algorithm (seqan is default, precomp, apurva, identity)")
    ("align-file", boost::program_options::value<std::string>(&Self::s_alignment_file),"When precomp is selected, file path to the alignment file")
    // ("bif-viewer",
    //  boost::program_options::value<std::string>(&Self::s_bif_viewer_name)->default_value("none"), "Viewer for the binary interfaces graph (vmd or pymol or none)")
    ;
  return options;
}

template <class ModuleTraits>
bool
T_Correlated_motions_by_domain_module<ModuleTraits>::
check_options(std::string& message)const
{
  return Base::check_options(message);
}

template <class ModuleTraits>
std::string
T_Correlated_motions_by_domain_module<ModuleTraits>::
get_output_prefix(void)const
{
  std::string prefix = "";
  return prefix;
}

template <class ModuleTraits>
void
T_Correlated_motions_by_domain_module<ModuleTraits>::
report(const std::string& prefix)
{
  std::ofstream dot_out((prefix + "_alignment.dot").c_str());
  std::ofstream txt_out((prefix + "_alignment.txt").c_str());

  if(this->m_aligner_identity != NULL) {
    this->m_aligner_identity->print_alignment_dot(dot_out);
    this->m_aligner_identity->print_alignment_txt(txt_out);
  }  
  else if(this->m_aligner_seqan != NULL){
    this->m_aligner_seqan->print_alignment_dot(dot_out);
    this->m_aligner_seqan->print_alignment_txt(txt_out);
  }
  else if(this->m_aligner_apurva != NULL) {
    this->m_aligner_apurva->print_alignment_dot(dot_out);
    this->m_aligner_apurva->print_alignment_txt(txt_out);
  }
  else
    {
      std::cerr << "No alignment has been calculated, hence no alignment file is created" << std::endl;
    }
  dot_out.close();

  std::string ofn = prefix + "_trsf-correlations.xml";
  std::ofstream ofs(ofn);
  boost::archive::xml_oarchive xml(ofs);
  xml << boost::serialization::make_nvp("Comodo-stats", *this);
}

#endif
