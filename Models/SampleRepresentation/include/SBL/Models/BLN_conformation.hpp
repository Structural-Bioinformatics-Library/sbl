#ifndef _BLN_CONFORMATION_HPP_
#define _BLN_CONFORMATION_HPP_
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/serialization/split_member.hpp>



#include <boost/serialization/list.hpp>

#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <fstream>
#include <iostream>
#include <map>

#include <CGAL/utility.h>


/*****************************************************************************//**
\file BLN_conformation.hpp

\brief This file defines a model for the concept Sample_representation.

\todo Define the concept for this model.
**********************************************************************************/


/*****************************************************************************//**

\class T_BLN_conformation 
\brief Represents a model for a sample located on a d-dimensional grid. 

\details Its coordinates are imposed as a Point_d.

**********************************************************************************/

template <class LinearKernelD> class T_BLN_conformation{
  
public:
  
  typedef T_BLN_conformation<LinearKernelD>             BLN_conformation;

  
  //! geometric types
  typedef LinearKernelD                            Linear_kernel_d;
  typedef LinearKernelD                            Kernel;
  typedef typename LinearKernelD::FT               FT;
  typedef typename LinearKernelD::Point_d          Point_d;
  typedef typename LinearKernelD::Vector_d         Vector_d; 
 
  enum CPT_tag{MIN, SADDLE, REGULAR, NOT_DEF};

protected:
  static int s_counter;
  int m_index;
  int m_secondary_index;
  // the instance index
  int m_ii_wales;
  std::pair<int, int> m_ii_wales_of_minima;
  CPT_tag m_cpt_tag;

  Point_d m_point;

  static unsigned bln_mins, bln_saddles;
public:
  inline T_BLN_conformation() : m_index(s_counter++),m_secondary_index(-1), m_ii_wales(0), m_ii_wales_of_minima(std::make_pair(0,0)), m_cpt_tag(NOT_DEF), m_point(){}
  template<class InputIterator>
  inline T_BLN_conformation(unsigned size, InputIterator begin, InputIterator end)
    : m_index(s_counter++),m_secondary_index(-1), m_ii_wales(0), m_ii_wales_of_minima(std::make_pair(0,0)), m_cpt_tag(NOT_DEF), m_point(size, begin, end){}                  
  inline T_BLN_conformation(const BLN_conformation& p) :  m_index(p.m_index),m_secondary_index(p.m_secondary_index), m_ii_wales(p.m_ii_wales), m_ii_wales_of_minima(p.m_ii_wales_of_minima),m_cpt_tag(p.m_cpt_tag), m_point(p.m_point){}
  inline T_BLN_conformation(const Point_d& p) : m_index(s_counter++),m_secondary_index(-1), m_ii_wales(0), m_ii_wales_of_minima(std::make_pair(0,0)),m_cpt_tag(NOT_DEF), m_point(p){}
  inline T_BLN_conformation(const Point_d& p, int ii_wales) : m_index(s_counter++),m_secondary_index(-1), m_ii_wales(ii_wales), m_ii_wales_of_minima(std::make_pair(0,0)),m_cpt_tag(NOT_DEF), m_point(p){}
  inline T_BLN_conformation(const Point_d& p, int ii_wales, CPT_tag cpt_tag) : m_index(s_counter++),m_secondary_index(-1), m_ii_wales(ii_wales),  m_cpt_tag(cpt_tag), m_ii_wales_of_minima(std::make_pair(0,0)), m_point(p){}
  inline T_BLN_conformation(const Point_d& p, int ii_wales, const std::pair<int, int>& ii_wales_of_minima) : m_index(s_counter++),m_secondary_index(-1), m_ii_wales(ii_wales), m_ii_wales_of_minima(ii_wales_of_minima), m_point(p){}
  inline T_BLN_conformation(const Point_d& p, int ii_wales, const std::pair<int, int>& ii_wales_of_minima, CPT_tag cpt_tag) : m_index(s_counter++),m_secondary_index(-1),
															      m_ii_wales(ii_wales), 
															      m_ii_wales_of_minima(ii_wales_of_minima),
															      m_cpt_tag(cpt_tag), m_point(p) {}
    
  inline FT operator[](unsigned i)const
  {
    assert(this->m_point.dimension() > i);
    return (this->m_point)[i];
  }
  inline int& get_index(){return m_index;}
  inline int get_index()const{return m_index;}
  inline void set_secondary_index(int i){m_secondary_index = i;}
  inline bool has_secondary_index(){ return m_secondary_index != -1;}

  inline int get_secondary_index(void)const{return m_secondary_index;}
  inline void set_point(const Point_d& p){m_point = p;}  
  inline Point_d& get_point(){return m_point;}  
  inline const Point_d& get_point()const{return m_point;}  

  inline Point_d get_mirror_point()const
  {
    typename LinearKernelD::Vector_d V(get_point().dimension(), get_point().cartesian_begin(), get_point().cartesian_end());
    return get_point() - 2*V;
  }  

  inline FT cartesian(unsigned i)const
  {
    return (*this)[i];
  }
  
  inline unsigned dimension(void)const
  {
    return (this->m_point).dimension();
  }
  
  inline typename Point_d::Cartesian_const_iterator cartesian_begin(void)const
  {
    return (this->m_point).cartesian_begin();
  }
  
  inline typename Point_d::Cartesian_const_iterator cartesian_end(void)const
  {
    return (this->m_point).cartesian_end();
  }
  
  inline int& get_ii_wales(){
    return m_ii_wales;
  }
  inline const int& get_ii_wales()const{
    return m_ii_wales;
  }
  inline void set_ii_wales(int ii_wales){
    m_ii_wales = ii_wales;
  }
  inline std::pair<int, int>& get_ii_wales_of_minima(){
    return m_ii_wales_of_minima;
  }
  inline const std::pair<int, int> get_ii_wales_of_minima()const{
    return m_ii_wales_of_minima;
  }

  inline void set_ii_wales_of_minima(std::pair<int, int> ii_wales_of_minima){
    m_ii_wales_of_minima = ii_wales_of_minima;
  }
  
  inline void set_cpt_tag_wales(CPT_tag cpt_tag){
    m_cpt_tag = cpt_tag;

   if (cpt_tag == MIN) bln_mins++;
   
   if (cpt_tag == SADDLE) bln_saddles++;
  }
  inline CPT_tag& get_cpt_tag_wales(){
    return m_cpt_tag;
  }
  inline const CPT_tag get_cpt_tag_wales()const{
    return m_cpt_tag;
  }
  inline bool is_min_wales()const{
    return m_cpt_tag == MIN;
  }
  
  inline bool is_regular_wales()const{
    return m_cpt_tag == REGULAR;
  }

  bool is_saddle_wales()const{
    return m_cpt_tag == SADDLE;
  }
  
  friend inline std::ostream& operator <<(std::ostream& out, const BLN_conformation& s){
    out << s.m_point << std::endl;
    if (s.get_cpt_tag_wales() == NOT_DEF) return out;
    out << s.get_cpt_tag_wales() <<" "<<s.get_ii_wales();
    return out;
  }
  
  friend inline std::istream& operator >>(std::istream& in, BLN_conformation& s){
    in >> s.m_point;
    return in;
  }

  static inline unsigned get_nb_bln_mins(){
    return bln_mins;
  }
  static inline unsigned get_nb_bln_saddles(){
    return bln_saddles;
  }

  friend inline bool operator<(const BLN_conformation& p, const BLN_conformation& q)
  {
    return p.m_index < q.m_index;
    // for(unsigned i = 0; i < p.dimension(); i++)
    //   if(p[i] < q[i])
    // 	return true;
    //   else
    // 	if(q[i] < p[i])
    // 	  return false;
    // return false;
  }

  //   //Serialization
      
  // public:

  friend class access;

  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    int dim = get_point().dimension();
    ar & boost::serialization::make_nvp("dimension", dim);
    std::list<double> coordinates;
    for(unsigned i = 0; i < get_point().dimension(); i++)
      coordinates.push_back(CGAL::to_double(get_point()[i]));
    if(coordinates.empty())
      {
	ar & boost::serialization::make_nvp("coordinates", coordinates);
	set_point(Point_d(dim, coordinates.begin(), coordinates.end()));
      }
    else
      ar & boost::serialization::make_nvp("coordinates", coordinates);

    // ar & boost::serialization::make_nvp("wales_index", get_ii_wales());
    // ar & boost::serialization::make_nvp("wales_minima_first", get_ii_wales_of_minima().first);
    // ar & boost::serialization::make_nvp("wales_minima_second", get_ii_wales_of_minima().second);
    // ar & boost::serialization::make_nvp("cpt_tag_wales", get_cpt_tag_wales());
    ar & boost::serialization::make_nvp("index", get_index()); 
  }
      
  //   template<class Archive> 
  //   void load(Archive& ar, const unsigned version)
  //   {
  //     int dim;
  //     ar >> boost::serialization::make_nvp("dimension", dim);
  //     std::vector<FT> coords;
  //     for(unsigned i = 0; i < dim; i++)
  // 	{
  // 	  double x;
  // 	  std::ostringstream oss;
  // 	  oss <<"coordinate_"  << i;
  // 	  ar >> boost::serialization::make_nvp(oss.str().c_str(), x);
  // 	  coords.push_back(x);
  // 	}

  //     this->m_point = Point_d(coords.size(), coords.begin(), coords.end());
  //     int n;
  //     ar >> boost::serialization::make_nvp("wales_index", n);
  //     this->m_ii_wales = n;
  //     ar >> boost::serialization::make_nvp("wales_minima_first", n);
  //     this->m_ii_wales_of_minima.first= n;
  //     ar >> boost::serialization::make_nvp("wales_minima_second", n);
  //     this->m_ii_wales_of_minima.second = n;
  //     ar >> boost::serialization::make_nvp("cpt_tag", n);
  //     ar >> boost::serialization::make_nvp("index", m_index);
  //     if(s_counter < m_index)
  // 	s_counter = m_index+1;
  //     this->m_cpt_tag = (CPT_tag)n;
  //     if (this->m_cpt_tag == MIN) bln_mins++;
  //     if (this->m_cpt_tag == SADDLE) bln_saddles++;
  //   }
            
  //   BOOST_SERIALIZATION_SPLIT_MEMBER();
  

};

template <class LinearKerneldD> int T_BLN_conformation<LinearKerneldD>::s_counter=0;
template <class LinearKerneldD> unsigned T_BLN_conformation<LinearKerneldD>::bln_mins=0;
template <class LinearKerneldD> unsigned T_BLN_conformation<LinearKerneldD>::bln_saddles=0;

struct Stats_for_BLN_with_Tomato{
  template <class DAG>

  void compare_bln_with_tomato_cpts(const DAG& dag){
    std::cout<<"++Stats comparison Wales and Tomato:"<<std::endl;
    int nb_common_mins = 0;
    int nb_common_saddles = 0;
    int nb_dag_mins = 0;
    int nb_dag_saddles = 0;
    typename DAG::Vertices_iterator itb = dag.vertices_begin(), ite = dag.vertices_end();
    int nb_bln_saddles = dag[*itb].cp->get_nb_bln_saddles();
    int nb_bln_mins = dag[*itb].cp->get_nb_bln_mins();

    for (; itb != ite ;itb++){
      typename DAG::Vertex u = *itb;
      if (dag[u].index == 0){
	nb_dag_mins++;
 	if(dag[u].cp->is_min_wales()) nb_common_mins++;
      }
      if (dag[u].index == 1){
	nb_dag_saddles++;
 	if(dag[u].cp->is_saddle_wales()) nb_common_saddles++;
      } 
      
    }
    
    boost::format fm_min("----Nb of wales minima:%d; nb of Tomato minima %d; nb of common minima: %d\n") ;
    fm_min % nb_bln_mins %  nb_dag_mins % nb_common_mins;
    boost::format fm_saddles("----Nb of wales saddles:%d; nb of Tomato saddles %d; nb of common saddles: %d\n") ;
    fm_saddles % nb_bln_saddles % nb_dag_saddles % nb_common_saddles;

    std::cout<<fm_min<<fm_saddles;
  }
  template<class Container, class DAG>
  void write_to_xml_file_tomato_cpts(const DAG& dag, std::ofstream& out){
    Container cpts_one, cpts_zero;
    boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);

    typename DAG::Vertices_iterator itb = dag.vertices_begin(), ite = dag.vertices_end();
    for (; itb != ite ;itb++){
      typename DAG::Vertex u = *itb;

      if (dag[u].index == 0) cpts_zero.push_back(*dag[u].cp);
      if (dag[u].index == 1) cpts_one.push_back(*dag[u].cp);
					  
    }
   
      // *xml <<boost::serialization::make_nvp("nb_tomato_mins", nb_dag_mins);
      // *xml <<boost::serialization::make_nvp("nb_wales_mins", nb_bln_mins);
      // *xml <<boost::serialization::make_nvp("nb_commun_mins", nb_commun_mins);
      *xml <<boost::serialization::make_nvp("sigma_0", cpts_zero);

      // *xml <<boost::serialization::make_nvp("nb_tomato_saddles", nb_saddles_mins);
      // *xml <<boost::serialization::make_nvp("nb_wales_saddles", nb_saddles_mins);
      // *xml <<boost::serialization::make_nvp("nb_commun_saddles", nb_commun_saddles);
      *xml <<boost::serialization::make_nvp("sigma_1", cpts_one);
    delete xml; 
  }
   
  template < class Container, class InputIterator>
  void write_to_xml_file_wales_cpts(InputIterator begin, InputIterator end, std::ofstream& out){
    boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
    
   Container cpts;

    for(InputIterator it = begin; it != end; it++)
      if((*it)->is_min_wales() || (*it)->is_saddle_wales())  cpts.push_back(*(*it));

    *xml <<boost::serialization::make_nvp("cpts", cpts);
    delete xml;
  }
};

struct Stats_for_BLN_with_saMSDiag{
  template <class DAG>
  void compare_bln_with_samsdiag_cpts(const DAG& dag){
    std::cout<<"++Stats comparison Wales and saMSDiag:"<<std::endl;
    int nb_common_mins = 0;
    int nb_common_saddles = 0;
    int nb_dag_mins = 0;
    int nb_dag_saddles = 0;
    int nb_bln_saddles = 0;
    int nb_bln_mins = 0 ;
    typename DAG::Vertices_iterator itb = dag.vertices_begin(), ite = dag.vertices_end();

    nb_bln_saddles = dag[*itb].cp->get_nb_bln_saddles();
    nb_bln_mins = dag[*itb].cp->get_nb_bln_mins();
    for (; itb != ite ;itb++){
      typename DAG::Vertex u = *itb;
      if (dag[u].cp->get_morse_index() == 0){
	nb_dag_mins++;
 	if(dag[u].cp->is_min_wales()) nb_common_mins++;
      }
      if (dag[u].cp->get_morse_index() == 1){
	nb_dag_saddles++;
 	if(dag[u].cp->is_saddle_wales()) nb_common_saddles++;
      } 
      
    }  

    boost::format fm_min("----Nb of wales minima:%d; nb of saMSDiag minima %d; nb of common minima: %d\n") ;
    fm_min % nb_bln_mins %  nb_dag_mins % nb_common_mins;
    boost::format fm_saddles("----Nb of wales saddles:%d; nb of saMSDiag saddles %d; nb of common saddles: %d\n") ;
    fm_saddles % nb_bln_saddles % nb_dag_saddles % nb_common_saddles;

      std::cout<<fm_min<<fm_saddles;
  }

  
  template <class Container, class InputIterator>
  void write_to_xml_file_wales_cpts(InputIterator begin, InputIterator  end, std::ofstream& out){
    boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
    
    Container cpts_zero, cpts_one;

    for(InputIterator it = begin; it != end; it++){
      if((*it)->is_min_wales())  cpts_zero.push_back(*(*it));
      if ((*it)->is_saddle_wales()) cpts_one.push_back(*(*it));
    }
    *xml <<boost::serialization::make_nvp("sigma_0", cpts_zero);
    *xml <<boost::serialization::make_nvp("sigma_1", cpts_one);

    delete xml;
  }
  template <class Container, class DAG>
  void write_to_xml_file_samsdiag_cpts(const DAG& dag, std::ofstream& out){
    Container cpts_zero, cpts_one;
    boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);

    typename DAG::Vertices_iterator itb = dag.vertices_begin(), ite = dag.vertices_end();

    for (; itb != ite ;itb++){
      typename DAG::Vertex u = *itb;
      if (dag[u].cp->get_morse_index() == 0)
	cpts_zero.push_back(*dag[u].cp);
      
      if (dag[u].cp->get_morse_index() == 1) 
    	cpts_one.push_back(*dag[u].cp);
    }
      // *xml <<boost::serialization::make_nvp("nb_samsdiag_mins", nb_dag_mins);
      // *xml <<boost::serialization::make_nvp("nb_wales_mins", nb_bln_mins);
      // *xml <<boost::serialization::make_nvp("nb_commun_mins", nb_commun_mins);
      *xml <<boost::serialization::make_nvp("sigma_0", cpts_zero);

      // *xml <<boost::serialization::make_nvp("nb_samsdiag_saddles", nb_saddles_mins);
      // *xml <<boost::serialization::make_nvp("nb_wales_saddles", nb_saddles_mins);
      // *xml <<boost::serialization::make_nvp("nb_commun_saddles", nb_commun_saddles)
	;
      *xml <<boost::serialization::make_nvp("sigma_1", cpts_one);

    delete xml;
}

};
#endif
