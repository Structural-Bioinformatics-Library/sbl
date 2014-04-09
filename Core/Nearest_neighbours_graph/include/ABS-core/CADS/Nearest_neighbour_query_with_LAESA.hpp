
#ifndef _NEAREST_NEIGHBOUR_QUERY_WITH_LAESA_H_
#define _NEAREST_NEIGHBOUR_QUERY_WITH_LAESA_H_
#include <string>
#include <iostream>
#include <fstream>

#include <cstdlib>
#include <vector>
#include <ABS-core/CADS/KNN_for_metric_space.hpp>
namespace CADS{

  template <class SampleRep,class DistanceFunction>class T_Nearest_neighbour_query_with_LAESA_base;
  template <class SampleRep,class DistanceFunction>class T_K_nearest_neighbour_query_with_LAESA;
  template <class SampleRep,class DistanceFunction>class T_R_nearest_neighbour_query_with_LAESA;



  template <class SampleRep,class DistanceFunction>
  class T_Nearest_neighbour_query_with_LAESA_base{

  public:
    typedef T_Nearest_neighbour_query_with_LAESA_base<SampleRep, DistanceFunction>            
    Self;


  
    typedef DistanceFunction                                         Distance_function;
  
    typedef SampleRep                                                Sample_rep;

    typedef Sample_rep*                                              Sample_rep_ptr;

    typedef std::vector<Sample_rep_ptr>                              Sample_rep_ptr_vector;

    typedef typename Sample_rep_ptr_vector::const_iterator           Sample_rep_ptr_const_iterator;

    typedef typename Sample_rep_ptr_vector::iterator                 Sample_rep_ptr_iterator;

    typedef int                                                      Index_type;

    typedef typename DistanceFunction::NT                             NT;

    struct Distance_for_knn_base;
 
    typedef Distance_for_knn_base                                     Distance_for_knn;
 
    typedef CADS::T_KNN_for_metric_space<SampleRep*, 
					 Distance_for_knn>            KNN_for_metric_space;

  protected:
  
    Sample_rep_ptr_vector                                                    m_cont;

    Distance_for_knn                                                         m_distance_for_knn;

    KNN_for_metric_space                                                     m_knn_for_metric_space;

    int                                                                      m_nb_pivots;

    int    m_loss;
  public:

    T_Nearest_neighbour_query_with_LAESA_base(void) 
      : m_nb_pivots(20),
	m_loss(0.1),
	m_distance_for_knn(this),
	m_knn_for_metric_space(m_distance_for_knn)    
    {
    }

    void init(const DistanceFunction& distance)
    {
      m_distance_for_knn.set_distance(distance);
      
      m_knn_for_metric_space.set_no_union_find_mode();
      m_knn_for_metric_space.set_looseness(this->m_loss);

      std::cout<<"----Created empty database for LAESA"<<std::endl;

    }

    template<class InputIterator>
    void init(InputIterator begin, InputIterator end, const DistanceFunction& distance)
    {


      for(InputIterator it = begin; it != end; it++)
	m_cont.push_back(*it);
      m_distance_for_knn.set_distance(distance);
      
      m_knn_for_metric_space.set_no_union_find_mode();
      m_knn_for_metric_space.build(this->m_cont.begin(), this->m_cont.end(), m_nb_pivots);
      m_knn_for_metric_space.set_looseness(this->m_loss);

      std::cout<<"----Created database for LAESA"<<std::endl;

    }
    
   
    Sample_rep_ptr_vector& get_cont(){return m_cont;}
    const Sample_rep_ptr_vector& get_cont()const{return m_cont;}

  };

  template <class SampleRep,class DistanceFunction>
  struct T_Nearest_neighbour_query_with_LAESA_base<SampleRep, DistanceFunction>::
    Distance_for_knn_base
  {

    typedef typename DistanceFunction::NT                             NT;

  protected:

    const DistanceFunction*   m_distance;

    const Self&               m_laesa;

  public:

    Distance_for_knn_base(const Self* laesa):m_laesa(*laesa), m_distance(NULL){}
    Distance_for_knn_base(const Self* laesa,const DistanceFunction& distance):m_laesa(*laesa), m_distance(&distance){}

  public:

    void set_distance(const DistanceFunction& distance)
    {
      m_distance = &distance;
    }

    NT operator()(const Sample_rep& u,const Sample_rep& v)const
    {
      assert(m_distance != NULL);
      return (*m_distance)(u, v);
    }

    NT operator()(Sample_rep* u, Sample_rep* v)const
    {
      assert(m_distance != NULL);
      return (*m_distance)(u, v);
    }
    NT operator()(Index_type index_u, Index_type index_v)const
    {
      assert(m_distance != NULL);
      return (*m_distance)(*m_laesa.get_cont()[index_u], *m_laesa.get_cont()[index_v]);
    }

  };

  
  template <class SampleRep,class DistanceFunction>
  class T_R_nearest_neighbour_query_with_LAESA: 
    public T_Nearest_neighbour_query_with_LAESA_base <SampleRep, DistanceFunction> {
   

  public:
    typedef T_Nearest_neighbour_query_with_LAESA_base <SampleRep, DistanceFunction>   Base;
    typedef typename Base::NT                                                         NT;
    typedef typename Base::Index_type                                                 Index_type;
    

  protected:
    NT  m_range;

  public:
    T_R_nearest_neighbour_query_with_LAESA(NT range): Base(), m_range(range){}

    template<class InputIterator>
    void init(InputIterator begin, InputIterator end, const DistanceFunction& distance)
    {
      Base::init(begin,end,distance);
    } 



    //!Functor
    template<class OutputIterator>
    void operator()(Index_type index_u, OutputIterator out){

      std::vector<Index_type>      results;

      //search neighbours for each sample      
      this->m_knn_for_metric_space.nearest_neighbors_by_range_of_index(index_u, this->m_range, 
								       std::back_inserter(results));

      for(unsigned i = 0; i < results.size();i++)
	{
	  Index_type index_v = results[i];

	  *out = std::make_pair(index_v,
				this->m_knn_for_metric_space.get_distance(index_u,index_v));
	  out++;
	  
	}//end for neighbours
      
    }
   
  };
  template <class SampleRep,class DistanceFunction>
  class T_K_nearest_neighbour_query_with_LAESA: 
    public T_Nearest_neighbour_query_with_LAESA_base <SampleRep, DistanceFunction> {
  
  public:
    typedef T_Nearest_neighbour_query_with_LAESA_base <SampleRep, DistanceFunction>   Base;
    typedef typename Base::Index_type                                                 Index_type;

  protected: 
    unsigned m_nb_nn;
    unsigned m_change_pivots;

  public:
    T_K_nearest_neighbour_query_with_LAESA(unsigned nb_nn = 1): Base(), m_nb_nn(nb_nn), m_change_pivots(){this->m_change_pivots = 2*Base::m_nb_pivots;}
    inline void set_nb_nn(unsigned i){this->m_nb_nn = i;}
    void init(const DistanceFunction& distance)
    {
      Base::init(distance);
    } 
    template<class InputIterator>
    void init(InputIterator begin, InputIterator end, const DistanceFunction& distance)
    {
      Base::init(begin,end,distance);
    } 
   
    template<class OutputIterator>
    void operator()(Index_type index_u, OutputIterator out){

      std::vector<Index_type>      results;
      
      //search neighbours for each sample      
      this->m_knn_for_metric_space.k_nearest_neighbors_of_index(index_u, m_nb_nn, 
								std::back_inserter(results));

      for(unsigned i = 0; i < results.size();i++)
	{
	  Index_type index_v = results[i];

	  *out =std::make_pair(index_v,
			       this->m_knn_for_metric_space.get_distance(index_u,index_v));
	  out++;
	  
	}//end for neighbours
      
    }
    template<class OutputIterator>
    void operator()(const SampleRep& p, OutputIterator out){


      //search neighbours for each sample      
         
      const SampleRep& q = this->m_knn_for_metric_space.nearest_neighbor_of_point(p);

      *out =std::make_pair(q, this->m_knn_for_metric_space.get_distance(p,q));
      out++;
	  
    }
  
    std::pair<SampleRep*, typename Base::NT> run_linear_search(SampleRep* p)
    {
      if(Base::m_cont.empty())
	return std::make_pair(p, 0);

      SampleRep* q = Base::m_cont[0];
      if(p == q)
	return std::make_pair(q, 0);
      typename Base::NT d_min = this->m_knn_for_metric_space.get_distance(p,q);
      for(unsigned i = 1; i < Base::m_cont.size(); i++)
	if(Base::m_cont[i] == p)
	  return std::make_pair(Base::m_cont[i], 0);
	else
	  {
	    typename Base::NT d =  this->m_knn_for_metric_space.get_distance(p,Base::m_cont[i]);
	    if(d < d_min)
	      {
		q = Base::m_cont[i];
		d_min = d;
	      }
	}
      
      return std::make_pair(q, d_min);
    }
  
    std::pair<SampleRep*, typename Base::NT> operator()(SampleRep* p){
      if(this->m_knn_for_metric_space.get_number_of_pivots() < Base::m_nb_pivots)
	return this->run_linear_search(p);

      //search neighbours for each sample      
         
      SampleRep* q = this->m_knn_for_metric_space.nearest_neighbor_of_point(p);

      return std::make_pair(q, this->m_knn_for_metric_space.get_distance(p,q));
	    
    }
    
    void add_point_to_query(SampleRep* p){
      Base::m_cont.push_back(p);
    }
    
    Index_type add_point_to_database(SampleRep* p){
      return Base::m_knn_for_metric_space.add_new_point(p);
    }
    
    Index_type add_point_with_reinit(SampleRep* p){
      this->add_point_to_query(p);
      Index_type i = this->add_point_to_database(p);
      if(Base::m_cont.size() == 2*Base::m_nb_pivots)
	{
	  this->init();
	}
      else if(Base::m_cont.size() == 2*this->m_change_pivots)
	{
	  this->init();
	  this->m_change_pivots = 2*this->m_change_pivots;
	}

      return i;
    }
 

    typename Base::KNN_for_metric_space& get_database(){
      return this->m_knn_for_metric_space;
    }

    bool init(){
      // std::cout<<"LAESA NB POINTS INIT: "<<Base::m_cont.size()<<std::endl;
      if(Base::m_cont.size() < Base::m_nb_pivots)
	return false;

      Base::m_knn_for_metric_space.reset();
      this->m_knn_for_metric_space.build(Base::m_cont.begin(),
					 Base::m_cont.end(),
					 Base::m_nb_pivots);
      return true;
    } 
    bool reinit(){
      return init();
    } 
  };

}

#endif
