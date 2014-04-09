#ifndef _TRRT_SAMPLER_SCENE_HPP_
#define _TRRT_SAMPLER_SCENE_HPP_

#include "Graphic_graph_scene.hpp"

class TRRT_sampler_scene_base
{

public:

  virtual bool generate_sample(void) = 0;

  //Init

public:

  virtual void initialize(void) = 0;

  virtual void init_sample_generation(void) = 0;

  //Accessors

public:

  virtual double get_normalize_factor(void)const = 0;

  virtual double get_current_T(void)const = 0;

  virtual double get_x_init(void)const = 0;

  virtual double get_y_init(void)const = 0;

  virtual double get_temp_init(void)const = 0;

  virtual double get_x_min(void)const = 0;

  virtual double get_y_min(void)const = 0;

  virtual double get_x_max(void)const = 0;

  virtual double get_y_max(void)const = 0;

  virtual unsigned get_number_of_generated_samples(void)const = 0;

  virtual unsigned get_number_of_samples_to_generate(void)const = 0;

  //Modifiers

public:

  virtual void set_init_point_x(double x) = 0;

  virtual void set_init_point_y(double y) = 0;

  virtual bool set_x_min(double x) = 0;

  virtual bool set_x_max(double x) = 0;

  virtual bool set_y_min(double y) = 0;

  virtual bool set_y_max(double y) = 0;

  virtual void set_number_of_samples_to_generate(int n) = 0;

  virtual void set_normalize_factor(double d) = 0;

  virtual void set_number_of_fails(int i) = 0;

  virtual void set_temp_init(double d) = 0;

  virtual void set_lambda_tmf(double d) = 0;

  virtual void set_delta(double d) = 0;

  virtual void set_R_gas(double d) = 0;

  //Scene

public:

  virtual void set_visible_vertices(bool b) = 0;

  virtual void set_visible_edges(bool b) = 0;

  virtual int get_number_of_samples(void)const = 0;

  virtual void set_level_set(int i) = 0;

  virtual void clear(void) = 0;

};


template <class _TRRTSamplerTraits, class _GraphicSceneBase, class _GetCoordinates, class _IsLowerVertex>
class T_TRRT_sampler_scene : 
  public T_Graphic_graph_scene<typename _TRRTSamplerTraits::TRRT_sampler::Tree,
			       _GraphicSceneBase,
			       _GetCoordinates,
			       _IsLowerVertex>,
  public TRRT_sampler_scene_base
{
  //Types

public:

  typedef _TRRTSamplerTraits                            TRRTSamplerTraits;

  typedef _GetCoordinates                               GetCoordinates;

  typedef _GraphicSceneBase                             GraphicSceneBase;

  typedef _IsLowerVertex                                IsLowerVertex;

  typedef T_TRRT_sampler_scene<TRRTSamplerTraits,
			       GraphicSceneBase,
			       GetCoordinates,
			       IsLowerVertex>           Self;

  typedef typename TRRTSamplerTraits::TRRT_sampler      TRRT_sampler;
  
  typedef typename TRRTSamplerTraits::Distance_function Distance_function;
  
  typedef typename TRRTSamplerTraits::NNG_query         NNG_query;

  typedef typename TRRTSamplerTraits::Sample_generator  Sample_generator;

  typedef typename TRRT_sampler::Tree                   Tree;

  typedef T_Graphic_graph_scene<Tree,
				GraphicSceneBase,
				GetCoordinates,
				IsLowerVertex>          Base;

  //Attributes

private:
  
  NNG_query*                   m_query;

  Sample_generator*            m_sample_generator;

  TRRT_sampler*                m_sampler;

  Distance_function            m_dist;

  Sample_rep*                  m_init_point;

  std::pair<double, double>    m_bbox_min;

  std::pair<double, double>    m_bbox_max;

  unsigned                     m_number_of_samples_to_generate;

  unsigned                     m_number_of_generated_samples;
  
  double                       m_normalize_factor;

  double                       m_lambda_Tmf;

  double                       m_temp_init;
  
  int                          m_nb_fails;

  double                       m_delta;

  double                       m_R_gas;

  //Constructors

public:

  inline T_TRRT_sampler_scene(GetCoordinates* get_coordinates = NULL):
    Base(get_coordinates),
    m_bbox_min(std::make_pair(-1, -1)),
    m_bbox_max(std::make_pair(1, 1)),
    m_query(new NNG_query()),
    m_init_point(NULL),
    m_sample_generator(NULL),
    m_sampler(NULL),
    m_number_of_samples_to_generate(1),
    m_normalize_factor(1),
    m_lambda_Tmf(1.1),
    m_temp_init(100),
    m_nb_fails(10),
    m_delta(0.1), 
    m_R_gas(8.31)
  {
    std::vector<double> coords(2, 0.);
    this->m_init_point = new Sample_rep(2, coords.begin(), coords.end());
    this->initialize();
  }

  inline T_TRRT_sampler_scene(GraphicSceneBase* scene, GetCoordinates* get_coordinates = NULL):
    Base(scene, get_coordinates),
    m_bbox_min(std::make_pair(-1, -1)),
    m_bbox_max(std::make_pair(1, 1)),
    m_query(new NNG_query()),
    m_init_point(NULL),
    m_sample_generator(NULL),
    m_sampler(NULL),
    m_number_of_samples_to_generate(1),
    m_normalize_factor(1),
    m_lambda_Tmf(1.1),
    m_temp_init(100),
    m_nb_fails(10),
    m_delta(0.1), 
    m_R_gas(8.31)
  {
    std::vector<double> coords(2, 0.);
    this->m_init_point = new Sample_rep(2, coords.begin(), coords.end());
    this->initialize();
  }

  ~T_TRRT_sampler_scene()
  {
    Base::~Base();
    if(this->m_init_point != NULL)
      delete this->m_init_point;
    if(this->m_query != NULL)
      delete this->m_query;
    if(this->m_sample_generator != NULL)
      delete this->m_sample_generator;
    if(this->m_sampler != NULL)
      delete this->m_sampler;
  }

  //Methods

public:

  inline bool generate_sample(void)
  {

    std::pair<typename TRRT_sampler::Traits::vertex_descriptor, bool> p = this->m_sampler->run();
    if(p.second)
      {
	this->m_number_of_generated_samples++;

	Base::add_new_vertex(p.first);

	for(typename TRRT_sampler::Traits::out_edge_iterator 
	      it = boost::out_edges(p.first, this->m_sampler->get_tree()).first;
	    it != boost::out_edges(p.first, this->m_sampler->get_tree()).second; it++)
	  {
	    typename Base::Graphic_edge* e = Base::add_new_edge(*it);
	    e->set_item_colored(true);
	    if(this->m_sampler->get_tree()[*it].temp >= this->m_temp_init/10)
	      e->set_color(1, 0, 0);
	    else
	      e->set_color(this->m_sampler->get_tree()[*it].temp/this->m_temp_init*10, 0, (this->m_temp_init/10 - this->m_sampler->get_tree()[*it].temp)/this->m_temp_init*10);
	  }
      }

    return p.second;
  }

  //Init

public:

  inline void initialize(void)
  {
    if(this->m_query != NULL)
      delete this->m_query;
    if(this->m_sample_generator != NULL)
      delete this->m_sample_generator;
    if(this->m_sampler != NULL)
      delete this->m_sampler;
    this->m_query = new NNG_query();
    this->m_query->init(this->m_dist);
    std::vector<std::pair<double, double> > bbox;
    bbox.push_back(std::make_pair(this->m_bbox_min.first, this->m_bbox_max.first));
    bbox.push_back(std::make_pair(this->m_bbox_min.second, this->m_bbox_max.second));
    this->m_sample_generator = new Sample_generator(bbox.begin(), bbox.end());
    this->m_sample_generator->set_init_point(*this->m_init_point);
    this->m_sampler = new TRRT_sampler(*this->m_query, *this->m_sample_generator);
    
    
    this->m_sampler->set_params(this->m_lambda_Tmf, this->m_temp_init,
				this->m_nb_fails, this->m_delta, 
				0, this->m_R_gas);//0 for Boltzmann constant, we do not use it
    this->m_sampler->init_tree();
    Base::build_scene(this->m_sampler->get_tree());
    Base::get_coordinates().set_normalized_energy(this->m_normalize_factor);
  }

  inline void init_sample_generation(void)
  {
    this->m_number_of_generated_samples = 0;
  }

  //Accessors

public:

  inline double get_normalize_factor(void)const
  {
    return this->m_normalize_factor;
  }

  inline double get_current_T(void)const
  {
    assert(this->m_sampler != NULL);
    return this->m_sampler->m_T;
  }

  inline double get_x_init(void)const
  {
    assert(this->m_init_point != NULL);
    return this->m_init_point->cartesian(0);
  }

  inline double get_y_init(void)const
  {
    assert(this->m_init_point != NULL);
    return this->m_init_point->cartesian(1);
  }

  inline double get_temp_init(void)const
  {
    return this->m_temp_init;
  }

  inline double get_x_min(void)const
  {
    return this->m_bbox_min.first;
  }

  inline double get_y_min(void)const
  {
    return this->m_bbox_min.second;
  }

  inline double get_x_max(void)const
  {
    return this->m_bbox_max.first;
  }

  inline double get_y_max(void)const
  {
    return this->m_bbox_max.second;
  }

  inline unsigned get_number_of_generated_samples(void)const
  {
    return this->m_number_of_generated_samples;
  }

  inline unsigned get_number_of_samples_to_generate(void)const
  {
    return this->m_number_of_samples_to_generate;
  }

  //Modifiers

public:

  inline void set_init_point_x(double x)
  {
    std::list<double> coords;
    coords.push_back(x);
    double y = 0;
    if(this->m_init_point != NULL)
      {
	y = (*this->m_init_point)[1];
	delete this->m_init_point;
      }
    coords.push_back(y);
    this->m_init_point = new Sample_rep(2, coords.begin(), coords.end());
  }

  inline void set_init_point_y(double y)
  {
    std::list<double> coords;
    double x = 0;
    if(this->m_init_point != NULL)
      {
	x = (*this->m_init_point)[0];
	delete this->m_init_point;
      }
    coords.push_back(x);
    coords.push_back(y);
    this->m_init_point = new Sample_rep(2, coords.begin(), coords.end());
  }

  inline bool set_x_min(double x)
  {
    this->m_bbox_min.first = x;
    return x < this->m_bbox_max.first;
  }

  inline bool set_x_max(double x)
  {
    this->m_bbox_max.first = x;
    return this->m_bbox_min.first < x;
  }

  inline bool set_y_min(double y)
  {
    this->m_bbox_min.second = y;
    return y < this->m_bbox_max.second;
  }

  inline bool set_y_max(double y)
  {
    this->m_bbox_max.second = y;
    return this->m_bbox_min.second < y;
  }

  inline void set_number_of_samples_to_generate(int n)
  {
    this->m_number_of_samples_to_generate = n;
  }

  inline void set_normalize_factor(double d)
  {
    this->m_normalize_factor = d;
  }

  inline void set_number_of_fails(int i)
  {
    this->m_nb_fails = i;
  }

  inline void set_temp_init(double d)
  {
    this->m_temp_init = d;
  }

  inline void set_lambda_tmf(double d)
  {
    this->m_lambda_Tmf = d;
  }

  inline void set_delta(double d)
  {
    this->m_delta = d;
  }

  inline void set_R_gas(double d)
  {
    this->m_R_gas = d;
  }

  //scene

public:

  inline int get_number_of_samples(void)const
  {
    return Base::get_vertices_scene()->get_number_of_items();
  }

  inline void set_visible_vertices(bool b)
  {
    return Base::get_vertices_scene()->set_visible(b);
  }

  inline void set_visible_edges(bool b)
  {
    return Base::get_edges_scene()->set_visible(b);
  }

  inline void set_level_set(int i)
  {
    return Base::set_level_set(i);
  }

  inline void clear(void)
  {
    return Base::clear();
  }


};

#endif
