#ifndef _GET_ENERGY_LANDSCAPE_SAMPLE_COORDINATES_HPP_
#define _GET_ENERGY_LANDSCAPE_SAMPLE_COORDINATES_HPP_

template <class Sample, class EnergyLandscapeGraphTraits>
class T_Get_energy_landscape_sample_coordinates
{

  //Types

public:

  typedef T_Get_energy_landscape_sample_coordinates
  <Sample, EnergyLandscapeGraphTraits>                 Self;

  typedef typename EnergyLandscapeGraphTraits::Vertex    Vertex;

  typedef typename EnergyLandscapeGraphTraits::Edge      Edge;

  typedef typename EnergyLandscapeGraphTraits::Graph     Graph;

  //Attributes

private:

  const Graph* m_graph;
  
  double                      m_normalized_energy;

  //Constructors
  
public:

  T_Get_energy_landscape_sample_coordinates(void)
    : m_graph(NULL) 
  {
  }

  T_Get_energy_landscape_sample_coordinates
  (const Graph& graph)
    : m_graph(&graph),
      m_normalized_energy(get_normalized_energy(graph))
  {
  }

  //Accessors

private:

  template <class InputIterator>
  double get_minimal_energy
  (InputIterator begin, InputIterator end)const
  {
    double min = 0;
    for(InputIterator it = begin; it != end; it++)
      if(it == begin || min > (*this->m_graph)[*it].sample->get_energy())
	min = (*this->m_graph)[*it].sample->get_energy();

    return min;
  }

  template <class InputIterator>
  double get_maximal_energy
  (InputIterator begin, InputIterator end)const
  {
    double max = 0;
    for(InputIterator it = begin; it != end; it++)
      if(it == begin || max < (*this->m_graph)[*it].sample->get_energy())
	max = (*this->m_graph)[*it].sample->get_energy();

    return max;
  }

  template <class InputIterator>
  double get_minimal_coordinate
  (InputIterator begin, InputIterator end, unsigned i)const
  {
    double min = 0;
    for(InputIterator it = begin; it != end; it++)
      if(it == begin || min > (*(*this->m_graph)[*it].sample)[i])
	min = (*(*this->m_graph)[*it].sample)[i];

    return min;
  }

  template <class InputIterator>
  double get_maximal_coordinate
  (InputIterator begin, InputIterator end, unsigned i)const
  {
    double max = 0;
    for(InputIterator it = begin; it != end; it++)
      if(it == begin || max < (*(*this->m_graph)[*it].sample)[i])
	max = (*(*this->m_graph)[*it].sample)[i];

    return max;
  }

  double get_normalized_energy(const Graph& graph)const
  {
    double max_e = this->get_maximal_energy(boost::vertices(graph).first, 
					    boost::vertices(graph).second);
    double min_e = this->get_minimal_energy(boost::vertices(graph).first, 
					    boost::vertices(graph).second);
    double max_x = this->get_maximal_coordinate
      (boost::vertices(graph).first, 
       boost::vertices(graph).second, 0);
    double min_x = this->get_minimal_coordinate
      (boost::vertices(graph).first, 
       boost::vertices(graph).second, 0);
    return (max_x - min_x)/(max_e - min_e);
  }
  
  //Functors

public:

  double operator()(const Sample* sample, unsigned i)const
  {
    assert(sample->dimension() == 2 ||
	   sample->dimension() == 3);
    switch(i)
      {
      case 0:
	return (*sample)[0];
      case 1: 
	return (*sample)[1];
      case 2: 
	return (sample->dimension() == 2) ? 
	  sample->get_energy()*this->m_normalized_energy :
	(*sample)[2];
      }
  }

  double operator()(Vertex v, unsigned i)const
  {
    assert(this->m_graph != NULL);
    assert(i <= (*this->m_graph)[v].sample->dimension());
    return (*this)((*this->m_graph)[v].sample, i);
  }

  double operator()(Edge e, unsigned i, bool is_source)const
  {
    assert(this->m_graph != NULL);

    if(is_source)
      return (*this)(boost::source(e, *this->m_graph), i);
    else
      return (*this)(boost::target(e, *this->m_graph), i);
  }

};

#endif
