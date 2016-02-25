#ifndef _NEAREST_NEIGHBOUR_EXACT_NAIVE_HPP_
#define _NEAREST_NEIGHBOUR_EXACT_NAIVE_HPP_

#include <map>
#include <vector>

//i===============================================================================
// This class is an exact naive approach that computes the k (a fixed number) of neighbours
// of each EL sample. A single pass over the data is made.
//i===============================================================================

template <class DistanceFunction>
class T_Nearest_neighbour_query_exact_naive{

public:
    
    typedef int                                Index_type;
    
    typedef typename DistanceFunction::FT      NT;
    
    typedef std::multimap<NT, Index_type>      Distance_to_index_map;
    
    typedef std::vector<Distance_to_index_map> All_distances_map;

private:

  All_distances_map m_sorted_distances;
  unsigned m_nb_nn;
  
public:
    
  T_Nearest_neighbour_query_exact_naive(unsigned nb_nn): m_nb_nn(nb_nn){};

  template<class InputIteraror>
  void init(InputIterator begin, InputIterator end, 
                                const DistanceFunction& distance);
  
  template<class OutputIteraror>
  OutputIteraror operator ()(Index_type index_u, unsigned k, 
                             OutputIteraror out)const;
};

template <class DistanceFunction>
template <class InputIterator>
T_Nearest_neighbour_query_exact_naive<DistanceFunction>:: 
init(InputIterator begin, InputIterator end, 
                            const DistanceFunction& distance)
{
    for(InputIterator it = begin; it != end; it++)    
        m_sorted_distances.push_back(Distance_to_index_map());
    
    Index_type i = 0;
    for(InputIterator it = begin; it != end; it++, i++)
    {
        Index_type j = i + 1;
        InputIterator jt = it; jt++;
        for(; jt != end; jt++, j++)
        {
            NT d = distance(**it, **jt);
            m_sorted_distances[i].insert(std::make_pair(d, j));
            m_sorted_distances[j].insert(std::make_pair(d, i));            
        }
    }
    
}

template <class DistanceFunction>
template<class OutputIteraror>
OutputIteraror T_Nearest_neighbour_query_exact_naive<DistanceFunction>:: 
operator ()(Index_type index_u, unsigned k, OutputIteraror out)const
{
    unsigned i = 0;
    typename Distance_to_index_map::const_iterator 
        it = m_sorted_distances[index_u].begin();
    while(i < k && it != m_sorted_distances[index_u].end())
    {
        *out = std::make_pair((*it).second, (*it).first);
        out++;
        i++;
    }
    
    return out;
}

#endif
