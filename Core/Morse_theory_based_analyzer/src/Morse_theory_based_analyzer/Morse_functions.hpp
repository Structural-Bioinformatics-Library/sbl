#ifndef _MORSE_FUNCTIONS_HPP_
#define _MORSE_FUNCTIONS_HPP_

template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_elevated_NNG
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Point;
  
  const Graph* graph;
  inline T_Morse_function_for_elevated_NNG(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);
    if(IsReversedMorseFunction)
      return -(*graph)[u].second;
    else
      return (*graph)[u].second;
  }
};

template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Point;
  
  const Graph* graph;
  inline T_Morse_function_for_elevated_NNG(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);
    if(IsReversedMorseFunction)
      return -(*graph)[u].second;
    else
      return (*graph)[u].second;
  }
};


#endif
