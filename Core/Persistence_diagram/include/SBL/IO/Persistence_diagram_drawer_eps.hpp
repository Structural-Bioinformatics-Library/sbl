#ifndef _SBL_GT_PERSISTENCE_DIAGRAM_DRAWER_EPS_HPP_
#define _SBL_GT_PERSISTENCE_DIAGRAM_DRAWER_EPS_HPP_

/**
   \file Persistence_diagram_drawer_eps.hpp
   \brief Drawer of persistence diagrams in eps file format.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None

 
   <b>External Dependency list</b> : None
*/

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    class Persistence_diagram_drawer_eps;

    /**
       \addPackageComponent{Persistence_diagram,  Persistence_diagram_drawer_eps,

       Drawer of persistence diagrams in eps file format.,

       Drawer of persistence diagrams in eps file format.
       }
    */
    class Persistence_diagram_drawer_eps
    {

      //Types

    public:

      typedef Persistence_diagram_drawer_eps Self;

      //! \name Functor
      //! @{  

    public:

      template <class InputIterator>
      inline void operator()(InputIterator begin, InputIterator end, std::ostream& out)const;
        
      //! @}
      //! \name Internal Methods
      //! @{  

    private: 

      template <class FT>
      inline void print_preambule(const FT& max, std::ostream& out)const;

      template <class FT>
      inline void print_identity(const FT& max, std::ostream& out)const;

      template <class IntervalType>
      inline void print_interval_point(const typename IntervalType::first_type& scale, const IntervalType& interval, std::ostream& out)const;
      
      //! @}

    };//end class Persistence_diagram_drawer_eps

    template <class InputIterator>
    void Persistence_diagram_drawer_eps::
    operator()(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      typename InputIterator::value_type::first_type max;

      for(InputIterator it = begin; it != end; it++)
	{
	  if(it == begin || it->first > max)
	    max = it->first;
	  if(it->second > max)
	    max = it->second;
	}

      
      typename InputIterator::value_type::first_type scale;
      if(500 > max)
	scale = 500 / max;
      else
	scale = 1;

      this->print_preambule(scale*max, out);
      this->print_identity(scale*max, out);

      for(InputIterator it = begin; it != end; it++)
	this->print_interval_point(scale, *it, out);

    }

    template <class FT>
    void Persistence_diagram_drawer_eps::
    print_preambule(const FT& max, std::ostream& out)const
    {
      out << "%%PS-Adobe-3.0 EPSF-3.0" << std::endl;
      out<< "%%Creator: someone or something"<<std::endl;
      out<< "%%BoundingBox: 0 0 " << max << " " << max <<std::endl;
      out<< "%%LanguageLevel: 2"<<std::endl;
      out<< "%%Pages: 1"<<std::endl;
      out<< "%%DocumentData: Clean7Bit"<<std::endl;

    }

    template <class FT>
    void Persistence_diagram_drawer_eps::
    print_identity(const FT& max, std::ostream& out)const
    {
      out << "newpath"<<std::endl;
      out << "0 0" << " moveto"<<std::endl;
      out << max << " " << max << " rlineto"<<std::endl;
      out << "closepath"<<std::endl;
      out << "gsave"<<std::endl;
      out << "0 0 0 setrgbcolor"<<std::endl;
      out << "fill"<<std::endl;
      out << "grestore"<<std::endl;
      out << "0 0 0 setrgbcolor"<<std::endl;
      out << "1 setlinewidth"<<std::endl;
      out << "stroke"<<std::endl;
    }

    template <class IntervalType>
    void Persistence_diagram_drawer_eps::
    print_interval_point(const typename IntervalType::first_type& scale, const IntervalType& interval, std::ostream& out)const
    {
      out << "newpath"<<std::endl;
      out << scale*interval.first << " " << scale*interval.second << " moveto"<<std::endl;
      out << "0 1 rlineto"<<std::endl;
      out << "1 0 rlineto"<<std::endl;
      out << "0 -1 rlineto"<<std::endl;
      out << "-1 0 rlineto"<<std::endl;
      out << "closepath"<<std::endl;
      out << "gsave"<<std::endl;
      out << "0 0 0 setrgbcolor"<<std::endl;
      out << "fill"<<std::endl;
      out << "grestore"<<std::endl;
      out << "0 0 0 setrgbcolor"<<std::endl;
      out << "1 setlinewidth"<<std::endl;
      out << "stroke"<<std::endl;
    }

  }//end namespace IO

}//end namespace SBL

#endif
