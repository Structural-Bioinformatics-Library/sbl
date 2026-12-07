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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
#ifndef _SBL_CADS_CONTAINER_OF_CONTAINERS_ITERATOR_HPP_
#define _SBL_CADS_CONTAINER_OF_CONTAINERS_ITERATOR_HPP_

/**
   \file Container_of_containers_iterator.hpp
   \brief Iterator over nested containers.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _STL_ITERATOR_
#define _STL_ITERATOR_
#include <iterator>
#endif

namespace SBL
{

  template <typename T>
  struct iterator {
    using value_type        = T;
    using pointer           = T*;
    using reference         = T&;
    using difference_type   = std::ptrdiff_t;
    using iterator_category = std::input_iterator_tag;
  };

  template <typename T>
  struct inner_iterator {
    using value_type        = typename T::value_type;
    using pointer           = typename T::pointer;
    using reference         = typename T::reference;
    using difference_type   = typename T::difference_type;
    using iterator_category = std::input_iterator_tag;
  };

  namespace CADS
  {

    //List of classes
    template <class OuterContainerIterator, class InnerContainerIterator> 
    class T_Container_of_containers_iterator_base;
    template <class OuterContainerIterator> 
    class T_Container_of_containers_iterator;
    template <class OuterContainerConstIterator> 
    class T_Container_of_containers_const_iterator;

    /**
       \sbl_add_package_internal_class{Specialized_iterators,
     
       \class T_Container_of_containers_iterator_base
     
       \brief Base representation of an iterator over nested containers.

       \details @{ It inherits from the SBL::inner_iterator base class that
       defines all the types required for defining an iterator. @}

       \tparam OuterContainerIterator Iterator type over the outer container.

       \tparam InnerContainerIterator Iterator type over the inner container.
       }
    */
    template <class OuterContainerIterator, class InnerContainerIterator>
    class T_Container_of_containers_iterator_base : 
      public SBL::inner_iterator<InnerContainerIterator>
    {
      
      // Public Types
	
    public:
	
      //! The class itself.
      typedef T_Container_of_containers_iterator_base
      <OuterContainerIterator, InnerContainerIterator>               Self;
	
      //! Base iterator declaring only the types.
      typedef SBL::iterator <InnerContainerIterator>                 Base;
	
      //! \name Attributes
      //! @{
	
    private:
	
      //! Iterator over the outer container.
      OuterContainerIterator     m_it;
	
      //! End iterator of the outer container.
      OuterContainerIterator     m_it_end;
      
      //! Iterator over an inner container.
      InnerContainerIterator     m_c_it;
	
      //! @}
      //! \name Constructors
      //! @{
	
    public:
	
      //! Constructs by copy.
      inline T_Container_of_containers_iterator_base(const Self& It);
	
      //! \brief Constructs by initializing the start and the end of the outer container.
      //! \details The iterator over the inner containers is
      //! automatically set to the beginning of the inner container
      //! pointed by it. If it points to the end of the outer container,
      //! a default iterator is created instead.
      inline T_Container_of_containers_iterator_base(const OuterContainerIterator& it, 
						     const OuterContainerIterator& it_end);
	
      //! @}
      //! \name Operators
      //! @{
	
    public:
	
      //! Access to the data pointed by the iterator over the inner container.
      inline typename InnerContainerIterator::reference operator*(void);

      //! Const access to the data pointed by the iterator over the inner container.
      inline const typename InnerContainerIterator::reference operator*(void)const;
	
      //! \brief Increment the iterator over the inner container. 
      //! \details If the end of the inner container is reached, the
      //! iterator over the outer container is incremented, and the
      //! iterator over the inner container is updated.
      inline Self& operator++(void);
	
      //! Post increment the iterator.
      inline Self operator++(int);
	
      //! Check that two iterators are equal by comparing the outer and inner iterators.
      inline bool operator==(const Self& it)const;
	
      //! Check that two iterators are different by comparing the outer and inner iterators.
      inline bool operator!=(const Self& it)const;
	
      //! }@

    };//end class T_Container_of_containers_iterator_base

    /**
       \sbl_add_package_main_class{Specialized_iterators, T_Container_of_containers_iterator,
       Iterator iterator over nested mutable containers.,

       \details ...

       \tparam OuterContainerIterator Iterator type over the outer container.
       }
    */
    template <class OuterContainerIterator> 
    class T_Container_of_containers_iterator : 
      public T_Container_of_containers_iterator_base<OuterContainerIterator,
						     typename OuterContainerIterator::value_type::iterator>
    {

      // Public Types
	
    public:

      typedef T_Container_of_containers_iterator
      <OuterContainerIterator>               Self;
	
      typedef T_Container_of_containers_iterator_base
      <OuterContainerIterator, 
       typename OuterContainerIterator::value_type::iterator>               Base;
	
      //! \name Constructors
      //! @{
	
    public:
	
      //! Constructs by copy.
      inline T_Container_of_containers_iterator(const Self& It)
	: Base(It)
      {
      }
	
      //! Constructs by initializing the start and the end of the outer container.
      inline T_Container_of_containers_iterator(const OuterContainerIterator& it,
						const OuterContainerIterator& it_end)
	: Base(it, it_end)
      {
      }
	
      //! @}
	
    };//end class T_Container_of_containers_iterator
    
    /**
       \sbl_add_package_main_class{Specialized_iterators, T_Container_of_containers_const_iterator,
       Iterator iterator over nested non-mutable containers.,

       \details ...

       \tparam OuterContainerIterator Iterator type over the outer container.
       }
    */
    template <class OuterContainerConstIterator> 
    class T_Container_of_containers_const_iterator : 
      public T_Container_of_containers_iterator_base<OuterContainerConstIterator,
						     typename OuterContainerConstIterator::value_type::const_iterator>
    {

      // Public Types
	
    public:
	
      typedef T_Container_of_containers_const_iterator
      <OuterContainerConstIterator>                Self;
	
      typedef T_Container_of_containers_iterator_base
      <OuterContainerConstIterator,
       typename OuterContainerConstIterator::value_type::const_iterator>               Base;
	
      //! \name Constructors
      //! @{
	
    public:
	
      //! Constructs by copy.
      inline T_Container_of_containers_const_iterator(const Self& It) 
	: Base(It)
      {
      }
	
      //! Constructs by initializing the start and the end of the outer container.
      inline T_Container_of_containers_const_iterator(const OuterContainerConstIterator& it, 
						      const OuterContainerConstIterator& it_end) 
	: Base(it, it_end)
      {
      }
	
      //! @}
	
    };//end class T_Container_of_containers_const_iterator

    //Implementation

    template <class OuterContainerIterator, class InnerContainerIterator>
    T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::
    T_Container_of_containers_iterator_base(const Self& It)
      : m_it(It.m_it), m_it_end(It.m_it_end), m_c_it(It.m_c_it)
    {
      while(this->m_it->begin() == this->m_it->end() && this->m_it != this->m_it_end)
	this->m_it++;
    }
  
    template <class OuterContainerIterator, class InnerContainerIterator>
    T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::
    T_Container_of_containers_iterator_base(const OuterContainerIterator& it, 
					    const OuterContainerIterator& it_end)
      : m_it(it),
	m_it_end(it_end),
	m_c_it((it != it_end) ? (*it).begin() : InnerContainerIterator())
    {
      while(this->m_it->begin() == this->m_it->end() && this->m_it != this->m_it_end)
	this->m_it++;
    }
  
    template <class OuterContainerIterator, class InnerContainerIterator>
    typename InnerContainerIterator::reference
    T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::operator*(void)
    {
      return *this->m_c_it;
    }

    template <class OuterContainerIterator, class InnerContainerIterator>
    const typename InnerContainerIterator::reference
    T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::operator*(void)const
    {
      return *this->m_c_it;
    }

    template <class OuterContainerIterator, class InnerContainerIterator>
    typename T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::Self&
    T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::operator++(void)
    {
      this->m_c_it++;
      if(this->m_c_it == (*this->m_it).end())
	{
	  this->m_it++;
	  while(this->m_it->begin() == this->m_it->end() && this->m_it != this->m_it_end)
	    this->m_it++;

	  if(this->m_it != this->m_it_end)
	    this->m_c_it = (*this->m_it).begin();
	}
      return *this;
    }

    template <class OuterContainerIterator, class InnerContainerIterator>
    typename T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::Self
    T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::operator++(int)
    {
      Self tmp(*this);
      Self::operator++(); 
      return tmp;
    }

    template <class OuterContainerIterator, class InnerContainerIterator>
    bool
    T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::
    operator!=(const Self& it)const
    {
      return !(*this == it);
    }

    template <class OuterContainerIterator, class InnerContainerIterator>
    bool
    T_Container_of_containers_iterator_base<OuterContainerIterator, InnerContainerIterator>::
    operator==(const Self& it)const
    {
      return (this->m_it == it.m_it && this->m_c_it == it.m_c_it) ||
	(this->m_it == this->m_it_end && it.m_it == it.m_it_end);
    }

  }//end namespace CADS

}//end namespace SBL

#endif
