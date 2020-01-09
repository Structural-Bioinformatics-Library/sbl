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
//                 Augustin Chevallier
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//
#ifndef _SBL_CSB_MATRIX_HPP_
#define _SBL_CSB_MATRIX_HPP_


/**
   \file Matrix.hpp
   \brief Representation of a matrix, dense or sparse
   \author Frederic Cazals and Augustin Chevallier and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

  <b>Dependency level</b>: 0\n

   <b>Dependency list</b> : None\n

   <b>External Dependency list</b> :

*/

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

namespace SBL
{
  namespace CSB
  {

    //List of classes
    template <class NT> class T_Matrix;
    template <class NT> class T_Matrix_sparse;
    template <class NT> class T_Matrix_sym;
    template <class NT> class T_Matrix_sym_sparse;

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Matrix,
       
        Dense representation of a matrix,

       \details Dense representation of a matrix.

       \tparam NT Number type representation.
       }
    */
    template<class NT>
    class T_Matrix{

    public:

      //! Matrix type itself
      typedef T_Matrix<NT> Self;
      
      //! \name Attributes
      //! @{

    private:

      //! Vector representing the full matrix
      std::vector<NT> m_data;

      //! Number of rows in the matrix
      std::size_t     m_num_row;

      //! Number of cols in the matrix
      std::size_t     m_num_col;

      //! @}
      //! \name Constructors
      //! @{
      
    public:

      //! Default initializtion of an empty matrix
      T_Matrix(void);

      //! Initialization of a nXn matrix filled of 0.
      T_Matrix(std::size_t n);

      //! Initialization of a nXm matrix filled with the input value.
      T_Matrix(std::size_t n, std::size_t m, const NT& val = 0);

      //! @}
      //! \name Accessors / Modifiers
      //! @{

    public:

      //! Reference to the case (i,j) of the matrix
      NT& at(std::size_t i,std::size_t j);

      //! Const reference to the case (i,j) of the matrix
      const NT& at(std::size_t i,std::size_t j)const;

      //! Reinitialize the matrix with the input number of rows and cols, filled with the input value.
      void init(std::size_t rows,std::size_t cols, const NT& val = 0);

      //! Reinitialize the matrix as a square matrix filled of 0
      void init(std::size_t n);

      //! Check if the matrix is empty
      bool empty(void)const;

      //! Get the number of rows
      std::size_t get_num_row(void)const;

      //! Get the number of cols
      std::size_t get_num_col(void)const;

      //! @}
      //! \name I/O
      //! @{

    public:

      friend std::ostream& operator<<(std::ostream& out, const Self& M)
      {
	out << M.get_num_row() << " " << M.get_num_col();
	for(std::size_t row = 0; row < M.get_num_row(); row++){
	  out << std::endl << M.at(row, 0);
	  for(std::size_t col = 1; col < M.get_num_col(); col++)
	    out << " " << M.at(row, col);
	}

	return out;
      }

      friend std::istream& operator>>(std::istream& in, Self& M)
      {
	std::size_t rows, cols;
	in >> rows >> cols;
	M.init(rows, cols);
	for(std::size_t row = 0; row < M.get_num_row(); row++)
	  for(std::size_t col = 0; col < M.get_num_col(); col++)
	    in >> M.at(row, col);

	return in;
      }
      
      //! @}
      
    };//end class T_Matrix
    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Matrix_sparse,
       
        Sparse representation of a matrix,

       \details Representation of a matrix.

       \tparam NT Number type representation.
       }
    */
    template<class NT>
    class T_Matrix_sparse{

    public:

      //! Matrix type itself
      typedef T_Matrix_sparse<NT> Self;
      
      //! \name Attributes
      //! @{

    private:

      //! Hash map representing the sparse matrix
      std::unordered_map<std::size_t, NT> m_data;

      //! Number of rows in the matrix
      std::size_t     m_num_row;

      //! Number of cols in the matrix
      std::size_t     m_num_col;

      //! @}
      //! \name Constructors
      //! @{
      
    public:

      //! Default initializtion of an empty matrix
      T_Matrix_sparse(void);

      //! Initialization of a nXn matrix filled with 0.
      T_Matrix_sparse(std::size_t n);

      //! Initialization of a nXm matrix filled with 0.
      T_Matrix_sparse(std::size_t n, std::size_t m);

      //! @}
      //! \name Accessors / Modifiers
      //! @{

    public:

      //! Reference to the case (i,j) of the matrix
      NT& at(std::size_t i,std::size_t j);

      //! Const reference to the case (i,j) of the matrix
      const NT& at(std::size_t i,std::size_t j)const;

      //! Reinitialize the matrix with the input number of rows and cols, filled with 0.
      void init(std::size_t rows,std::size_t cols);

      //! Reinitialize the matrix as a square matrix fill of 0
      void init(std::size_t n);

      //! Check if the matrix is empty
      bool empty(void)const;

      //! Get the number of rows
      std::size_t get_num_row(void)const;

      //! Get the number of cols
      std::size_t get_num_col(void)const;
      
      //! @}
      //! \name I/O
      //! @{

    public:

      friend std::ostream& operator<<(std::ostream& out, const Self& M)
      {
	out << M.get_num_row() << " " << M.get_num_col();
	for(std::size_t row = 0; row < M.get_num_row(); row++){
	  out << std::endl << M.at(row, 0);
	  for(std::size_t col = 1; col < M.get_num_col(); col++)
	    out << " " << M.at(row, col);
	}

	return out;
      }

      friend std::istream& operator>>(std::istream& in, Self& M)
      {
	std::size_t rows, cols;
	in >> rows >> cols;
	M.init(rows, cols);
	for(std::size_t row = 0; row < M.get_num_row(); row++)
	  for(std::size_t col = 0; col < M.get_num_col(); col++){
	    NT val;
	    in >> val;
	    if(val != 0)
	      M.at(row, col) = val;
	  }

	return in;
      }
      
      //! @}
      
    };//end class T_Matrix_sparse

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Matrix_sym,
       
        Dense representation of a matrix,

       \details Dense representation of a matrix.

       \tparam NT Number type representation.
       }
    */
    template<class NT>
    class T_Matrix_sym{

    public:

      //! Matrix type itself
      typedef T_Matrix_sym<NT> Self;
      
      //! \name Attributes
      //! @{

    private:

      //! Vector representing the full matrix
      std::vector<NT> m_data;

      //! Number of rows in the square matrix
      std::size_t     m_num_row;

      //! @}
      //! \name Constructors
      //! @{
      
    public:

      //! Default initializtion of an empty matrix
      T_Matrix_sym(void);

      //! Initialization of a square matrix
      T_Matrix_sym(std::size_t n);

      //! @}
      //! \name Accessors / Modifiers
      //! @{

    public:

      //! Reference to the case (i,j) of the matrix
      NT& at(std::size_t i,std::size_t j);

      //! Const reference to the case (i,j) of the matrix
      const NT& at(std::size_t i,std::size_t j)const;

      //! Reinitialize the square matrix fill with 0
      void init(std::size_t n);

      //! Check if the matrix is empty
      bool empty(void)const;

      //! Get the number of rows
      std::size_t get_num_row(void)const;

      //! Get the number of cols
      std::size_t get_num_col(void)const;
      
      //! @}
      //! \name I/O
      //! @{

    public:

      friend std::ostream& operator<<(std::ostream& out, const Self& M)
      {
	out << M.get_num_row() << " " << M.get_num_col();
	for(std::size_t row = 0; row < M.get_num_row(); row++){
	  out << std::endl << M.at(row, 0);
	  for(std::size_t col = 1; col < M.get_num_col(); col++)
	    out << " " << M.at(row, col);
	}

	return out;
      }

      friend std::istream& operator>>(std::istream& in, Self& M)
      {
	std::size_t rows, cols;
	in >> rows >> cols;
	M.init(rows);
	for(std::size_t row = 0; row < M.get_num_row(); row++)
	  for(std::size_t col = 0; col < M.get_num_col(); col++)
	    in >> M.at(row, col);

	return in;
      }
      
      //! @}
            
    };//end class T_Matrix_sym
    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Matrix_sym_sparse,
       
        Sparse representation of a matrix,

       \details Representation of a matrix.

       \tparam NT Number type representation.
       }
    */
    template<class NT>
    class T_Matrix_sym_sparse{

    public:

      //! Matrix type itself
      typedef T_Matrix_sym_sparse<NT> Self;
      
      //! \name Attributes
      //! @{

    private:

      //! Hash map representing the sparse matrix
      std::unordered_map<std::size_t, NT> m_data;

      //! Number of rows in the matrix
      std::size_t     m_num_row;

      //! @}
      //! \name Constructors
      //! @{
      
    public:

      //! Default initializtion of an empty matrix
      T_Matrix_sym_sparse(void);

      //! Initialization of a nXm matrix filled with 0.
      T_Matrix_sym_sparse(std::size_t n);

      //! @}
      //! \name Accessors / Modifiers
      //! @{

    public:

      //! Reference to the case (i,j) of the matrix
      NT& at(std::size_t i,std::size_t j);

      //! Const reference to the case (i,j) of the matrix
      const NT& at(std::size_t i,std::size_t j)const;

      //! Reinitialize the square matrix filled with 0.
      void init(std::size_t n);

      //! Check if the matrix is empty
      bool empty(void)const;

      //! Get the number of rows
      std::size_t get_num_row(void)const;

      //! Get the number of cols
      std::size_t get_num_col(void)const;
      
      //! @}
      //! \name I/O
      //! @{

    public:

      friend std::ostream& operator<<(std::ostream& out, const Self& M)
      {
	out << M.get_num_row() << " " << M.get_num_col();
	for(std::size_t row = 0; row < M.get_num_row(); row++){
	  out << std::endl << M.at(row, 0);
	  for(std::size_t col = 1; col < M.get_num_col(); col++)
	    out << " " << M.at(row, col);
	}

	return out;
      }

      friend std::istream& operator>>(std::istream& in, Self& M)
      {
	std::size_t rows, cols;
	in >> rows >> cols;
	M.init(rows);
	for(std::size_t row = 0; row < M.get_num_row(); row++)
	  for(std::size_t col = 0; col < M.get_num_col(); col++){
	    NT val;
	    in >> val;
	    if(val != 0)
	      M.at(row, col) = val;
	  }

	return in;
      }
      
      //! @}
            
    };//end class T_Matrix_sym_sparse
    
    template<class NT>
    T_Matrix<NT>::T_Matrix(void) : m_data(), m_num_row(0), m_num_col(0) {}
    
    template<class NT>
    T_Matrix<NT>::T_Matrix(std::size_t n, std::size_t m, const NT& val) : m_data(n*m,val), m_num_row(n), m_num_col(m) {}
    
    template<class NT>
    T_Matrix<NT>::T_Matrix(std::size_t n) : m_data(n*n,0), m_num_row(n), m_num_col(n) {}
    
    template<class NT>
    const NT&
    T_Matrix<NT>::at(std::size_t i, std::size_t j)const
    {
      assert(i < this->m_num_row);
      assert(j < this->m_num_col);
      return this->m_data[i + j*this->m_num_row];
    }
    
    template<class NT>
    NT&
    T_Matrix<NT>::at(std::size_t i, std::size_t j)
    {
      assert(i < this->m_num_row);
      assert(j < this->m_num_col);
      return this->m_data[i + j*this->m_num_row];
    }
    
    template<class NT>
    void
    T_Matrix<NT>::init(std::size_t rows, std::size_t cols, const NT& val)
    {
      this->m_num_row = rows;
      this->m_num_col = cols;
      this->m_data.resize(rows*cols,val);
      this->m_data.reserve(rows*cols);
    }
    
    template<class NT>
    void
    T_Matrix<NT>::init(std::size_t n)
    {
      this->init(n, n, 0);
    }
    
    template<class NT>
    bool
    T_Matrix<NT>::empty(void)const
    {
      return this->m_data.empty();
    }
    
    template<class NT>
    std::size_t
    T_Matrix<NT>::get_num_row(void)const
    {
      return this->m_num_row;
    }
    
    template<class NT>
    std::size_t
    T_Matrix<NT>::get_num_col(void)const
    {
      return this->m_num_col;
    }
    
    template<class NT>
    T_Matrix_sparse<NT>::T_Matrix_sparse(void) : m_data(), m_num_row(0), m_num_col(0) {}
    
    template<class NT>
    T_Matrix_sparse<NT>::T_Matrix_sparse(std::size_t n, std::size_t m) : m_data(), m_num_row(n), m_num_col(m) {}
    
    template<class NT>
    T_Matrix_sparse<NT>::T_Matrix_sparse(std::size_t n) : m_data(), m_num_row(n), m_num_col(n) {}
    
    template<class NT>
    const NT&
    T_Matrix_sparse<NT>::at(std::size_t i, std::size_t j)const
    {
      assert(i < this->m_num_row);
      assert(j < this->m_num_col);
      std::size_t index = i + j*this->m_num_row;
      typename std::unordered_map<std::size_t, NT>::const_iterator find = this->m_data.find(index);
      if(find != this->m_data.end())
	return find->second;
      else
	return 0;
    }
    
    template<class NT>
    NT&
    T_Matrix_sparse<NT>::at(std::size_t i, std::size_t j)
    {
      assert(i < this->m_num_row);
      assert(j < this->m_num_col);
      std::size_t index = i + j*this->m_num_row;
      typename std::unordered_map<std::size_t, NT>::iterator find = this->m_data.find(index);
      if(find == this->m_data.end())
	find = this->m_data.insert(std::make_pair(index, 0)).first;
      
      return find->second;
    }
    
    template<class NT>
    void
    T_Matrix_sparse<NT>::init(std::size_t rows, std::size_t cols)
    {
      this->m_num_row = rows;
      this->m_num_col = cols;
      this->m_data.clear();
    }
    
    template<class NT>
    void
    T_Matrix_sparse<NT>::init(std::size_t n)
    {
      this->init(n, n);
    }
    
    template<class NT>
    bool
    T_Matrix_sparse<NT>::empty(void)const
    {
      return this->m_data.empty();
    }
    
    template<class NT>
    std::size_t
    T_Matrix_sparse<NT>::get_num_row(void)const
    {
      return this->m_num_row;
    }
    
    template<class NT>
    std::size_t
    T_Matrix_sparse<NT>::get_num_col(void)const
    {
      return this->m_num_col;
    }
    
    template<class NT>
    T_Matrix_sym<NT>::T_Matrix_sym(void) : m_data(), m_num_row(0) {}
    
    template<class NT>
    T_Matrix_sym<NT>::T_Matrix_sym(std::size_t n) : m_data(n*(n+1)/2, 0), m_num_row(n) {}
    
    template<class NT>
    const NT&
    T_Matrix_sym<NT>::at(std::size_t i, std::size_t j)const
    {
      assert(i < this->m_num_row);
      assert(j < this->m_num_row);
      if(j > i)
	std::swap(i, j);
      return this->m_data[i + j*this->m_num_row];
    }
    
    template<class NT>
    NT&
    T_Matrix_sym<NT>::at(std::size_t i, std::size_t j)
    {
      assert(i < this->m_num_row);
      assert(j < this->m_num_row);
      if(j > i)
	std::swap(i, j);
      return this->m_data[i + j*this->m_num_row];
    }
    
    template<class NT>
    void
    T_Matrix_sym<NT>::init(std::size_t n)
    {
      this->m_num_row = n;
      this->m_data.resize(n*(n+1)/2, 0);
      this->m_data.reserve(n*(n+1)/2);
    }
    
    template<class NT>
    bool
    T_Matrix_sym<NT>::empty(void)const
    {
      return this->m_data.empty();
    }
    
    template<class NT>
    std::size_t
    T_Matrix_sym<NT>::get_num_row(void)const
    {
      return this->m_num_row;
    }
    
    template<class NT>
    std::size_t
    T_Matrix_sym<NT>::get_num_col(void)const
    {
      return this->m_num_row;
    }
    
    template<class NT>
    T_Matrix_sym_sparse<NT>::T_Matrix_sym_sparse(void) : m_data(), m_num_row(0) {}
    
    template<class NT>
    T_Matrix_sym_sparse<NT>::T_Matrix_sym_sparse(std::size_t n) : m_data(), m_num_row(n) {}
    
    template<class NT>
    const NT&
    T_Matrix_sym_sparse<NT>::at(std::size_t i, std::size_t j)const
    {
      assert(i < this->m_num_row);
      assert(j < this->m_num_row);
      if(j > i)
	std::swap(i, j);
      std::size_t index = i + j*this->m_num_row;
      typename std::unordered_map<std::size_t, NT>::const_iterator find = this->m_data.find(index);
      if(find != this->m_data.end())
	return find->second;
      else
	return 0;
    }
    
    template<class NT>
    NT&
    T_Matrix_sym_sparse<NT>::at(std::size_t i, std::size_t j)
    {
      assert(i < this->m_num_row);
      assert(j < this->m_num_row);
      if(j > i)
	std::swap(i, j);
      std::size_t index = i + j*this->m_num_row;
      typename std::unordered_map<std::size_t, NT>::iterator find = this->m_data.find(index);
      if(find == this->m_data.end())
	find = this->m_data.insert(std::make_pair(index, 0)).first;
      
      return find->second;
    }
    
    template<class NT>
    void
    T_Matrix_sym_sparse<NT>::init(std::size_t n)
    {
      this->m_num_row = n;
      this->m_data.clear();
    }
    
    template<class NT>
    bool
    T_Matrix_sym_sparse<NT>::empty(void)const
    {
      return this->m_data.empty();
    }
    
    template<class NT>
    std::size_t
    T_Matrix_sym_sparse<NT>::get_num_row(void)const
    {
      return this->m_num_row;
    }
    
    template<class NT>
    std::size_t
    T_Matrix_sym_sparse<NT>::get_num_col(void)const
    {
      return this->m_num_row;
    }

  }//end namespace CSB

}//end namespace SBL

#endif
