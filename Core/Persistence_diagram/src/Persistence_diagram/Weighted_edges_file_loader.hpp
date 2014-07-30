#ifndef _SBL_MODELS_WEIGHTED_EDGES_FILE_LOADER_HPP_
#define _SBL_MODELS_WEIGHTED_EDGES_FILE_LOADER_HPP_

/** \file Weighted_edges_file_loader.hpp
   \brief Loader for one or more txt files listing weighted_edges.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :\n

   \li boost/program_options
   
*/

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/Modules/Loader_base.hpp>
#endif

#ifndef _STL_ASSERT_
#define _STL_ASSERT_
#include <assert.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class IndexType, class FT> class T_Weighted_edges_file_loader;


    /**
       \addPackageComponent{FileLoader, T_Weighted_edges_file_loader,
       Loader for one or more txt files listing weighted_edges,

       \tparam FT  Representation of a weight.
       }
    */
    template <class IndexType, class FT>
    class T_Weighted_edges_file_loader : public SBL::Modules::Loader_base
    {

      //Types

    public:
  
      typedef T_Weighted_edges_file_loader<IndexType, FT>            Self;

      typedef SBL::Modules::Loader_base                   Base;

      typedef std::pair<IndexType, IndexType>             Edge;

      typedef std::pair<FT, Edge>                         Weighted_edge; 

      //! List of weighted_edges in a file.
      typedef std::vector<Weighted_edge>                  Weighted_edge_vector;

      //! \name Attributes
      //! @{

    private:

      //! File names listing the weighted_edges.
      std::vector<std::string>                    m_file_names;

      //! Containers for the weighted_edges, one per file.
      std::vector<Weighted_edge_vector>           m_weighted_edges;

      FT                                          m_remove_under;

      FT                                          m_remove_over;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Weighted_edges_file_loader(void);

      //! @}
      //! \name Options Descriptions
      //! @{
    
    public:

      //! Check that the parsed options are valid for this loader.
      inline bool check_options(std::string& message)const;

      //! @}
      //! \name Output Prefix
      //! @{
    
    public:

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      //! Access to all the containers of weighted_edges (const).
      inline const std::vector<Weighted_edge_vector>& get_all_data(void)const;

      //! Access to all the containers of weighted_edges.
      inline std::vector<Weighted_edge_vector>& get_all_data(void);

      //! Number of containers of weighted_edges.
      inline unsigned get_number_of_data(void)const;

      //! ith container of weighted_edges corresponding to the ith input file (const).
      inline const Weighted_edge_vector& get_data(unsigned i)const;

      //! ith container of weighted_edges corresponding to the ith input file.
      inline Weighted_edge_vector& get_data(unsigned i);

      //! Container of weighted_edges (use only if one input file was provided) (const).
      inline const Weighted_edge_vector& get_data(void)const;

      //! Container of weighted_edges (use only if one input file was provided).
      inline Weighted_edge_vector& get_data(void);

      //! Once the command line options were parsed, build the containers of weighted_edges from the input files.
      inline bool load(bool verbose = false, std::ostream& out = std::cout);

      //! Print high level statistics on the loaded weighted_edges.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Weighted_edges_file_loader

    //Implementation

    template <class IndexType, class FT>
    T_Weighted_edges_file_loader<IndexType, FT>::
    T_Weighted_edges_file_loader(void)
      : Base("Weighted edges loader"),
	m_remove_under(0),
	m_remove_over(0)
    {
      Base::get_options()->add_options()
	("weighted-edges-file",
	 boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	 "Input text file of weighted_edges ")
	("remove-under-weight",
	 boost::program_options::value<FT>(&this->m_remove_under), 
	 "Remove edges with weight under or equal to threshold (cannot be 0)")
	("remove-over-weight",
	 boost::program_options::value<FT>(&this->m_remove_over), 
	 "Remove edges with weight strictly over threshold (cannot be 0)");
    }

    template <class IndexType, class FT>
    const std::vector<typename T_Weighted_edges_file_loader<IndexType, FT>::Weighted_edge_vector>&
    T_Weighted_edges_file_loader<IndexType, FT>::
    get_all_data(void)const
    {
      return this->m_weighted_edges;
    }

    template <class IndexType, class FT>
    std::vector<typename T_Weighted_edges_file_loader<IndexType, FT>::Weighted_edge_vector>&
    T_Weighted_edges_file_loader<IndexType, FT>::
    get_all_data(void)
    {
      return this->m_weighted_edges;
    }

    template <class IndexType, class FT>
    unsigned
    T_Weighted_edges_file_loader<IndexType, FT>::
    get_number_of_data(void)const
    {
      return this->m_weighted_edges.size();
    }

    template <class IndexType, class FT>
    const typename T_Weighted_edges_file_loader<IndexType, FT>::Weighted_edge_vector&
    T_Weighted_edges_file_loader<IndexType, FT>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_weighted_edges[i];
    }

    template <class IndexType, class FT>
    typename T_Weighted_edges_file_loader<IndexType, FT>::Weighted_edge_vector&
    T_Weighted_edges_file_loader<IndexType, FT>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_weighted_edges[i];
    }

    template <class IndexType, class FT>
    const typename T_Weighted_edges_file_loader<IndexType, FT>::Weighted_edge_vector&
    T_Weighted_edges_file_loader<IndexType, FT>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_weighted_edges[0];
    }

    template <class IndexType, class FT>
    typename T_Weighted_edges_file_loader<IndexType, FT>::Weighted_edge_vector&
    T_Weighted_edges_file_loader<IndexType, FT>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_weighted_edges[0];
    }

    template <class IndexType, class FT>
    std::string
    T_Weighted_edges_file_loader<IndexType, FT>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned index = 0; index < this->m_file_names.size(); index++)
	{
	  int i = this->m_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  int j = this->m_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = this->m_file_names[index].size();
	  std::string sub_file_name = this->m_file_names[index].substr(i, j - i);
	  prefix_oss << "_f_" << sub_file_name << "_";
	}
  

      return prefix_oss.str();
    }

    template <class IndexType, class FT>
    bool
    T_Weighted_edges_file_loader<IndexType, FT>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << this->m_file_names[i] << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

      return true;
    }

    template <class IndexType, class FT>
    bool
    T_Weighted_edges_file_loader<IndexType, FT>::
    load(bool verbose, std::ostream& out)
    {
      this->m_weighted_edges.clear();
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  this->m_weighted_edges.push_back(Weighted_edge_vector());
	  std::ifstream in(this->m_file_names[i].c_str());
	  while(!in.eof())
	    {
	      IndexType id1, id2;
	      FT w;
	      try
		{
		  in >> id1 >> id2 >> w;
		  if(in.eof())
		    continue;

		  if(this->m_remove_under != 0 && w <= this->m_remove_under)
		    continue;

		  if(this->m_remove_over != 0 && w >= this->m_remove_over)
		    continue;

		  this->m_weighted_edges.back().push_back(Weighted_edge(w, Edge(id1, id2)));
		}
	      catch(std::exception e)
		{
		  std::cerr << "Error while parsing the file " << this->m_file_names[i] << std::endl;
		  return false;
		}
	    }
  
	  in.close();
	}

      if(verbose)
	this->statistics(out);

      return true;
    }

    template <class IndexType, class FT>
    void
    T_Weighted_edges_file_loader<IndexType, FT>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded data: " << this->m_weighted_edges.size() << std::endl;
      for(unsigned i = 0; i < this->m_weighted_edges.size(); i++)
	out << "-- Number of loaded weighted edges: " << this->m_weighted_edges[i].size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif
