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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//         

#ifndef _SBL_IO_CLUSTERING_LOADER_HPP_
#define _SBL_IO_CLUSTERING_LOADER_HPP_


/**
   \file Clustering_loader.hpp

   \brief A loader for clusterings. Loads a pair of clusterings for computing a comparison.

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

*/


#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#define _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#include <boost/graph/graph_traits.hpp>
#endif

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

// #include <iostream>     // std::cin, std::cout

#include <string>     // std::cin, std::cout
#include <fstream>      // std::ifstream

namespace SBL
{
  namespace IO
  {

    template <class Clustering>
    class T_Clustering_loader;

    template <class Clustering>
    class T_Clustering_loader : public SBL::IO::Loader_base
    {

    public:
  
      typedef T_Clustering_loader<Clustering>                 Self;

      typedef SBL::IO::Loader_base                            Base;

      typedef typename Clustering::value_type                 Cluster;
      //! \name Attributes
      //! @{

    private:

      // The loaded clusterings will be stored here
      std::vector<Clustering>               m_clusterings;

      static std::vector<std::string >      s_filenames;

    public:

      T_Clustering_loader(void);

      T_Clustering_loader(const Self& other);
  
      //! @}
      //! \name Mandatory Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::IO::Loader_base::add_options
      inline boost::program_options::options_description add_options(void) override;
  
      //! \copydoc SBL::IO::Loader_base::load
      inline bool load(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::IO::Loader_base::check_options
      inline bool check_options(std::string& message) const override;
  
      //! \copydoc SBL::IO::Loader_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;
  
      //! \copydoc SBL::IO::Loader_base::get_name
      inline std::string get_name(void) const override;

      inline Clustering& get_clustering(unsigned index) {return this->m_clusterings[index]; };
  
      inline bool build();

      inline bool read_one_clustering_per_file();

      inline void read_clustering_from_file(std::string filename, Clustering& c);

      inline bool read_two_clusterings_one_file();
  
      //! Print high level statistics on the loaded files.
      inline void statistics(std::ostream& out);

    };
    // end T_Clustering_loader


    template <class Clustering>
    std::vector<std::string> T_Clustering_loader<Clustering>::s_filenames;

    template <class Clustering>
    T_Clustering_loader<Clustering>::
    T_Clustering_loader(void)
      : Base()
    {
    };

    template <class Clustering>
    T_Clustering_loader<Clustering>::
    T_Clustering_loader(const Self& other)
      : Base(other)
    {
    };

    template <class Clustering>
    boost::program_options::options_description
    T_Clustering_loader<Clustering>::
    add_options(void)
    {
      boost::program_options::options_description options("Clustering loader");
      options.add_options()
        ("filenames,f",
         boost::program_options::value<std::vector<std::string> >(&this->s_filenames),
         "Clustering file name.")
        ;

      return options;
    };

    template <class Clustering>
    std::string
    T_Clustering_loader<Clustering>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(typename std::vector<std::string>::iterator it = this->s_filenames.begin();
          it != this->s_filenames.end();
          it++)
        prefix_oss << "_f_" << *it;
      return prefix_oss.str();
    }

    template <class Clustering>
    std::string
    T_Clustering_loader<Clustering>::
    get_name(void)const
    {
      return "T_Clustering_loader";
    };

    template <class Clustering>
    bool
    T_Clustering_loader<Clustering>::
    check_options(std::string& message)const
    {

      if(Self::s_filenames.empty())
        {
          message = "You must specify a file containing the clusterings...";
          return false;
        }
      return true;
    };

    template <class Clustering>
    bool
    T_Clustering_loader<Clustering>::
    load(unsigned verbose, std::ostream &out)
    {
      std::string message;
      if(!this->check_options(message))
        {
          std::cerr << message << std::endl;
          return false;
        };

      bool ok = this->build();
      if(!ok)
        {
          std::cerr << "Problem while parsing input file..." << std::endl;
          return false;
        };

      if(verbose)
        this->statistics(out);
      return true;
  
    };

    template <class Clustering>
    bool
    T_Clustering_loader<Clustering>::
    build()
    {
      assert(s_filenames.size() > 0 && s_filenames.size() < 3);
      if(s_filenames.size() == 1)
        return this->read_two_clusterings_one_file();
      return this->read_one_clustering_per_file();
    };


    template <class Clustering>
    bool
    T_Clustering_loader<Clustering>::
    read_one_clustering_per_file()
    {
      assert(this->s_filenames.size() == 2);
      Clustering c1;
      this->read_clustering_from_file(s_filenames[0], c1);
      Clustering c2;
      this->read_clustering_from_file(s_filenames[1], c2);

      this->m_clusterings.push_back(c1);
      this->m_clusterings.push_back(c2);

      return true;
    };

    template <class Clustering>
    void
    T_Clustering_loader<Clustering>::
    read_clustering_from_file(std::string filename, Clustering& c)
    {
      std::ifstream input_file;
      std::string line;
      std::vector<unsigned> cluster_indices;
  
      input_file.open(filename.c_str());
  
  
      while(std::getline(input_file, line))
        {
          std::stringstream ss(line);
          unsigned index;
          ss >> index;
          cluster_indices.push_back(index);
        }

      unsigned num_clusters = *std::max_element(cluster_indices.begin(), cluster_indices.end());
      unsigned element_number = 1;

      c.assign(num_clusters + 1, Cluster());
      for(typename std::vector<unsigned>::iterator it = cluster_indices.begin();
          it != cluster_indices.end();
          it++)
        {
          c[*it].push_back(element_number);
          element_number++;
        }
    
    };


    template <class Clustering>
    bool
    T_Clustering_loader<Clustering>::
    read_two_clusterings_one_file()
    {
      std::ifstream input_file;
      std::string line;

      input_file.open(s_filenames[0].c_str());
  
      // First cluster
      std::getline(input_file, line);
      unsigned num_clusters = std::atoi(line.c_str());

      Clustering c1;
      for(unsigned i = 0; i < num_clusters; i++)
        {
          std::getline(input_file, line);
          std::stringstream ss(line);
          unsigned num_elements;
          Cluster c;	  

          ss >> num_elements;
          assert(num_elements > 0);
          for(unsigned j = 0; j < num_elements; j++)
            {
              unsigned element;
              ss >> element;
              c.push_back(element);
            };
          c1.push_back(c);
        }

      // Second cluster
      std::getline(input_file, line);
      num_clusters = std::atoi(line.c_str());

      Clustering c2;
      for(unsigned i = 0; i < num_clusters; i++)
        {
          std::getline(input_file, line);
          std::stringstream ss(line);
          unsigned num_elements;
          Cluster c;	  

          ss >> num_elements;
          for(unsigned j = 0; j < num_elements; j++)
            {
              unsigned element;
              ss >> element;
              c.push_back(element);
            };
          c2.push_back(c);
        }
      this->m_clusterings.push_back(c1);
      this->m_clusterings.push_back(c2);
      
      return true;
    };

    template <class Clustering>
    void
    T_Clustering_loader<Clustering>::
    statistics(std::ostream& out)
    {
    };

  }//end namespace IO
}//end namespace SBL
#endif
