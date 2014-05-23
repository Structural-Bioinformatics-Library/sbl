#ifndef _SBL_MODULES_FILE_LOADER_MODULE_HPP_
#define _SBL_MODULES_FILE_LOADER_MODULE_HPP_

/** \file File_loader_module.hpp
   \brief Application's module for loading input files.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_MODULES_APPLICATION_MODULE_BASE_HPP_
#include <SBL/Modules/Application_module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class FileLoaderTraits>
    class T_File_loader_module;

    /**
       \addPackageComponent{FileLoader, T_File_loader_module,
       Application's module for loading input files.,

       \tparam FileLoaderTraits Traits class defining types for loading a file.
       }
    */
    template <class FileLoaderTraits>
    class T_File_loader_module : public SBL::Modules::Application_module_base
    {

      //Types

    public:
  
      typedef T_File_loader_module<FileLoaderTraits>              Self;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      typedef typename FileLoaderTraits::File_loader                     File_loader;

      typedef typename FileLoaderTraits::Input_data_builder              Input_data_builder;

      typedef typename Input_data_builder::result_type                   Input_data;

      //! \name Attributes
      //! @{

    private:

      //! The file loader it self.
      File_loader                                 m_file_loader;

      //! Input data to build from input files.
      Input_data                                  m_input_data;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default Constructor
      inline T_File_loader_module(void);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the file loader.
      inline const File_loader& get_file_loader(void)const;

      //! Access to the file loader.
      inline File_loader& get_file_loader(void);

      //! Const access to the input data.
      inline const Input_data& get_input_data(void)const;

      //! Access to the input data.
      inline Input_data& get_input_data(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Const access to the options' description of the module.
      inline const boost::program_options::options_description& get_options(void)const;

      //! Access to the options' description of the module.
      inline boost::program_options::options_description& get_options(void);

      inline std::string get_output_prefix(void)const;

      //! Check that the input options' values are coherent.
      inline bool check_options(std::string& message)const;

      //! Report high-level statistics on the module.
      inline void statistics(std::ostream& out);

      //! Report the output of the module in an output file.
      inline void report(std::ostream& out);

      //! Load the files and construct the input data.
      inline void run(void);

      //! Load the files and construct the input data.
      template <class InputIterator>
      inline void run(InputIterator begin, InputIterator end);

      //! @}
      
    };//end class T_File_loader_module

    //Implementation

    template <class FileLoaderTraits>
    T_File_loader_module<FileLoaderTraits>::
    T_File_loader_module(void)
      : m_file_loader()
    {

    }

    template <class FileLoaderTraits>
    const typename T_File_loader_module<FileLoaderTraits>::File_loader&
    T_File_loader_module<FileLoaderTraits>::
    get_file_loader(void)const
    {
      return this->m_file_loader;
    }

    template <class FileLoaderTraits>
    typename T_File_loader_module<FileLoaderTraits>::File_loader&
    T_File_loader_module<FileLoaderTraits>::
    get_file_loader(void)
    {
      return this->m_file_loader;
    }

    template <class FileLoaderTraits>
    const typename T_File_loader_module<FileLoaderTraits>::Input_data&
    T_File_loader_module<FileLoaderTraits>::
    get_input_data(void)const
    {
      return this->m_input_data;
    }

    template <class FileLoaderTraits>
    typename T_File_loader_module<FileLoaderTraits>::Input_data&
    T_File_loader_module<FileLoaderTraits>::
    get_input_data(void)
    {
      return this->m_input_data;
    }

    template <class FileLoaderTraits>
    const boost::program_options::options_description&
    T_File_loader_module<FileLoaderTraits>::
    get_options(void)const
    {
      return this->m_file_loader.get_options_description();
    }

    template <class FileLoaderTraits>
    boost::program_options::options_description&
    T_File_loader_module<FileLoaderTraits>::
    get_options(void)
    {
      return this->m_file_loader.get_options_description();
    }

    template <class FileLoaderTraits>
    std::string
    T_File_loader_module<FileLoaderTraits>::
    get_output_prefix(void)const
    {
      return this->m_file_loader.get_output_prefix();
    }

    template <class FileLoaderTraits>
    bool
    T_File_loader_module<FileLoaderTraits>::
    check_options(std::string& message)const
    {
      return this->m_file_loader.is_valid_options(message);
    }

    template <class FileLoaderTraits>
    void
    T_File_loader_module<FileLoaderTraits>::
    statistics(std::ostream& out)
    {
      this->m_file_loader.statistics(out);
    }

    template <class FileLoaderTraits>
    void
    T_File_loader_module<FileLoaderTraits>::
    report(std::ostream& out)
    {
    }

    template <class FileLoaderTraits>
    void
    T_File_loader_module<FileLoaderTraits>::
    run(void)
    {
      this->m_file_loader.build();
      Input_data_builder()(this->m_file_loader, this->m_input_data);
    }

    template <class FileLoaderTraits>
    template <class InputIterator>
    void
    T_File_loader_module<FileLoaderTraits>::
    run(InputIterator begin, InputIterator end)
    {
      this->m_file_loader.build(begin, end);
      Input_data_builder()(this->m_file_loader, this->m_input_data);
    }

  }//end namespace Modules

}//end namespace SBL

#endif
