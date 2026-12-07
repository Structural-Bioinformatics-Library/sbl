#ifndef _SBL_IO_CHAIN_SELECTION_HPP_
#define _SBL_IO_CHAIN_SELECTION_HPP_

#include <string>

namespace SBL
{
  namespace IO
  {
    /**
     * \brief Selection object representing a chain selection for molecular viewers
     * 
     * \details This class encapsulates chain selection information that can be
     * processed by different molecular viewers (VMD, PyMOL, etc.) using their
     * native selection syntax while maintaining a viewer-agnostic interface.
     */
    class Chain_selection
    {
    public:
      typedef Chain_selection Self;
      
      //! \name Constructors
      //! @{
      
      //! Constructor with chain identifier
      inline Chain_selection(const std::string& chain_id)
        : m_chain_id(chain_id)
      {
      }
      
      //! @}
      //! \name Accessors
      //! @{
      
      //! Returns the chain identifier
      inline const std::string& get_chain_id() const
      {
        return m_chain_id;
      }
      
      //! @}
      
    private:
      //! Chain identifier (e.g., "A", "B", "C")
      std::string m_chain_id;
    };
    
  } // namespace IO
} // namespace SBL

#endif