#This modules tries to find ABSSoftSuite
# Once done this will define
#
#  ABSSS_FOUND - Set to true when ABSSoftSuite is found.
#  ABSSS_USE_FILE - CMake file to use ABSSoftSuite.
#

# Is it already configured?
  
if ( EXISTS "$ENV{ABSSS_DIR}/ABSSSConfig.cmake" )
  include( "$ENV{ABSSS_DIR}/ABSSSConfig.cmake" )
  message(STATUS "Found ABSSS: $ENV{ABSSS_DIR}")

else()

  message(STATUS "ABSSS Not Found: $ENV{ABSSS_DIR}") 
  set( ABSSS_FOUND FALSE )

endif()
