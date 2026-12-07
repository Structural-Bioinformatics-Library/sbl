message(STATUS "Looking for SeqAn library...")

# Forcing to use the local version of SeqAn, stored in Third_party_libraries/seqan1.4.2
# The following defines the local include for Seqan ... since we keep using 1.4.2 for now
set(SeqAn_INCLUDE_DIR "${CMAKE_SOURCE_DIR}/Third_party_libraries/seqan1.4.2/include" CACHE PATH "Path to SeqAn include directory")

if(SeqAn_INCLUDE_DIR AND EXISTS "${SeqAn_INCLUDE_DIR}")
#  message(STATUS "seqAn found at ${SeqAn_INCLUDE_DIR}")
#  include_directories(${SeqAn_INCLUDE_DIR})
    set(SeqAn_FOUND TRUE)
    include_directories(SYSTEM "${SeqAn_INCLUDE_DIR}")
    message(STATUS "SeqAn library found: ${SeqAn_INCLUDE_DIR}")
else()
  if (SeqAn_DIR)
    set(SeqAn_FOUND TRUE)
    include_directories(SYSTEM "${SeqAn_DIR}")
    message(STATUS "SeqAn library found: ${SeqAn_DIR}")
  else()
    find_path(SeqAn_INCLUDE_DIR
              NAMES seqan
              HINTS ENV SeqAn_INC_DIR
                    ENV SeqAn_DIR
              PATH_SUFFIXES include
              DOC "The directory containing the SeqAn header files"
            )

    if ( SeqAn_INCLUDE_DIR)
      set(SeqAn_FOUND TRUE)
      include_directories(SYSTEM "${SeqAn_INCLUDE_DIR}")
      message(STATUS "SeqAn library found: ${SeqAn_INCLUDE_DIR}")
    endif()
  endif() # find_path

endif()

