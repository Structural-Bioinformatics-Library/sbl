if(Marmote_INCLUDE_DIR)
  set(Marmote_in_cache TRUE)
else()
  set(Marmote_in_cache FALSE)
endif()
if(NOT Marmote_LIBRARIES)
  set(Marmote_in_cache FALSE)
endif()

# Is it already configured?
if (Marmote_in_cache)
<<<<<<< HEAD
  set(Marmote_FOUND TRUE)
  get_filename_component(Marmote_LIBRARIES_DIR ${Marmote_LIBRARIES} PATH CACHE )


else()
  # Goal : set the variable Marmote_INCLUDE_DIR, by finding marmote_constants.h, using the listed HINTS
=======

  set(Marmote_FOUND TRUE)
  get_filename_component(Marmote_LIBRARIES_DIR ${Marmote_LIBRARIES} PATH CACHE )

else()
  # Goal : set the variable Marmote_INCLUDE_DIR
>>>>>>> origin/develop
  find_path(Marmote_INCLUDE_DIR
            NAMES marmote_constants.h
            HINTS ENV Marmote_INC_DIR
                  ENV Marmote_DIR
            PATH_SUFFIXES include
  	        DOC "The directory containing the Marmote header files"
           )

<<<<<<< HEAD
  # Goal: set the variable Marmote_LIBRARIES using NAMES, and the HINTS
  # NB: varible used in SBL_UseMarmote.cmake
=======
  # Goal: set the variable Marmote_LIBRARIES ... used in SBL_UseMarmote.cmake
>>>>>>> origin/develop
  find_library(Marmote_LIBRARIES

    # NB: I (xfc) am not including distribution.a since no lib prefix
    NAMES   libMarmoteCore.a libpsi.a  libXborne.a
    HINTS ENV Marmote_LIB_DIR
          ENV Marmote_DIR
    PATH_SUFFIXES lib
    DOC "Path to the Marmote library"
    )

  message("Value of Marmote_LIBRARIES" ${Marmote_LIBRARIES} )
  message("Value of Marmote_INCLUDE_DIR" ${Marmote_INCLUDE_DIR})
  if ( Marmote_LIBRARIES )
#if (Marmote_INCLUDE_DIR)
    set(Marmote_FOUND TRUE)
    get_filename_component(Marmote_LIBRARIES_DIR ${Marmote_LIBRARIES} PATH CACHE )
     message("Value of Marmote_LIBRARIES_DIR" ${Marmote_LIBRARIES_DIR} )
  endif()


endif()

