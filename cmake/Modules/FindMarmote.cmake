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

  set(Marmote_FOUND TRUE)
  get_filename_component(Marmote_LIBRARIES_DIR ${Marmote_LIBRARIES} PATH CACHE )

else()
  find_path(Marmote_INCLUDE_DIR
            NAMES marmote_constants.h
            HINTS ENV Marmote_INC_DIR
                  ENV Marmote_DIR
            PATH_SUFFIXES include
  	        DOC "The directory containing the Marmote header files"
           )

  find_library(Marmote_LIBRARIES
    NAMES distribution.a   libMarmoteCore.a libpsi.a         libXborne.a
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

