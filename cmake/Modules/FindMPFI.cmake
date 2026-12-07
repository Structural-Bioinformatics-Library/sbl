if(MPFI_INCLUDE_DIR)
  set(MPFI_in_cache TRUE)
else()
  set(MPFI_in_cache FALSE)
endif()
if(NOT MPFI_LIBRARIES)
  set(MPFI_in_cache FALSE)
endif()
set(SBL_WITH_MPFI ON)

# Is it already configured?
if (MPFI_in_cache)

  set(MPFI_FOUND TRUE)
  get_filename_component(MPFI_LIBRARIES_DIR ${MPFI_LIBRARIES} PATH CACHE )

else()

  find_path(MPFI_INCLUDE_DIR
            NAMES mpfi.h
            HINTS ENV MPFI_INC_DIR
                  ENV MPFI_DIR
            PATH_SUFFIXES include
  	        DOC "The directory containing the MPFI header files"
           )

  find_library(MPFI_LIBRARIES NAMES mpfi libmpfi-4 libmpfi-1
               HINTS ENV MPFI_LIB_DIR
               ENV MPFI_DIR
	       PATH_SUFFIXES lib
	       DOC "Path to the MPFI library")

  if ( MPFI_LIBRARIES )
    set(MPFI_FOUND TRUE)
    get_filename_component(MPFI_LIBRARIES_DIR ${MPFI_LIBRARIES} PATH CACHE )
  endif()


endif()

