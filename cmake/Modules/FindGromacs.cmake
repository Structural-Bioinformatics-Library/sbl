if(GROMACS_INCLUDE_DIR)
  set(GROMACS_in_cache TRUE)
else()
  set(GROMACS_in_cache FALSE)
endif()
if(NOT GROMACS_LIBRARIES)
  set(GROMACS_in_cache FALSE)
endif()
set(SBL_WITH_Gromacs ON)

# Is it already configured?
if (GROMACS_in_cache)

  set(Gromacs_FOUND TRUE)
  get_filename_component(GROMACS_LIBRARIES_DIR ${GROMACS_LIBRARIES} PATH CACHE )

else()

  find_path(GROMACS_INCLUDE_DIR
            NAMES gromacs
            HINTS ENV GROMACS_INC_DIR
                  ENV GROMACS_DIR
            PATH_SUFFIXES include
  	        DOC "The directory containing the Gromacs header files"
           )

#  find_library(GROMACS_LIBRARIES NAMES gmx libgmx
  find_library(GROMACS_LIBRARIES NAMES gromacs libgromacs
               HINTS ENV GROMACS_LIB_DIR
               ENV GROMACS_DIR
	       PATH_SUFFIXES lib lib64
	       DOC "Path to the Gromacs library")
	     
   if ( GROMACS_LIBRARIES )
    set(Gromacs_FOUND TRUE)
    get_filename_component(GROMACS_LIBRARIES_DIR ${GROMACS_LIBRARIES} PATH CACHE )
  endif()


endif()
