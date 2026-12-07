if(Ipopt_INCLUDE_DIR)
  set(Ipopt_in_cache TRUE)
else()
  set(Ipopt_in_cache FALSE)
endif()
if(NOT Ipopt_LIBRARIES)
  set(Ipopt_in_cache FALSE)
endif()

# Is it already configured?
if (Ipopt_in_cache)

  set(Ipopt_FOUND TRUE)
  get_filename_component(Ipopt_LIBRARIES_DIR ${Ipopt_LIBRARIES} PATH CACHE )

else()

  find_path(Ipopt_INCLUDE_DIR
            NAMES IpoptConfig.h
            HINTS ENV IPOPT_INC_DIR
                  ENV IPOPT_DIR
		  ENV IPOPT_ROOT
            PATH_SUFFIXES include
  	    DOC "The directory containing the Ipopt header files"
           )

  find_library(Ipopt_LIBRARIES
               NAMES ipopt
               HINTS ENV IPOPT_LIB_DIR
                     ENV IPOPT_DIR
                     ENV IPOPT_ROOT
	       PATH_SUFFIXES lib lib64
	       DOC "Path to the Ipopt library"
	      )

  if ( Ipopt_LIBRARIES )
    set(Ipopt_FOUND TRUE)
    get_filename_component(Ipopt_LIBRARIES_DIR ${Ipopt_LIBRARIES} PATH CACHE )
  endif()


endif()

