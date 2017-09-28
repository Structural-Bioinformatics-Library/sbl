if(LBFGS_DIR)
  set(LBFGS_in_cache TRUE)
else()
  set(LBFGS_in_cache FALSE)
endif()

# Is it already configured?
if (LBFGS_in_cache)

  set(LBFGS_FOUND TRUE)

else()

  find_path(LBFGS_INCLUDE_DIR
            NAMES lbfgs.h
            HINTS ENV LBFGS_DIR
            PATH_SUFFIXES include
  	        DOC "The directory containing the LBFGS header file"
           )

  if ( LBFGS_INCLUDE_DIR )
    set(LBFGS_FOUND TRUE)
  endif()

endif()

