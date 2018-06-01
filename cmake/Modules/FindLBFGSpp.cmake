if(LBFGSPP_DIR)
  set(LBFGSpp_in_cache TRUE)
else()
  set(LBFGSpp_in_cache FALSE)
endif()

# Is it already configured?
if (LBFGSpp_in_cache)

  set(LBFGSpp_FOUND TRUE)

else()

  find_path(LBFGSPP_INCLUDE_DIR
            NAMES LBFGS.h
            HINTS ENV LBFGSPP_DIR
            PATH_SUFFIXES include
  	    DOC "The directory containing the LBFGS++ header file"
           )

	 message("${LBFGSPP_INCLUDE_DIR} $ENV{LBFGSPP_DIR}")
  if ( LBFGSPP_INCLUDE_DIR )
    set(LBFGSpp_FOUND TRUE)
  endif()

endif()

