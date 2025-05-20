message(STATUS "Looking for Seqan library...")

if(Seqan_INCLUDE_DIR)
  set(Seqan_in_cache TRUE)
else()
  set(Seqan_in_cache FALSE)
endif()

# Is it already configured?
if (Seqan_in_cache)

  set(Seqan_FOUND TRUE)

else()

  if (SEQAN_DIR)
    set(Seqan_FOUND TRUE)
    include_directories("${SEQAN_DIR}")
    message(STATUS "Seqan library found: ${SEQAN_DIR}")
  else()
    find_path(SEQAN_INCLUDE_DIR
              NAMES seqan
              HINTS ENV SEQAN_INC_DIR
                    ENV SEQAN_DIR
              PATH_SUFFIXES include
              DOC "The directory containing the Seqan header files"
            )

    if ( SEQAN_INCLUDE_DIR)
      set(Seqan_FOUND TRUE)
      include_directories("${SEQAN_INCLUDE_DIR}")
      message(STATUS "Seqan library found: ${SEQAN_INCLUDE_DIR}")
    endif()
  endif()

endif()

