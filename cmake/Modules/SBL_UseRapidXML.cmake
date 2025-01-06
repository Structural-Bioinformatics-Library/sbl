# CHR 21 Feb 2024 version based on SBL_UseSeqan.cmake
message(STATUS "Looking for RapidXML library...")

if(RAPIDXML_INCLUDE_DIR)
	set(RAPIDXML_in_cache TRUE)
else()
	set(RAPIDXML_in_cache FALSE)
endif()

# Is it already configured?
if (RAPIDXML_in_cache)

	set(RapidXML_FOUND TRUE)

else()

	find_path(RAPIDXML_INCLUDE_DIR
	    NAMES rapidxml.hpp rapidxml.h
	    HINTS ENV RAPIDXML_INC_DIR
	    ENV RAPIDXML_DIR
	   PATH_SUFFIXES include
	   DOC "The directory containing the RapidXML header files"
	)

   if ( RAPIDXML_INCLUDE_DIR)
	   set(RAPIDXML_FOUND TRUE)
	   include_directories("${RAPIDXML_INCLUDE_DIR}")
	   message(STATUS "RapidXML library found: ${RAPIDXML_INCLUDE_DIR}")
	   set(RapidXML_FOUND ON)
	else()
		message(STATUS "RapidXML not found")
		set(RapidXML_FOUND OFF)
		set(SBL_WITH_RAPIDXML OFF)
  endif()


endif()

