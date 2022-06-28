message(STATUS "Looking for CGAL library...")

find_package(CGAL COMPONENTS Core)
message(STATUS "CGAL include dirs ${CGAL_INCLUDE_DIRS}")
message(STATUS "CGAL version ${CGAL_VERSION}")

#set(CGAL_HEADER_ONLY ON)

if(CGAL_FOUND)

  # https://doc.cgal.org/latest/Manual/installation.html
  # Since CGAL version 5.0, CGAL is header-only, which means that there is no need to compile CGAL or its libraries before it can be used.
  # For inlude in Atom_with_hierarchical_info_and_annotations_traits.hpp: need to position version wrt 4.10
  if(CGAL_HEADER_ONLY) 
    include_directories("${CGAL_INCLUDE_DIRS}")
    add_definitions(-DCGAL_HEADER_ONLY)
    add_definitions(-DCGAL_VERSION_GEQ_4_10) # Since header only from v5.0 onward
  else()
    #look for CGAL_INSTALL_PREFIX in CGALConfig.cmake for include and link
    file(STRINGS "${CGAL_DIR}/CGALConfig.cmake" cgal_prefix_line REGEX "CGAL_INSTALL_PREFIX")
    
    if(WIN32 OR WIN64)
      string(REGEX MATCH CGAL_INSTALL_PREFIX "(.*)" cgal_prefix ${cgal_prefix_line}) 
      # since ${cgal_prefix_line} is empty in 5.4.? versions of CGAL. appeared with FC36
     # else()
     elsif(NOT ${cgal_prefix_line} MATCHES "")
      string(REGEX MATCH "set\(CGAL_INSTALL_PREFIX \"(.*)\"\)" cgal_prefix ${cgal_prefix_line})
    endif()
    set(CGAL_INSTALL_PREFIX "${CMAKE_MATCH_1}")
    
    if(NOT CGAL_INSTALL_PREFIX)
      if(EXISTS "${CGAL_DIR}/lib" OR EXISTS "${CGAL_DIR}/lib64")
	set(CGAL_INSTALL_PREFIX "${CGAL_DIR}")
      endif()
    endif()
    
    if(NOT CGAL_INSTALL_PREFIX)
      if(EXISTS "$ENV{CGAL_DIR}/lib" OR EXISTS "$ENV{CGAL_DIR}/lib64")
	set(CGAL_INSTALL_PREFIX "$ENV{CGAL_DIR}")
      endif()
    endif()
    
    include_directories("${CGAL_INSTALL_PREFIX}/include")
    if(EXISTS "${CGAL_INSTALL_PREFIX}/lib")
      link_directories("${CGAL_INSTALL_PREFIX}/lib")
    endif()
    if(EXISTS "${CGAL_INSTALL_PREFIX}/lib64")
      link_directories("${CGAL_INSTALL_PREFIX}/lib64")
    endif()
    message(STATUS "CGAL library found: ${CGAL_INSTALL_PREFIX}")
    
    # if(BUILD_STATIC_SBL)
    #   if("${WIN32}" OR "${WIN64}")
    # 	file(GLOB cgal_lib_files RELATIVE "${CGAL_INSTALL_PREFIX}/lib" "${CGAL_INSTAL_PREFIX}/lib/*CGAL*.lib")
    # 	if(cgal_lib_files)
    #       foreach(cgal_lib_file ${cgal_lib_files})
    #         if(CGAL_LINK)
    #           set(CGAL_LINK ${CGAL_LINK} ${CGAL_INSTALL_PREFIX}/lib/${cgal_lib_file})
    #         else()
    #           set(CGAL_LINK ${CGAL_INSTALL_PREFIX}/lib/${cgal_lib_file})
    #         endif()
    #         message(STATUS "Found library : ${CGAL_LINK}")
    # 	  endif()
    # 	else()
    # 	  set(CGAL_LINK ${CGAL_INSTALL_PREFIX}/lib/libCGAL.a ${CGAL_INSTALL_PREFIX}/lib/libCGAL_Core.a)
    # 	endif()
    #   else()
    # 	set(CGAL_LINK CGAL CGAL_Core)
    #   endif()
      
    #   if(SBL_COMMON_LIBS)
    # 	set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} ${CGAL_LINK})
    #   else()
    # 	set(SBL_COMMON_LIBS ${CGAL_LINK})
    #   endif()
    #   set(SBL_WITH_CGAL ON)
    # endif()# BUILD_STATIC_SBL

    #From CGAL 4.10, a number of classes are deprecated: we need to figure this out
    #if (NOT CGAL_MAJOR_VERSION OR NOT CGAL_MINOR_VERSION) # bug for cases with CGAL_MINOR_VERSION==0
    if (DEFINED CGAL_VERSION AND CGAL_VERSION GREATER 4.1)
      add_definitions(-DCGAL_VERSION_GEQ_4_10)
      message("CGAL version from if: CGAL_VERSION_GEQ_4_10")
    elseif()
      # we can decide, see below
      if(DEFINED CGAL_MAJOR_VERSION AND DEFINED CGAL_MINOR_VERSION)
      # before deciding: define CGAL_MAJOR_VERSION and CGAL_MAJOR_VERSION
      else()
	file(READ "${CGAL_DIR}/include/CGAL/version.h" version_file_content)
	string(REGEX MATCH "define CGAL_VERSION ([0-9]+)\\.([0-9]+)" CGAL_VERSION_FOUND "${version_file_content}")
	if (NOT CGAL_VERSION_FOUND)
	  message(FATAL_ERROR "Cannot extract CGAL version number.")
	endif()
	set(CGAL_MAJOR_VERSION "${CMAKE_MATCH_1}")
	set(CGAL_MINOR_VERSION "${CMAKE_MATCH_2}")
      endif()
      message(STATUS "CGAL version infered: ${CGAL_MAJOR_VERSION}.${CGAL_MINOR_VERSION}")

      # finally, decide wrt 4.1
      if(CGAL_MAJOR_VERSION GREATER "4" OR (CGAL_MAJOR_VERSION EQUAL "4" AND CGAL_MINOR_VERSION GREATER "9"))
	add_definitions(-DCGAL_VERSION_GEQ_4_10)
      endif()
    endif()# DEFINED
  endif()# CGAL_HEADER_ONLY
else()
  set(SBL_WITH_CGAL OFF)
endif()
  
