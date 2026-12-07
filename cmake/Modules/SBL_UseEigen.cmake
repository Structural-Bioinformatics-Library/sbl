message(STATUS "Looking for Eigen library...")

  # Eigen >= 3.4 is required (Eigen 3.4 and Eigen 5 both work for develop).
  # When several versions are installed, choose one with Eigen3_ROOT (environment or CMake variable)
  # or with Eigen3_DIR (the directory containing Eigen3Config.cmake).
  # The code includes Eigen as <Eigen/...>, so the include directory is the eigen3 directory of the installation.
  find_package(Eigen3 QUIET)

  # In config mode the version is Eigen3_VERSION; CGAL's FindEigen3 module (module mode,
  # found first when CGAL's cmake directory is in CMAKE_MODULE_PATH) only sets EIGEN3_VERSION.
  if(Eigen3_FOUND AND NOT Eigen3_VERSION AND EIGEN3_VERSION)
    set(Eigen3_VERSION ${EIGEN3_VERSION})
  endif()

  if(Eigen3_FOUND AND NOT Eigen3_VERSION)
    message(STATUS "Eigen found but its version is unknown; Eigen >= 3.4 is required")
    set(Eigen3_FOUND OFF)
  elseif(Eigen3_FOUND AND Eigen3_VERSION VERSION_LESS 3.4)
    message(STATUS "Eigen ${Eigen3_VERSION} found but Eigen >= 3.4 is required")
    set(Eigen3_FOUND OFF)
  endif()

  if(Eigen3_FOUND)
    set(Eigen_FOUND ON)
    # Eigen3::Eigen exists only in config mode; CGAL's FindEigen3 module does not define it
    # and sets EIGEN3_INCLUDE_DIR instead.
    if(TARGET Eigen3::Eigen)
      get_target_property(EIGEN_INCLUDE_DIRS Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
    else()
      set(EIGEN_INCLUDE_DIRS ${EIGEN3_INCLUDE_DIR})
    endif()
    message(STATUS "Eigen ${Eigen3_VERSION} found: ${EIGEN_INCLUDE_DIRS}")
    include_directories(${EIGEN_INCLUDE_DIRS})
  else()
    message(STATUS "Eigen >= 3.4 not found: set Eigen3_ROOT to an Eigen installation")
    set(Eigen_FOUND OFF)
    set(SBL_WITH_EIGEN OFF)
  endif()
