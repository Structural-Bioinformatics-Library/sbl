cmake_minimum_required(VERSION 3.30)

project(Lie-group-interpolation)

set(SBL_USE_LIBS Eigen)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)

    create_sbl_program(example_lie_group_interpolation_poses)

  endif()

endif()
