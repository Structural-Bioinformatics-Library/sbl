include_directories(${BOOST_ROOT}/include)
link_directories(${BOOST_ROOT}/lib)
set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} boost_filesystem boost_system boost_program_options boost_serialization boost_regex)
