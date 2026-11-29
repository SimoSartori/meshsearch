# Adds the determinism cases to a consumer's build without touching its files,
# which stay as a user writes them. run.sh passes this file as
# CMAKE_PROJECT_INCLUDE, so it runs right after the consumer's project() call,
# before the consumer has found meshsearch; it therefore defers its work to
# the end of the consumer's top-level CMakeLists.txt, where
# meshsearch::meshsearch exists. There it adds, linked to that target:
#
# - in a plain CMake build, the executable `determinism` (cmake/main.cpp);
# - in a scikit-build-core build, the module meshsearch_consumer
#   (python/module.cpp), installed at the root of the consumer's wheel.
#
# It also prints where meshsearch was found, which run.sh checks.

include_guard(GLOBAL)

set(MESHSEARCH_CONSUMER_TESTS "${CMAKE_CURRENT_LIST_DIR}")

function(meshsearch_consumer_add_determinism)
  if (NOT TARGET meshsearch::meshsearch)
    message(FATAL_ERROR "the consumer did not create meshsearch::meshsearch")
  endif()
  message(STATUS "meshsearch ${meshsearch_VERSION} from ${meshsearch_DIR}")
  set(tests "${MESHSEARCH_CONSUMER_TESTS}")
  if (DEFINED SKBUILD)
    Python_add_library(meshsearch_consumer MODULE WITH_SOABI
      "${tests}/python/module.cpp" "${tests}/common/determinism.cpp")
    target_link_libraries(meshsearch_consumer PRIVATE meshsearch::meshsearch)
    install(TARGETS meshsearch_consumer LIBRARY DESTINATION .)
  else()
    add_executable(determinism "${tests}/cmake/main.cpp" "${tests}/common/determinism.cpp")
    target_link_libraries(determinism PRIVATE meshsearch::meshsearch)
  endif()
endfunction()

cmake_language(DEFER DIRECTORY "${CMAKE_SOURCE_DIR}" CALL meshsearch_consumer_add_determinism)
