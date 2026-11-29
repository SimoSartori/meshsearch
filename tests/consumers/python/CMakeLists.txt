# Built by scikit-build-core from pyproject.toml next to this file. find_package
# finds meshsearch in the build environment's site-packages, where the wheel
# put meshsearch/cmake/meshsearchConfig.cmake, and builds the target
# meshsearch::meshsearch here, from the sources the wheel carries.

cmake_minimum_required(VERSION 3.17)

project(${SKBUILD_PROJECT_NAME} VERSION ${SKBUILD_PROJECT_VERSION} LANGUAGES CXX)

# Nothing is downloaded: meshsearch comes from the wheel or not at all.
set(FETCHCONTENT_FULLY_DISCONNECTED ON)

find_package(meshsearch 0.3 CONFIG REQUIRED)
message(STATUS "meshsearch ${meshsearch_VERSION} from ${meshsearch_DIR}")

find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module)

# The determinism cases are shared with the CMake consumer next to this one.
Python_add_library(meshsearch_consumer MODULE WITH_SOABI module.cpp ../common/determinism.cpp)
target_link_libraries(meshsearch_consumer PRIVATE meshsearch::meshsearch)

install(TARGETS meshsearch_consumer LIBRARY DESTINATION .)
