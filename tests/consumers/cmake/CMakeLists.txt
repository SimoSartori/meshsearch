# A C++ project using the meshsearch that pip installed. Configure with
#
#   cmake -S . -B build -Dmeshsearch_DIR="$(python -m meshsearch --cmake-dir)"
#
# find_package reads the wheel's meshsearchConfig.cmake, which builds the
# target meshsearch::meshsearch here, from the sources the wheel carries.

cmake_minimum_required(VERSION 3.16)

project(meshsearch_cmake_consumer LANGUAGES CXX)

# Nothing is downloaded: meshsearch comes from the wheel or not at all.
set(FETCHCONTENT_FULLY_DISCONNECTED ON)

if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(meshsearch 0.3 CONFIG REQUIRED)
message(STATUS "meshsearch ${meshsearch_VERSION} from ${meshsearch_DIR}")

# The determinism cases are shared with the Python consumer next to this one.
add_executable(consumer main.cpp ../common/determinism.cpp)
target_link_libraries(consumer PRIVATE meshsearch::meshsearch)
