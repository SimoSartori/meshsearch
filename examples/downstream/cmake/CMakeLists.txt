cmake_minimum_required(VERSION 3.16)

project(neighbours LANGUAGES CXX)

find_package(meshsearch 0.3 CONFIG REQUIRED)

add_executable(neighbours main.cpp)
target_link_libraries(neighbours PRIVATE meshsearch::meshsearch)
