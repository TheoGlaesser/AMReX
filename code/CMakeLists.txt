project(main)
 
cmake_minimum_required(VERSION 3.13)
 
add_executable(main ${CMAKE_SOURCE_DIR}/src/main.cpp)

add_subdirectory(../amrex)

target_include_directories(main PUBLIC ${CMAKE_SOURCE_DIR}/src)
