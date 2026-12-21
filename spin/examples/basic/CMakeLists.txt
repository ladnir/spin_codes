cmake_minimum_required(VERSION 3.20)
project(spin_example LANGUAGES CXX)

if(NOT TARGET spin::spin)
  find_package(spin 0.4 CONFIG REQUIRED)
endif()
add_executable(spin_example main.cpp)
target_link_libraries(spin_example PRIVATE spin::spin)

enable_testing()
add_test(NAME spin_example COMMAND spin_example)
