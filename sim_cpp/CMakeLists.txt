cmake_minimum_required(VERSION 3.16)
project(sim_cpp_runner LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Threads REQUIRED)

add_executable(run_all run_all.cpp)
target_link_libraries(run_all PRIVATE Threads::Threads)

if (MSVC)
  target_compile_options(run_all PRIVATE /O2)
else()
  target_compile_options(run_all PRIVATE -O3)
endif()


