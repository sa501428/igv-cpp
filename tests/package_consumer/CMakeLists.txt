cmake_minimum_required(VERSION 3.24)
project(igv_cpp_package_consumer LANGUAGES CXX)
find_package(igv-cpp CONFIG REQUIRED)
add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE igv::igv)

