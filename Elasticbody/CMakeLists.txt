cmake_minimum_required(VERSION 3.5.0)
project(TactileElastography VERSION 0.1.0 LANGUAGES C CXX)
set (CMAKE_BUILD_TYPE "Release")

include_directories(
                     /opt/intel/mkl/include/     
                     /usr/include/eigen3
                     include  #-------即/usr/local/include路径
                     )                    
#库的搜索路径
link_directories(/opt/intel/mkl/lib/intel64 
                 /opt/intel/lib/intel64)



FIND_PACKAGE( OpenMP REQUIRED)
if(OPENMP_FOUND)
message("OPENMP FOUND")
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
endif()

# 设置编译优化选项
set(CMAKE_CUDA_COMPILER /usr/local/cuda/bin/nvcc)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -march=native -fopenmp -DNUM_THREADS=16")
set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -O3")

# 链接 CUDA 库和 cuBLAS 库
enable_language(CUDA)

# 添加自定义的 CMake 模块路径
set(CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH})

# 查找 Ipopt 库
find_package(Ipopt REQUIRED)
find_package(NLopt REQUIRED)
find_package(pybind11 REQUIRED)
include_directories(${NLOPT_INCLUDE_DIR})          # 添加 nlopt 头文件路径
link_directories(${NLOPT_LIBRARY_DIR})             # 添加 nlopt 库文件路径
#将库链接到可执行程序：mkl_test  
add_library(elastic_body_module MODULE bindings.cpp ElasticBody.cpp)
# 创建可执行文件
#add_executable(ElasticBodyProject ${SOURCES})            
target_link_libraries(elastic_body_module PRIVATE 
                      pybind11::module
                      libmkl_rt.so 
                      pthread
                      libm.so
                      libdl.so
                      Ipopt::Ipopt
                      /usr/local/lib/libnlopt.so
                      )
target_include_directories(elastic_body_module PRIVATE ${PYTHON3_INCLUDE_DIRS})
set_target_properties(elastic_body_module PROPERTIES PREFIX "" SUFFIX ".so")


