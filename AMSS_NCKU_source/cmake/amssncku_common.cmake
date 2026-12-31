# AMSS-NCKU CMake 共享配置 | Shared CMake configuration
# 对应 makefile.inc.gnu / makefile.inc.intel 的编译设定，GNU 与 Intel 工具链均适配。

option(AMSS_TIMING "Enable -DBSSN_TIMING_ENABLED" OFF)
# 新架构 GPU 向下兼容 sm_80 产物；用更大的 sm（如 120）编译时（显）内存占用较大，故固定默认 80
set(AMSS_CUDA_ARCH "80" CACHE STRING "CUDA compute capability, e.g. 80 (A100, default), 86 (RTX3090), 89 (RTX4090), 120 (RTX5090)")
set(AMSS_CUDA_DEV_OPT "-O3" CACHE STRING "nvcc device optimization level")
option(AMSS_CUDA_PTXAS_VERBOSE "Pass --ptxas-options=-v to nvcc" OFF)
# RDC=ON 会把全部 device 代码链成单个模块：编译架构与 GPU 不一致时（如 sm_80 产物跑在 sm_120 卡上）
# 首次内核启动需整模块驱动 JIT，Before Evolve 段多花数分钟；OFF 则按模块惰性 JIT，与 makefile 构建一致
option(AMSS_CUDA_RDC "Enable CUDA separable compilation (single device-linked module)" OFF)

find_package(MPI REQUIRED COMPONENTS CXX Fortran)
find_package(OpenMP REQUIRED COMPONENTS CXX Fortran)

# hwloc / numa 可选
find_package(PkgConfig QUIET)
set(AMSS_EXTRA_LIBS "")
if(PKG_CONFIG_FOUND)
  pkg_check_modules(HWLOC QUIET hwloc)
  pkg_check_modules(NUMA QUIET numa)
  if(HWLOC_FOUND)
    list(APPEND AMSS_EXTRA_LIBS ${HWLOC_LIBRARIES})
  endif()
  if(NUMA_FOUND)
    list(APPEND AMSS_EXTRA_LIBS ${NUMA_LIBRARIES})
  endif()
endif()

# macrodef.h / macrodef.fh 由 Python 驱动在 cmake 之前拷入编译目录
foreach(_md macrodef.h macrodef.fh)
  if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${_md}")
    message(FATAL_ERROR
      "${_md} not found in ${CMAKE_CURRENT_SOURCE_DIR}.\n"
      "Run AMSS_NCKU_Program.py first, or copy macrodef.h/macrodef.fh from a previous run.")
  endif()
endforeach()

set(AMSSNCKU_INTEL OFF)
if(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel" OR CMAKE_CXX_COMPILER_ID MATCHES "^Intel")
  set(AMSSNCKU_INTEL ON)
endif()

function(amssncku_setup_target tgt)

  set_target_properties(${tgt} PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
    Fortran_STANDARD 2018
    POSITION_INDEPENDENT_CODE ON)

  target_include_directories(${tgt} PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/AHF)

  if(AMSSNCKU_INTEL)
    set(_f90_flags -O3 -g -fpp -fp-model=fast=2 -qopt-zmm-usage=high -funroll-loops)
    if(AMSS_INTEL_XHOST)
      list(APPEND _f90_flags -xHost)
    endif()
    target_compile_options(${tgt} PRIVATE
      $<$<COMPILE_LANGUAGE:CXX>:-O3;-g;-Wno-deprecated;-Dfortran3;-Dnewc;-fPIC>
      $<$<COMPILE_LANGUAGE:Fortran>:${_f90_flags}>)
    target_link_libraries(${tgt} PRIVATE
      MPI::MPI_CXX
      MPI::MPI_Fortran
      OpenMP::OpenMP_CXX
      OpenMP::OpenMP_Fortran
      m
      ${AMSS_EXTRA_LIBS})
  else()
    target_compile_options(${tgt} PRIVATE
      $<$<COMPILE_LANGUAGE:CXX>:-O3;-g;-Wno-deprecated;-Dfortran3;-Dnewc;-fPIC>
      $<$<COMPILE_LANGUAGE:Fortran>:-O3;-g;-cpp;-ffree-line-length-none;-funroll-loops>)
    target_link_libraries(${tgt} PRIVATE
      MPI::MPI_CXX
      MPI::MPI_Fortran
      OpenMP::OpenMP_CXX
      OpenMP::OpenMP_Fortran
      m
      quadmath
      ${AMSS_EXTRA_LIBS})
  endif()

  if(AMSS_TIMING)
    target_compile_definitions(${tgt} PRIVATE BSSN_TIMING_ENABLED)
  endif()

endfunction()

# fmisc_interp.f90 用不带激进快浮点/展开的设定编译（对应 makefile 的 f90flags_interp 规则）
macro(amssncku_setup_interp_source fname)
  if(AMSSNCKU_INTEL)
    set_source_files_properties(${fname} PROPERTIES COMPILE_OPTIONS "-fp-model=precise")
  else()
    set_source_files_properties(${fname} PROPERTIES COMPILE_OPTIONS "-fno-unroll-loops")
  endif()
endmacro()

function(amssncku_setup_cuda_target tgt)
  if(NOT TARGET CUDA::cudart)
    find_package(CUDAToolkit REQUIRED)
  endif()

  set_target_properties(${tgt} PROPERTIES
    CUDA_ARCHITECTURES "${AMSS_CUDA_ARCH}"
    CUDA_STANDARD 17
    CUDA_SEPARABLE_COMPILATION ${AMSS_CUDA_RDC})

  target_include_directories(${tgt} PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/AHF_GPU)

  # -Xptxas 必须用单 token 的 = 形式：CMake 选项去重会把散写的 -Dfortran3 错传给 ptxas
  set(_cuda_opts ${AMSS_CUDA_DEV_OPT} -Xptxas=-O3 -Dfortran3 -Dnewc)
  if(AMSS_CUDA_PTXAS_VERBOSE)
    list(APPEND _cuda_opts "--ptxas-options=-v")
  endif()
  target_compile_options(${tgt} PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:${_cuda_opts}>)

  target_link_libraries(${tgt} PRIVATE CUDA::cudart)
endfunction()

# 收集 AHF 源码（.C 为主，另有一个 Fortran 文件 ilucg.f90）
macro(amssncku_collect_ahf_sources)
  file(GLOB AHF_SRC
    "${CMAKE_CURRENT_SOURCE_DIR}/AHF/*.C"
    "${CMAKE_CURRENT_SOURCE_DIR}/AHF/*.f90")
endmacro()
