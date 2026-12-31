# =============================================================================
# TwoPuncture_GPU - CMake 构建脚本 | CMake build script
#（仿照 Olliptic_ID_GPU 的构建方式）
#
# 用法 | Usage:
#   cmake -S . -B build                        # 配置（默认 Release，host-only）
#   cmake --build build -j 8                   # 编译，产物输出到 exe/TwoPunctureABE
#   ./exe/TwoPunctureABE                       # 读取当前目录 TwoPunctureinput.par
#
# 可选配置 | Optional settings:
#   -DTWOPUNCTURES_CUDA=ON        编译 CUDA 内核（-DTWOPUNCTURES_CUDA，默认自动
#                                 探测本机 GPU 架构；可用 -DCMAKE_CUDA_ARCHITECTURES
#                                 覆盖）| build the CUDA kernels; the local GPU
#                                 architecture is detected automatically
#   -DTWOPUNCTURES_STRICT_FP=ON   CUDA 严格 IEEE（--fmad=false 等，慢），
#                                 对应 Olliptic 的 OLLIPTIC_STRICT_FP
#   -DCMAKE_BUILD_TYPE=Debug      调试版本 | debug build
#
# 运行模式 | Runtime mode:
#   参数文件 ABE::tp_mode = cuda / omp / auto（默认 auto：有设备用 GPU），
#   环境变量 TWO_PUNCTURES_MODE 可覆盖
# =============================================================================

cmake_minimum_required(VERSION 3.10)

# 编译器自动搜寻（必须在 project() 之前）| automatic compiler search (precede project())
if(NOT CMAKE_CXX_COMPILER)
  if(DEFINED ENV{CXX})
    set(CMAKE_CXX_COMPILER "$ENV{CXX}")
  else()
    find_program(TP_CXX_AUTO NAMES g++ clang++ icpx icpc c++)
    if(TP_CXX_AUTO)
      set(CMAKE_CXX_COMPILER "${TP_CXX_AUTO}")
      message(STATUS "TwoPuncture_GPU: C++ compiler found automatically: ${TP_CXX_AUTO}")
    endif()
  endif()
endif()

project(TwoPuncture_GPU CXX)

# -----------------------------------------------------------------------------
# CUDA 支持 | CUDA support
# -----------------------------------------------------------------------------
option(TWOPUNCTURES_CUDA "Build the CUDA kernels (runtime mode tp_mode=cuda)" OFF)

if(TWOPUNCTURES_CUDA)
  # nvcc 检测与主工程一致：env -> /usr/local/cuda -> /usr/local/cuda-*（新->旧）-> PATH
  if(NOT DEFINED CMAKE_CUDA_COMPILER AND NOT DEFINED ENV{CUDACXX})
    set(_tp_nvcc_cand "")
    foreach(_e CUDA_HOME CUDA_PATH)
      if(DEFINED ENV{${_e}})
        list(APPEND _tp_nvcc_cand "$ENV{${_e}}/bin/nvcc")
      endif()
    endforeach()
    list(APPEND _tp_nvcc_cand "/usr/local/cuda/bin/nvcc")
    file(GLOB _tp_cuda_dirs "/usr/local/cuda-*")
    if(_tp_cuda_dirs)
      list(SORT _tp_cuda_dirs)
      list(REVERSE _tp_cuda_dirs)
      foreach(_d ${_tp_cuda_dirs})
        list(APPEND _tp_nvcc_cand "${_d}/bin/nvcc")
      endforeach()
    endif()
    foreach(_n ${_tp_nvcc_cand})
      if(EXISTS "${_n}")
        set(CMAKE_CUDA_COMPILER "${_n}")
        message(STATUS "TwoPuncture_GPU: nvcc = ${_n}")
        break()
      endif()
    endforeach()
    unset(_tp_nvcc_cand)
    unset(_tp_cuda_dirs)
  endif()
  include(CheckLanguage)
  check_language(CUDA)
  if(CMAKE_CUDA_COMPILER)
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES OR CMAKE_CUDA_ARCHITECTURES STREQUAL "native")
      execute_process(COMMAND nvidia-smi --query-gpu=compute_cap --format=csv,noheader
                      OUTPUT_VARIABLE _tp_cc OUTPUT_STRIP_TRAILING_WHITESPACE
                      RESULT_VARIABLE _tp_rc)
      if(_tp_rc EQUAL 0 AND _tp_cc MATCHES "^([0-9]+)\.([0-9]+)")
        # 12.0+ (Blackwell) 按 sm_90 编译,由驱动 JIT 到新架构
        if(CMAKE_MATCH_1 GREATER_EQUAL 12)
          set(CMAKE_CUDA_ARCHITECTURES "90" CACHE STRING "CUDA architectures" FORCE)
        else()
          set(CMAKE_CUDA_ARCHITECTURES "${CMAKE_MATCH_1}${CMAKE_MATCH_2}" CACHE STRING "CUDA architectures" FORCE)
        endif()
      else()
        set(CMAKE_CUDA_ARCHITECTURES "80" CACHE STRING "CUDA architectures" FORCE)
      endif()
    endif()
    enable_language(CUDA)
    message(STATUS "TwoPuncture_GPU: CUDA enabled, architectures = ${CMAKE_CUDA_ARCHITECTURES}")
  else()
    message(WARNING "TwoPuncture_GPU: TWOPUNCTURES_CUDA=ON but no CUDA compiler found; building host-only")
    set(TWOPUNCTURES_CUDA OFF)
  endif()
endif()

message(STATUS "TwoPuncture_GPU: C++ compiler = ${CMAKE_CXX_COMPILER} (${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION})")

# -----------------------------------------------------------------------------
# 源文件 | sources
# -----------------------------------------------------------------------------
set(TP_SOURCES
  TwoPunctureABE.C
  TwoPunctures.C
)

add_executable(TwoPunctureABE ${TP_SOURCES})

# 源码需要 newc 宏（与主树 makefile.inc 的 -Dnewc 一致）；thread_local 需要 C++11
target_compile_definitions(TwoPunctureABE PRIVATE newc)
set_target_properties(TwoPunctureABE PROPERTIES
  CXX_STANDARD 14
  CXX_STANDARD_REQUIRED OFF
  CXX_EXTENSIONS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(TWOPUNCTURES_CUDA)
  target_sources(TwoPunctureABE PRIVATE twopunctures_cuda.cu)
  target_compile_definitions(TwoPunctureABE PRIVATE TWOPUNCTURES_CUDA)
  set_target_properties(TwoPunctureABE PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED OFF)

  # 优化选项与 ABE/Olliptic 的 GPU 变体一致：-O3 + -Xptxas=-O3，默认开 FMA；
  # 严格 IEEE 用 -DTWOPUNCTURES_STRICT_FP=ON（慢，结果更接近 CPU 逐位）
  option(TWOPUNCTURES_STRICT_FP "Disable FMA fusion and use strict IEEE div/sqrt (slower)" OFF)
  set(_tp_cuda_opts -O3 -Xptxas=-O3 --extra-device-vectorization)
  if(TWOPUNCTURES_STRICT_FP)
    list(APPEND _tp_cuda_opts --fmad=false --prec-div=true --prec-sqrt=true
         -Xcompiler=-ffp-contract=off,-fno-fast-math)
  endif()
  target_compile_options(TwoPunctureABE PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:${_tp_cuda_opts}>)
  target_compile_options(TwoPunctureABE PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-O3>)

  # TP_FAST 默认开启（SSOR 前后代用预计算 1/D 乘法，约 2.2× 加速；结果与
  # 除法版差浮点末位，收敛到相同容差）。运行时 TP_FAST=0 可退回除法模式；
  # 需要严格逐位复现的构建用 -DTWOPUNCTURES_TP_FAST_DEFAULT=OFF
  # | TP_FAST on by default (reciprocal multiply in the SSOR sweeps,
  # ~2.2x faster; differs from the division version in the last bits only,
  # converging to the same tolerances). TP_FAST=0 restores division at
  # runtime; builds that need bit-exact reproduction use
  # -DTWOPUNCTURES_TP_FAST_DEFAULT=OFF
  option(TWOPUNCTURES_TP_FAST_DEFAULT "Enable TP_FAST (reciprocal multiply in the SSOR sweeps) by default at runtime" ON)
  if(TWOPUNCTURES_TP_FAST_DEFAULT)
    target_compile_definitions(TwoPunctureABE PRIVATE TWOPUNCTURES_TP_FAST_DEFAULT)
  endif()

  find_library(TP_CUDART_LIB cudart HINTS ${CMAKE_CUDA_IMPLICIT_LINK_DIRECTORIES})
  target_link_libraries(TwoPunctureABE PRIVATE ${TP_CUDART_LIB})
endif()

target_include_directories(TwoPunctureABE PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# -----------------------------------------------------------------------------
# OpenMP 并行（主机路径 relax/谱导数/F_of_v 需要）| host fallback parallelization
# -----------------------------------------------------------------------------
find_package(OpenMP QUIET)
if(OpenMP_CXX_FOUND)
  message(STATUS "TwoPuncture_GPU: OpenMP enabled (${OpenMP_CXX_VERSION})")
  target_link_libraries(TwoPunctureABE PRIVATE OpenMP::OpenMP_CXX)
else()
  message(WARNING "TwoPuncture_GPU: OpenMP not found; building the serial host path")
endif()

if(MSVC)
  target_compile_definitions(TwoPunctureABE PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()

# -----------------------------------------------------------------------------
# 产物输出到 exe/（与 makefile 版一致）| the executable goes to exe/
# -----------------------------------------------------------------------------
file(MAKE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/exe)

set_target_properties(TwoPunctureABE PROPERTIES
  OUTPUT_NAME "TwoPunctureABE"
  RUNTIME_OUTPUT_DIRECTORY                 ${CMAKE_CURRENT_SOURCE_DIR}/exe
  RUNTIME_OUTPUT_DIRECTORY_DEBUG           ${CMAKE_CURRENT_SOURCE_DIR}/exe
  RUNTIME_OUTPUT_DIRECTORY_RELEASE         ${CMAKE_CURRENT_SOURCE_DIR}/exe
  RUNTIME_OUTPUT_DIRECTORY_RELWITHDEBINFO  ${CMAKE_CURRENT_SOURCE_DIR}/exe
  RUNTIME_OUTPUT_DIRECTORY_MINSIZEREL      ${CMAKE_CURRENT_SOURCE_DIR}/exe)

if(UNIX)
  target_link_libraries(TwoPunctureABE PRIVATE m)
endif()
