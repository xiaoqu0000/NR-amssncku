# =============================================================================
# Olliptic - CMake 构建脚本 | CMake build script
#
# 用法 | Usage:
#   cmake -S . -B build            # 配置（默认 Release）| configure (Release)
#   cmake --build build -j 8       # 编译，产物输出到 exe/Olliptic
#   ./exe/Olliptic -i pars/Punctures/SingleBH.par
#
# 编译器选择（优先级从高到低）| Compiler selection (highest priority first):
#   1. cmake -DCMAKE_CXX_COMPILER=/path/to/cxx ...
#   2. cmake -DOLLIPTIC_CXX=/path/to/cxx ...
#   3. 环境变量 $CXX | the CXX environment variable
#   4. 自动搜寻 g++ / clang++ / icpx / icpc / c++ / xlC
#      automatic search over g++ / clang++ / icpx / icpc / c++ / xlC
#
# 可选配置 | Optional settings:
#   -DOLLIPTIC_NATIVE=ON     使用 -march=native 优化（产物仅限本机使用）
#                            build with -march=native (the binary then only runs on this machine)
#   -DCMAKE_BUILD_TYPE=Debug 调试版本 | debug build
#
# 平台 | Platforms:
#   Linux, macOS, Windows(MinGW/MSYS2), Windows(MSVC)
# =============================================================================

cmake_minimum_required(VERSION 3.10)

# -----------------------------------------------------------------------------
# 编译器自动搜寻（必须在 project() 之前设置）| automatic compiler search (must precede project())
# -----------------------------------------------------------------------------

if(NOT CMAKE_CXX_COMPILER)

  if(DEFINED OLLIPTIC_CXX)
    set(CMAKE_CXX_COMPILER "${OLLIPTIC_CXX}")

  elseif(DEFINED ENV{CXX})
    set(CMAKE_CXX_COMPILER "$ENV{CXX}")

  else()
    find_program(OLLIPTIC_CXX_AUTO
      NAMES g++ clang++ icpx icpc c++ xlC
      DOC "C++ compiler located by the automatic search of Olliptic")

    if(OLLIPTIC_CXX_AUTO)
      set(CMAKE_CXX_COMPILER "${OLLIPTIC_CXX_AUTO}")
      message(STATUS "Olliptic: C++ compiler found automatically: ${OLLIPTIC_CXX_AUTO}")
    else()
      # 没有找到时交给 CMake 自行处理（通常会给出明确的错误信息）
      # nothing found: let CMake perform its own (usually well-explained) detection
      message(WARNING "Olliptic: no C++ compiler found by the automatic search; "
                      "please pass -DCMAKE_CXX_COMPILER=<compiler>")
    endif()
  endif()

endif()

project(Olliptic CXX)

message(STATUS "Olliptic: C++ compiler = ${CMAKE_CXX_COMPILER} (${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION})")

# -----------------------------------------------------------------------------
# 源文件（全部位于本目录）| source files (all in this directory)
# -----------------------------------------------------------------------------

set(OLLIPTIC_SOURCES
  main.cc
  interface.cc
  domain.cc
  function.cc
  interpolation.cc
  scalarfields.cc
  multigrid.cc
  elliptic.cc
  operator.cc
  output.cc
  boundary.cc
  diff_2nd.cc
  diff_4th.cc
  diff_6th.cc
  diff_8th.cc
)

# -----------------------------------------------------------------------------
# 语言标准 | language standard
# 源码只用到 C++98 + GNU 扩展（变长数组 VLA、M_PI），因此不强制高版本标准：
# 优先 gnu++11，编译器不支持时由 CMake 自动降级，老编译器（GCC 4.x 等）也能编译。
# 必须在 add_executable 之前设置，否则不会作用到已创建的目标上（GCC 11 默认
# gnu++17 时，std::function 会与全局 class function 冲突）。
# The code only needs C++98 plus GNU extensions (VLAs, M_PI), so no high standard
# is required: gnu++11 is preferred and CMake falls back automatically when the
# compiler does not support it (old compilers such as GCC 4.x still work).
# This must precede add_executable(), otherwise it does not apply to the target
# (with GCC 11's default gnu++17, std::function collides with the global class
# function).
# -----------------------------------------------------------------------------

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED OFF)
set(CMAKE_CXX_EXTENSIONS ON)

add_executable(Olliptic ${OLLIPTIC_SOURCES})

target_include_directories(Olliptic PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

if(MSVC)
  # MSVC 需要该宏才会定义 M_PI | MSVC only defines M_PI with this macro
  target_compile_definitions(Olliptic PRIVATE _USE_MATH_DEFINES)
  # 关闭 MSVC 对不安全 CRT 函数的告警噪音 | silence MSVC's "unsafe CRT" warnings
  target_compile_definitions(Olliptic PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()

# -----------------------------------------------------------------------------
# OpenMP 并行 | OpenMP parallelization
# -sm 参数选择运行模式：serial / partial / color（默认 serial，行为与原版一致）
# the -sm parameter selects the runtime mode: serial / partial / color
# (default serial, byte-identical to the original code path)
# -----------------------------------------------------------------------------

option(OLLIPTIC_OMP "Enable OpenMP parallelization (serial fallback if not found)" ON)

if(OLLIPTIC_OMP AND NOT MSVC)
  find_package(OpenMP QUIET)
  if(OpenMP_CXX_FOUND)
    message(STATUS "Olliptic: OpenMP enabled (${OpenMP_CXX_VERSION})")
    target_link_libraries(Olliptic PRIVATE OpenMP::OpenMP_CXX)
  else()
    message(WARNING "Olliptic: OpenMP not found; building the serial version "
                    "(the partial/color -sm modes require OpenMP)")
  endif()
endif()

# -----------------------------------------------------------------------------
# 优化选项 | optimization options
# -----------------------------------------------------------------------------

option(OLLIPTIC_NATIVE "Build with -march=native (the binary then only runs on this machine)" OFF)

if(NOT MSVC)
  if(OLLIPTIC_NATIVE)
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("-march=native" OLLIPTIC_HAVE_MARCH_NATIVE)
    if(OLLIPTIC_HAVE_MARCH_NATIVE)
      target_compile_options(Olliptic PRIVATE -march=native)
    else()
      message(STATUS "Olliptic: -march=native is not supported by this compiler; ignored")
    endif()
  endif()
endif()

# -----------------------------------------------------------------------------
# 产物输出到 exe/（与 makefile 版一致；Windows 上为 Olliptic.exe）
# the executable goes to exe/ (same as the makefile; Olliptic.exe on Windows)
# 多配置生成器（Visual Studio、Xcode）会附加配置子目录，这里统一拉平
# multi-config generators (Visual Studio, Xcode) add a per-config subdirectory;
# the output directories below keep a single flat layout
# -----------------------------------------------------------------------------

file(MAKE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/exe)

set_target_properties(Olliptic PROPERTIES
  OUTPUT_NAME "Olliptic"
  RUNTIME_OUTPUT_DIRECTORY                 ${CMAKE_CURRENT_SOURCE_DIR}/exe
  RUNTIME_OUTPUT_DIRECTORY_DEBUG           ${CMAKE_CURRENT_SOURCE_DIR}/exe
  RUNTIME_OUTPUT_DIRECTORY_RELEASE         ${CMAKE_CURRENT_SOURCE_DIR}/exe
  RUNTIME_OUTPUT_DIRECTORY_RELWITHDEBINFO  ${CMAKE_CURRENT_SOURCE_DIR}/exe
  RUNTIME_OUTPUT_DIRECTORY_MINSIZEREL      ${CMAKE_CURRENT_SOURCE_DIR}/exe
)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

# -----------------------------------------------------------------------------
# 链接选项 | linking options
# -----------------------------------------------------------------------------

if(UNIX)
  # Linux/macOS 的数学库 | the math library on Linux/macOS
  target_link_libraries(Olliptic PRIVATE m)
endif()

if(MINGW)
  # Windows(MinGW/MSYS2)：静态链接 C++ 运行库，避免缺少 libstdc++-6.dll / libgcc_s_*.dll
  # static C++ runtime so that libstdc++-6.dll / libgcc_s_*.dll are not required
  target_link_options(Olliptic PRIVATE -static)
endif()
