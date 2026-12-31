# AMSS-NCKU 编译器与 nvcc 自动检索 | Compiler / nvcc auto-detection
# 必须在 project() 之前 include。用户显式指定（-DCMAKE_*_COMPILER 或
# CXX/FC/CUDACXX 环境变量）时跳过检索；否则按 AMSS_TOOLCHAIN（auto/gnu/intel，
# 默认 auto 且 Intel 优先）选定裸编译器（MPI 交由 find_package(MPI) 解析）。

set(AMSS_TOOLCHAIN "auto" CACHE STRING "CPU toolchain selection: auto (prefer Intel when on PATH), gnu, intel")
option(AMSS_INTEL_XHOST "Use -xHost (host-tuned codegen) for the Intel Fortran flags" OFF)

#------------------------------------------------------------------------------
## CPU 编译器（C++ + Fortran）
#------------------------------------------------------------------------------

macro(amssncku_select_cpu_toolchain)

  if(DEFINED CMAKE_CXX_COMPILER OR DEFINED CMAKE_Fortran_COMPILER
     OR DEFINED ENV{CXX} OR DEFINED ENV{FC})
    message(STATUS "AMSS-NCKU: CXX/FC compilers explicitly set by the user; skipping toolchain auto-detection")
  else()

    # 用裸编译器（icpx/ifx、g++/gfortran）而非 MPI wrapper，MPI 由 find_package(MPI) 解析
    find_program(AMSS_INTEL_CXX_BIN icpx)
    find_program(AMSS_INTEL_FC_BIN  ifx)
    find_program(AMSS_GNU_CXX_BIN c++)
    find_program(AMSS_GNU_FC_BIN  gfortran)

    set(_amss_choice "")
    if(AMSS_TOOLCHAIN STREQUAL "intel" OR AMSS_TOOLCHAIN STREQUAL "gnu")
      set(_amss_choice "${AMSS_TOOLCHAIN}")
    elseif(AMSS_TOOLCHAIN STREQUAL "auto")
      if(AMSS_INTEL_CXX_BIN AND AMSS_INTEL_FC_BIN)
        set(_amss_choice "intel")
      elseif(AMSS_GNU_CXX_BIN AND AMSS_GNU_FC_BIN)
        set(_amss_choice "gnu")
      endif()
    else()
      message(FATAL_ERROR "AMSS_TOOLCHAIN must be auto, gnu or intel (got '${AMSS_TOOLCHAIN}')")
    endif()

    if(_amss_choice STREQUAL "intel")
      if(NOT (AMSS_INTEL_CXX_BIN AND AMSS_INTEL_FC_BIN))
        message(FATAL_ERROR
          "AMSS_TOOLCHAIN=intel but icpx/ifx were not found on PATH.\n"
          "Activate Intel oneAPI first (e.g. 'source /opt/intel/oneapi/setvars.sh'), "
          "or use -DAMSS_TOOLCHAIN=auto/gnu.")
      endif()
      set(CMAKE_CXX_COMPILER      "${AMSS_INTEL_CXX_BIN}")
      set(CMAKE_Fortran_COMPILER  "${AMSS_INTEL_FC_BIN}")
      message(STATUS "AMSS-NCKU: toolchain = Intel (${AMSS_INTEL_CXX_BIN})")
    elseif(_amss_choice STREQUAL "gnu")
      if(NOT (AMSS_GNU_CXX_BIN AND AMSS_GNU_FC_BIN))
        message(FATAL_ERROR
          "AMSS_TOOLCHAIN=gnu but g++/gfortran were not found on PATH.\n"
          "Install a GNU toolchain (e.g. 'sudo apt-get install build-essential gfortran') "
          "or set the compilers explicitly.")
      endif()
      set(CMAKE_CXX_COMPILER      "${AMSS_GNU_CXX_BIN}")
      set(CMAKE_Fortran_COMPILER  "${AMSS_GNU_FC_BIN}")
      message(STATUS "AMSS-NCKU: toolchain = GNU (${AMSS_GNU_CXX_BIN})")
    else()
      message(STATUS "AMSS-NCKU: no supported toolchain detected; falling back to the CMake default compilers")
    endif()

    unset(_amss_choice)

  endif()

endmacro()

#------------------------------------------------------------------------------
## nvcc 检索（仅 GPU 源码树）：CUDA_HOME/CUDA_PATH -> /usr/local/cuda-*（新到旧）
## -> /usr/local/cuda -> /opt/cuda* -> PATH，依次验证后选定（>= 11.0）
#------------------------------------------------------------------------------

macro(amssncku_find_cuda)

  if(DEFINED CMAKE_CUDA_COMPILER OR DEFINED ENV{CUDACXX} OR DEFINED ENV{NVCC})
    message(STATUS "AMSS-NCKU: CUDA compiler explicitly set by the user; skipping nvcc auto-detection")
  else()

    set(_nvcc_cands "")

    foreach(_e CUDA_HOME CUDA_PATH)
      if(DEFINED ENV{${_e}})
        list(APPEND _nvcc_cands "$ENV{${_e}}/bin/nvcc")
      endif()
    endforeach()

    file(GLOB _cuda_dirs LIST_DIRECTORIES TRUE "/usr/local/cuda-*")
    set(_ver_list "")
    foreach(_d ${_cuda_dirs})
      if(EXISTS "${_d}/bin/nvcc" AND _d MATCHES "cuda-([0-9]+\\.[0-9]+)$")
        list(APPEND _ver_list "${CMAKE_MATCH_1}")
      endif()
    endforeach()
    if(_ver_list)
      list(SORT _ver_list COMPARE NATURAL ORDER DESCENDING)
      foreach(_v ${_ver_list})
        list(APPEND _nvcc_cands "/usr/local/cuda-${_v}/bin/nvcc")
      endforeach()
    endif()

    list(APPEND _nvcc_cands
      "/usr/local/cuda/bin/nvcc"
      "/opt/cuda/bin/nvcc")
    file(GLOB _opt_cuda_dirs LIST_DIRECTORIES TRUE "/opt/cuda-*")
    foreach(_d ${_opt_cuda_dirs})
      if(EXISTS "${_d}/bin/nvcc")
        list(APPEND _nvcc_cands "${_d}/bin/nvcc")
      endif()
    endforeach()

    find_program(_nvcc_from_path nvcc)
    if(_nvcc_from_path)
      list(APPEND _nvcc_cands "${_nvcc_from_path}")
    endif()

    set(_nvcc_chosen "")
    foreach(_c ${_nvcc_cands})
      if(NOT EXISTS "${_c}")
        continue()
      endif()
      execute_process(COMMAND "${_c}" --version
                      OUTPUT_VARIABLE _nvcc_ver_out
                      ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE
                      RESULT_VARIABLE _nvcc_rc)
      if(NOT _nvcc_rc EQUAL 0)
        continue()
      endif()
      string(REGEX MATCH "release ([0-9]+)\\.([0-9]+)" _m "${_nvcc_ver_out}")
      if(NOT _m)
        continue()
      endif()
      set(_v_major ${CMAKE_MATCH_1})
      set(_v_minor ${CMAKE_MATCH_2})
      if(_v_major LESS 11)
        message(STATUS "AMSS-NCKU: skipping CUDA ${_v_major}.${_v_minor} at ${_c} (too old, need >= 11.0)")
        continue()
      endif()
      set(_nvcc_chosen "${_c}")
      set(_nvcc_major "${_v_major}")
      set(_nvcc_minor "${_v_minor}")
      break()
    endforeach()

    if(NOT _nvcc_chosen)
      message(FATAL_ERROR
        "No usable nvcc (>= 11.0) was found.\n"
        "Install the CUDA Toolkit (e.g. under /usr/local/cuda-*) or set "
        "-DCMAKE_CUDA_COMPILER=/path/to/nvcc (or the CUDACXX environment variable).")
    endif()

    set(CMAKE_CUDA_COMPILER "${_nvcc_chosen}")
    message(STATUS "AMSS-NCKU: nvcc ${_nvcc_major}.${_nvcc_minor} selected at ${_nvcc_chosen}")

    # 老 nvcc 配新 g++ 会编不过，超限时自动固定到机器上较老的 g++
    if(NOT DEFINED CMAKE_CUDA_HOST_COMPILER AND NOT DEFINED ENV{CUDAHOSTCXX})
      set(_max_gcc 11)
      if(_nvcc_major GREATER_EQUAL 13)
        set(_max_gcc 14)
      elseif(_nvcc_major EQUAL 12 AND _nvcc_minor GREATER_EQUAL 4)
        set(_max_gcc 13)
      elseif(_nvcc_major EQUAL 12)
        set(_max_gcc 12)
      elseif(_nvcc_major EQUAL 11 AND _nvcc_minor GREATER_EQUAL 8)
        set(_max_gcc 12)
      endif()

      set(_gcc_major "")
      find_program(_gcc_bin gcc)
      if(_gcc_bin)
        execute_process(COMMAND "${_gcc_bin}" -dumpversion
                        OUTPUT_VARIABLE _gcc_ver OUTPUT_STRIP_TRAILING_WHITESPACE
                        RESULT_VARIABLE _gcc_rc OUTPUT_QUIET)
        if(_gcc_rc EQUAL 0 AND _gcc_ver MATCHES "^([0-9]+)")
          set(_gcc_major "${CMAKE_MATCH_1}")
        endif()
      endif()

      if(_gcc_major AND _gcc_major GREATER _max_gcc)
        if(EXISTS "/usr/bin/g++-${_max_gcc}")
          set(CMAKE_CUDA_HOST_COMPILER "/usr/bin/g++-${_max_gcc}")
          message(STATUS "AMSS-NCKU: pinning CUDA host compiler to g++-${_max_gcc} (default gcc ${_gcc_major} too new for CUDA ${_nvcc_major}.${_nvcc_minor})")
        else()
          message(WARNING
            "Default gcc ${_gcc_major} may be too new for CUDA ${_nvcc_major}.${_nvcc_minor} "
            "(supported up to gcc ${_max_gcc}) and g++-${_max_gcc} was not found. "
            "If the CUDA compiler identification fails, install an older g++ or set "
            "-DCMAKE_CUDA_HOST_COMPILER=/path/to/g++ manually.")
        endif()
      endif()
    endif()

    unset(_nvcc_cands)
    unset(_nvcc_chosen)
    unset(_cuda_dirs)
    unset(_ver_list)

  endif()

endmacro()
