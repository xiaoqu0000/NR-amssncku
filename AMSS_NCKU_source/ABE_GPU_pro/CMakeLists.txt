# AMSS-NCKU GPU pro 版（ABEGPU）的 CMake 构建 | CMake build for the GPU solver ABEGPU
# cmake -S . -B build && cmake --build build --target ABEGPU -j8

cmake_minimum_required(VERSION 3.18)

# 编译器与 nvcc 自动检索，必须在 project() 之前执行
list(APPEND CMAKE_MODULE_PATH
  "${CMAKE_CURRENT_SOURCE_DIR}/../cmake"
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# 合并 ../ABE_common（根层）与 ../AHF_common（AHF/）中本地缺失的公共源码
foreach(_amss_cdir ABE_common AHF_common)
  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../${_amss_cdir}")
    if(_amss_cdir STREQUAL "AHF_common")
      set(_amss_prefix "AHF")
    else()
      set(_amss_prefix "")
    endif()
    ## 子文件夹(write_file、initial_data 等)是仓库内的分类,合并时平铺到编译树根层
    ## subfolders (write_file, initial_data, ...) are a repository-side
    ## grouping only; their files are flattened onto the compile-tree root
    file(GLOB _amss_files
         "${CMAKE_CURRENT_SOURCE_DIR}/../${_amss_cdir}/*"
         "${CMAKE_CURRENT_SOURCE_DIR}/../${_amss_cdir}/*/*")
    foreach(_cf ${_amss_files})
      if(NOT IS_DIRECTORY "${_cf}")
        get_filename_component(_amss_bn "${_cf}" NAME)
        set(_amss_dst_dir "${CMAKE_CURRENT_SOURCE_DIR}")
        if(_amss_prefix)
          string(APPEND _amss_dst_dir "/${_amss_prefix}")
        endif()
        if(NOT EXISTS "${_amss_dst_dir}/${_amss_bn}")
          file(MAKE_DIRECTORY "${_amss_dst_dir}")
          message(STATUS "AMSS-NCKU: merging common source ${_amss_cdir}/${_amss_bn} -> ${_amss_prefix}/")
          file(COPY "${_cf}" DESTINATION "${_amss_dst_dir}")
        endif()
      endif()
    endforeach()
    unset(_amss_files)
    unset(_cf)
    unset(_amss_bn)
    unset(_amss_dst_dir)
    unset(_amss_prefix)
  endif()
endforeach()
unset(_amss_cdir)

include(amssncku_toolchain)
amssncku_select_cpu_toolchain()
amssncku_find_cuda()

## find_package(HDF5) 的 try_compile 探针是 .c 文件，project() 须启用 C 语言，否则配置中止
## find_package(HDF5) try_compiles a .c probe, so C must be enabled here or configure aborts
project(AMSS_GPU_PRO LANGUAGES C CXX Fortran CUDA)

include(amssncku_common RESULT_VARIABLE _amss_common)
if(NOT _amss_common)
  message(FATAL_ERROR
    "amssncku_common.cmake not found. Copy AMSS_NCKU_source/cmake to "
    "<source-tree>/cmake (the Python driver does this automatically).")
endif()

## 对应 make AHF_STRICT_FP=1（默认关闭以提速；用于与旧构建逐位对齐）
option(AMSS_AHF_STRICT_FP "Strict FP flags for the AHF_GPU kernels (--fmad=false etc.)" OFF)

#------------------------------------------------------------------------------
## 源文件清单（与 makefile 的 C++FILES_GPU / F90FILES / AHFDOBJS / CUDAFILES 对应）
#------------------------------------------------------------------------------

set(CXX_SRC
  ABE.C Ansorg.C Block.C misc.C monitor.C Parallel.C MPatch.C var.C
  cgh.C surface_integral.C ShellPatch.C
  bssnEScalar_class.C perf.C Z4c_class.C NullShellPatch.C
  bssnEM_gpu_class.C cpbc_util.C z4c_rhs_point.C checkpoint.C
  Parallel_bam.C scalar_class.C transpbh.C NullShellPatch2.C
  NullShellPatch2_Evo.C
  bssn_gpu_class.C bssn_step_gpu.C bssn_macro.C writefile_f.C
  bssnEScalar_gpu_class.C bssnEScalar_step_gpu.C
  Z4c_step_gpu.C Z4c_gpu_class.C
  Parallel_GPU.cpp helper.cpp ShellPatch_GPU.cpp
  dump_3d.C write_vtk.C write_hdf5.C)

set(F90_SRC
  enforce_algebra.f90 fmisc.f90 initial_puncture.f90 prolongrestrict.f90
  prolongrestrict_cell.f90 prolongrestrict_vertex.f90
  rungekutta4_rout.f90 bssn_rhs.f90 diff_new.f90 kodiss.f90 kodiss_sh.f90
  lopsidediff.f90 sommerfeld_rout.f90 getnp4.f90 diff_new_sh.f90
  shellfunctions.f90 bssn_rhs_ss.f90 Set_Rho_ADM.f90
  getnp4EScalar.f90 bssnEScalar_rhs.f90 bssn_constraint.f90 ricci_gamma.f90
  fadmquantites_bssn.f90 Z4c_rhs.f90 Z4c_rhs_ss.f90 point_diff_new_sh.f90
  cpbc.f90 getnp4old.f90 NullEvol.f90 initial_null.f90 initial_maxwell.f90
  getnpem2.f90 empart.f90 NullNews.f90 fourdcurvature.f90
  bssn2adm.f90 adm_constraint.f90 adm_ricci_gamma.f90
  scalar_rhs.f90 initial_scalar.f90 NullEvol2.f90 initial_null2.f90
  NullNews2.f90 tool_f.f90)

set(F77_SRC zbesh.for)

## AHF 部分：AHF/*.C + AHF_GPU 中的 host 端 .C 文件
amssncku_collect_ahf_sources()
list(APPEND CXX_SRC
  AHF_GPU/ahf_gpu.C
  AHF_GPU/ahf_ordered_plan.C
  AHF_GPU/ahf_diagnostics_plan.C)

set(CUDA_SRC
  fmisc_gpu.cu bssn_rhs_gpu.cu bssn_rhs_ss_gpu.cu bssnEScalar_rhs_gpu.cu
  Z4c_rhs_gpu.cu Z4c_rhs_ss_gpu.cu bssn_constraint_gpu.cu
  prolongrestrict_cell_gpu.cu prolongrestrict_vertex_gpu.cu
  gpu_manager.cu enforce_algebra_gpu.cu sommerfeld_rout_gpu.cu
  rungekutta4_rout_gpu.cu fadmquantites_bssn_gpu.cu MPatch_gpu.cu
  ShellPatch_gpu.cu surface_integral_gpu.cu getnp4_gpu.cu
  diff_new_sh_gpu.cu cpbc_gpu.cu ricci_gamma_gpu.cu getnp4EScalar_gpu.cu
  getnpem2_gpu.cu empart_gpu.cu adm_ricci_gamma_gpu.cu
  adm_constraint_gpu.cu fourdcurvature_gpu.cu Set_Rho_ADM_gpu.cu
  AHF_GPU/ahf_derivatives_gpu.cu AHF_GPU/ahf_sampling_gpu.cu
  AHF_GPU/ahf_surface_gpu.cu AHF_GPU/ahf_ilucg_gpu.cu
  AHF_GPU/ahf_ordered_csr.cu AHF_GPU/ahf_newton_gpu.cu
  AHF_GPU/ahf_diagnostics_gpu.cu)

#------------------------------------------------------------------------------
## 主程序 ABEGPU | main GPU solver
#------------------------------------------------------------------------------

add_executable(ABEGPU ${CXX_SRC} ${F90_SRC} ${F77_SRC} ${AHF_SRC} ${CUDA_SRC})
amssncku_setup_target(ABEGPU)
amssncku_setup_cuda_target(ABEGPU)

## makefile 里 ShellPatch_gpu.o 单独加 -rdc=true；CMake 侧整个目标已启用
## CUDA_SEPARABLE_COMPILATION（全部 -rdc=true + 自动 device link），已覆盖。

target_link_libraries(ABEGPU PRIVATE CUDA::cusparse CUDA::cusolver)

## write_hdf5.C 的 HDF5,优先串行版(与 makefile.inc 的 HDF5_LIB 对应)
## HDF5 for write_hdf5.C, serial flavor preferred (matches HDF5_LIB in makefile.inc)
set(HDF5_PREFER_PARALLEL OFF)
find_package(HDF5 COMPONENTS C)
if(NOT HDF5_FOUND)
  ## Debian/Ubuntu 兜底:手动定位 hdf5 目录,serial 优先 | manual fallback, serial first
  find_path(HDF5_C_INCLUDE_DIR hdf5.h
    PATHS /usr/include/hdf5/serial /usr/include/hdf5/openmpi)
  find_library(HDF5_hdf5_LIBRARY_RELEASE NAMES hdf5_serial
    PATHS /usr/lib/x86_64-linux-gnu/hdf5/serial /usr/lib64/hdf5/serial /usr/lib/hdf5/serial)
  if(NOT HDF5_hdf5_LIBRARY_RELEASE)
    find_library(HDF5_hdf5_LIBRARY_RELEASE NAMES hdf5
      PATHS /usr/lib/x86_64-linux-gnu/hdf5/openmpi /usr/lib64/hdf5/openmpi /usr/lib/hdf5/openmpi
            /usr/local/lib /usr/lib)
  endif()
  mark_as_advanced(HDF5_C_INCLUDE_DIR HDF5_hdf5_LIBRARY_RELEASE)
  if(HDF5_C_INCLUDE_DIR AND HDF5_hdf5_LIBRARY_RELEASE)
    set(HDF5_C_INCLUDE_DIRS ${HDF5_C_INCLUDE_DIR})
    set(HDF5_C_LIBRARIES ${HDF5_hdf5_LIBRARY_RELEASE})
    set(HDF5_FOUND TRUE)
    message(STATUS "AMSS-NCKU: HDF5 found via Debian-layout fallback at ${HDF5_hdf5_LIBRARY_RELEASE}")
  endif()
endif()
find_package(ZLIB)
if(HDF5_FOUND)
  target_include_directories(ABEGPU PRIVATE ${HDF5_C_INCLUDE_DIRS})
  target_link_libraries(ABEGPU PRIVATE ${HDF5_C_LIBRARIES} ${ZLIB_LIBRARIES} ${CMAKE_DL_LIBS})
else()
  message(FATAL_ERROR "HDF5 not found (needed by write_hdf5.C). Install libhdf5-dev (serial, preferred) or libhdf5-openmpi-dev.")
endif()

## AHF 严格浮点开关 | strict FP for AHF kernels（对应 AHF_STRICT_FP=1）
if(AMSS_AHF_STRICT_FP)
  set(_strict_cuda
    AHF_GPU/ahf_sampling_gpu.cu AHF_GPU/ahf_surface_gpu.cu
    AHF_GPU/ahf_ilucg_gpu.cu AHF_GPU/ahf_ordered_csr.cu
    AHF_GPU/ahf_newton_gpu.cu AHF_GPU/ahf_diagnostics_gpu.cu)
  foreach(_f ${_strict_cuda})
    set_source_files_properties(${_f} PROPERTIES COMPILE_OPTIONS
      "--fmad=false;--prec-div=true;--prec-sqrt=true;-Xcompiler=-ffp-contract=off,-fno-fast-math")
  endforeach()
  set_source_files_properties(
    AHF_GPU/ahf_gpu.C AHF_GPU/ahf_ordered_plan.C AHF_GPU/ahf_diagnostics_plan.C
    PROPERTIES COMPILE_OPTIONS "-ffp-contract=off;-fno-fast-math")
endif()

#------------------------------------------------------------------------------
## TwoPunctureABE 与 PNOrbit（由 Python 驱动拷入；手动编译时自动跳过）
#------------------------------------------------------------------------------

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/TwoPuncture_OMP/TwoPunctureABE.C")
  add_executable(TwoPunctureABE
    TwoPuncture_OMP/TwoPunctureABE.C
    TwoPuncture_OMP/TwoPunctures.C)
  amssncku_setup_target(TwoPunctureABE)
  target_include_directories(TwoPunctureABE PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/TwoPuncture_OMP)
endif()

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/PN_Orbit/PN_orbit.C")
  add_executable(PNOrbit
    PN_Orbit/PN_orbit.C
    PN_Orbit/misc.C
    PN_Orbit/lagpolint.f90)
  amssncku_setup_target(PNOrbit)
  target_include_directories(PNOrbit PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/PN_Orbit)
endif()

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/PN_Orbit/PN_orbit_eccentric.C")
  add_executable(PNOrbitEcc
    PN_Orbit/PN_orbit_eccentric.C)
  amssncku_setup_target(PNOrbitEcc)
  target_include_directories(PNOrbitEcc PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/PN_Orbit)
endif()
