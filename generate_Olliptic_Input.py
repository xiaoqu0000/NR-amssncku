##################################################################
##
## 该文件生成 Olliptic 初值求解程序（多重网格 puncture 方法）的输入文件
## This file generates the input file for the Olliptic initial-data solver
## (multigrid puncture method, Pablo Galaviz, Phys.Rev.D 82, 024005 (2010))
## 小曲 | Xiao Qu
## 2026/10/21
##
##################################################################

import numpy
import os
import AMSS_NCKU_Input as input_data

##################################################################




##################################################################

## Olliptic 求解器的参数默认值（需要调整时改这里，无需改动 AMSS_NCKU_Input.py）
## Default parameters of the Olliptic solver (tune them here; no need to touch
## AMSS_NCKU_Input.py)
##
## 差分阶数与加密层数不单独设置：
## The finite-difference order and the refinement levels are not set separately:
##   - 差分阶数自动取与主程序演化相同的阶数（input_data.Finite_Diffenence_Method）
##     the difference order automatically follows the evolution order of the main program
##   - 加密层数直接取主程序的网格层数（input_data.grid_level）
##     the refinement levels simply equal the grid levels of the main program

Olliptic_Grid_Points   = 97       ## 各方向网格点数（合法值见 Olliptic/Olliptic_ID/pars/README.md，如 33/49/65/97...）     差分阶数的倍数+1
                                  ## number of grid points per direction (valid values, e.g. 33/49/65/97...)
Olliptic_Domain_Size   = "auto"   ## 求解域边长 L（域为 [-L/2, L/2]^3）；"auto" 表示自动取覆盖 ABE 全网格的尺寸（含 20% 余量）
                                  ## side length of the domain [-L/2, L/2]^3; "auto" covers the whole ABE grid (20% margin)
Olliptic_Tolerance     = 1.0e-9   ## 求解残差 L∞ 容差    residual L-inf tolerance
Olliptic_Smoother_Post = 24       ## V-cycle 每层后光滑次数  post-smoothing sweeps per level

Olliptic_Smooth_Mode   = "auto"       ## 求解模式（par 的 -sm）：auto = GPU 开则 cuda，否则 wavefront
                                  ## solver mode (-sm): auto = cuda when the GPU is on, else wavefront
Olliptic_OMP_Threads   = 0        ## GPU 版运行时的主机线程数；0 = 自动（min(8, 核数)）
                                  ## 注意：OMP 版的线程数取 AMSS_NCKU_Input.py 的 OMP_processes
                                  ## host threads of the GPU build; 0 = automatic
                                  ## (the OMP build uses OMP_processes from AMSS_NCKU_Input.py)

##################################################################

## Olliptic 运行时的线程数 | thread count of the Olliptic run
##   OMP 版（wavefront/partial/serial）：按主程序的 OMP_processes
##   GPU 版（cuda）：按 Olliptic_OMP_Threads（0 = 自动）
##   OMP build: OMP_processes; GPU build: Olliptic_OMP_Threads (0 = automatic)

def get_olliptic_threads():

    mode = Olliptic_Smooth_Mode

    if ( mode == "auto" ):
        if ( input_data.GPU_Calculation == "yes" ):
            mode = "cuda"
        else:
            mode = "wavefront"

    if ( mode != "cuda" ):
        return input_data.OMP_processes

    if ( Olliptic_OMP_Threads > 0 ):
        return Olliptic_OMP_Threads

    return min( 8, os.cpu_count() or 1 )

##################################################################




##################################################################

## 主程序差分阶数字符串到 Olliptic -O 数值的映射
## Mapping from the finite-difference order string of the main program to the
## Olliptic -O value

def get_Olliptic_difference_order():

    if ( input_data.Finite_Diffenence_Method == "2nd-order" ):
        return 2
    elif ( input_data.Finite_Diffenence_Method == "4th-order" ):
        return 4
    elif ( input_data.Finite_Diffenence_Method == "6th-order" ):
        return 6
    elif ( input_data.Finite_Diffenence_Method == "8th-order" ):
        return 8
    else:
        print( " Finite_Diffenence_Method 设置错误，无法映射到 Olliptic 的差分阶数！ " )
        print( " Invalid Finite_Diffenence_Method; cannot map it to the Olliptic difference order! " )
        exit( 1 )

##################################################################




##################################################################

## puncture_data 中包含每个黑洞的质量、位置、动量、自旋 | puncture_data contains the
## mass, position, momentum, and spin of each black hole
##   dimensionless_mass_BH[i]   ：第 i 个黑洞的 puncture 质量参数 | puncture mass parameter
##                                （与写入 AMSS-NCKU.input 的 BSSN::Mass[i] 同源，
##                                  保证 Olliptic 的共形因子分解与 ABE 的初值重构一致）
##   position_BH[i]             ：位置 (x,y,z)                | position
##   momentum_BH[i]             ：线动量 (Px,Py,Pz)           | linear momentum
##   angular_momentum_BH[i]     ：自旋角动量 (Sx,Sy,Sz) = m^2 χ | spin angular momentum
##
## setup_data 中包含网格域信息（由 setup.setup 计算得到）| setup_data contains the
## domain information of the grid (computed by setup.setup)
##   当 Olliptic_Domain_Size = "auto" 时，用它计算覆盖 ABE 全网格所需的求解域尺寸
##   When Olliptic_Domain_Size = "auto", it is used to compute the solver domain size
##   that covers the whole ABE grid

def generate_AMSSNCKU_Olliptic_input( input_language, puncture_data, setup_data,
                                      file_path=None, mass_override=None,
                                      io_zcode=True, output_name="Olliptic_output" ):

    ## 质量：默认取 puncture 数据；反解裸质量时可显式覆盖
    ## masses: taken from the puncture data by default, or overridden explicitly
    ## (used by the bare-mass inversion, which calls this generator repeatedly)
    if ( mass_override is None ):
        mass = puncture_data.dimensionless_mass_BH
    else:
        mass = mass_override

    ## 输出文件路径（默认 File_directory/AMSS-NCKU-Olliptic.input）
    ## output file path (default: File_directory/AMSS-NCKU-Olliptic.input)
    if ( file_path is None ):
        file_path = os.path.join(input_data.File_directory, "AMSS-NCKU-Olliptic.input")

    ## 差分阶数与主程序一致 | the difference order follows the main program
    Olliptic_difference_order  = get_Olliptic_difference_order()
    ## 加密层数与主程序网格层数一致 | the refinement levels equal the grid levels
    Olliptic_refinement_levels = input_data.grid_level

    ## Olliptic 的求解域边长 | The side length of the Olliptic solver domain
    ## Olliptic 的域是以原点为中心的立方体 [-L/2, L/2]^3，必须覆盖 ABE 的全部网格坐标
    ## The Olliptic domain is a cube [-L/2, L/2]^3 centered at the origin; it must cover
    ## all grid coordinates of ABE (otherwise Olliptic aborts with "grid bigger than
    ## Olliptic grid")

    if ( Olliptic_Domain_Size == "auto" ):

        if ( input_data.basic_grid_set == "Shell-Patch" ):
            ## Shell-Patch 网格的球壳部分延伸到 largest_box_xyz_max 之外 | For Shell-Patch
            ## grids the shell part extends beyond largest_box_xyz_max
            half_width = setup_data.maximal_domain_size_shellpatch
        else:
            half_width = max( numpy.max(setup_data.maximal_domain_size_static_x), numpy.max(setup_data.maximal_domain_size_static_y), numpy.max(setup_data.maximal_domain_size_static_z),
                             -numpy.min(setup_data.maximal_domain_size_static_x), -numpy.min(setup_data.maximal_domain_size_static_y), -numpy.min(setup_data.maximal_domain_size_static_z) )

        ## 乘 1.2 的安全余量，并向上取整到整数，便于复现 | A 20% safety margin, rounded
        ## up to an integer for reproducibility
        Olliptic_domain_size = numpy.ceil( 2.0 * half_width * 1.2 )
    else:
        Olliptic_domain_size = Olliptic_Domain_Size

    ## Olliptic 的输入文件为纯文本参数文件（每行一个 "-选项 值"，# 后为注释）
    ## The Olliptic input is a plain text parameter file (one "-option value" per
    ## line, '#' comments); see AMSS_NCKU_source/Olliptic/Olliptic_ID/pars/README.md

    file1 = open( file_path, "w")

    print( "# Olliptic 参数文件：由 AMSS-NCKU Python 接口自动生成（初值方法 Olliptic-NPuncture）", file=file1 )
    print( "# Olliptic parameter file: automatically generated by the AMSS-NCKU Python interface", file=file1 )
    print( "# 用法 | Usage: ./Olliptic -i Ollipticinput.par", file=file1 )
    print( file=file1 )

    print( "# ---- 求解问题 | problem ----", file=file1 )
    print( "-eq Punctures", file=file1 )
    print( "-B Robin", file=file1 )
    print( "-NumBH", input_data.puncture_number, file=file1 )

    for i in range(input_data.puncture_number):
        print( f"-bhmp{i+1}", mass[i],                                  file=file1 )
        print( f"-bhx{i+1}",  puncture_data.position_BH[i,0],          file=file1 )
        print( f"-bhy{i+1}",  puncture_data.position_BH[i,1],          file=file1 )
        print( f"-bhz{i+1}",  puncture_data.position_BH[i,2],          file=file1 )
        print( f"-bhpx{i+1}", puncture_data.momentum_BH[i,0],          file=file1 )
        print( f"-bhpy{i+1}", puncture_data.momentum_BH[i,1],          file=file1 )
        print( f"-bhpz{i+1}", puncture_data.momentum_BH[i,2],          file=file1 )
        print( f"-bhsx{i+1}", puncture_data.angular_momentum_BH[i,0],  file=file1 )
        print( f"-bhsy{i+1}", puncture_data.angular_momentum_BH[i,1],  file=file1 )
        print( f"-bhsz{i+1}", puncture_data.angular_momentum_BH[i,2],  file=file1 )

    print( file=file1 )
    print( "# ---- 网格与求解器 | grid and solver ----", file=file1 )
    print( "# 差分阶数与主程序演化一致，加密层数与主程序网格层数一致",               file=file1 )
    print( "# the difference order follows the main program; the refinement levels equal the ABE grid levels", file=file1 )
    print( "-N",   Olliptic_Grid_Points,          file=file1 )
    print( "-O",   Olliptic_difference_order,     file=file1 )
    print( "-l",   Olliptic_refinement_levels,    file=file1 )
    print( "-L",   Olliptic_domain_size,          file=file1 )
    print( "-s",   Olliptic_Tolerance,            file=file1 )
    print( "-nu2", Olliptic_Smoother_Post,        file=file1 )
    if ( Olliptic_Smooth_Mode == "auto" ):
        if ( input_data.GPU_Calculation == "yes" ):
            olliptic_smooth_mode_effective = "cuda"
        else:
            olliptic_smooth_mode_effective = "wavefront"
    else:
        olliptic_smooth_mode_effective = Olliptic_Smooth_Mode

    if ( olliptic_smooth_mode_effective != "serial" ):
        ## 非默认模式才写 -sm | write -sm only for non-default modes
        print( "-sm",  olliptic_smooth_mode_effective, file=file1 )
    print( file=file1 )

    print( "# ---- 输出 | output ----", file=file1 )
    print( f"-o {output_name}", file=file1 )
    if ( io_zcode ):
        print( "# -ioZ/-iof 把解 u 插值到 ABE 第一遍运行导出的网格坐标文件 Lev*.mgid 上，", file=file1 )
        print( "# 生成 Lev*.mgid_m 供 ABE 第二遍运行读入 | interpolate u onto the ABE grid", file=file1 )
        print( "# coordinate files Lev*.mgid dumped by the first ABE pass, producing", file=file1 )
        print( "# Lev*.mgid_m files read in by the second ABE pass", file=file1 )
        print( "-ioZ yes",           file=file1 )
        print( "-iof Lev",           file=file1 )

    file1.close()

    return

##################################################################
