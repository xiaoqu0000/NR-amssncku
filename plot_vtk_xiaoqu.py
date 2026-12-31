#################################################
##
## 这个文件用来读取 AMSS-NCKU 输出的 VTK 格式二进制数据并画图
## This file reads and plots the VTK-format binary data output by AMSS-NCKU
##
## VTK 文件由 ABE_common/write_vtk.C 生成:每个网格(LevXX-YY)每个输出时刻
## 一个 .vtk 文件,内含该网格的全部变量(VTK legacy 格式,float64 大端)。
## The VTK files are produced by ABE_common/write_vtk.C: one .vtk file per
## grid (LevXX-YY) per dump time, holding all variables of that grid
## (legacy VTK format, float64 big-endian).
##
## 解析使用纯 numpy,不依赖 pyvista/vtk 等额外软件包;画图核心复用
## plot_binary_data.py 的 get_data_xy/xz/yz,图风格与 C-bin 画图完全一致。
## Parsing uses plain numpy (no extra packages such as pyvista/vtk); the
## plotting core reuses get_data_xy/xz/yz from plot_binary_data.py, so the
## figure style matches the C-bin plots exactly.
##
#################################################

import os
import re
import glob
import multiprocessing                            ## 导入 multiprocessing 包进行多进程并行画图 | Import the multiprocessing package for parallel plotting

import numpy                                      ## 导入 numpy 包进行数组的操作 | Import the numpy package for array operations

import plot_binary_data
import AMSS_NCKU_Input as input_data

#########################################################################################

## 解析一个 legacy VTK 文件 | Parse one legacy VTK file
## 返回 (time, [nx,ny,nz], Rmin, Rmax, {变量名: 一维 native double 数组})
## Returns (time, [nx,ny,nz], Rmin, Rmax, {varname: 1-D native double array})

def read_vtk_file( filename ):

    with open( filename, 'rb' ) as file:
        buf = file.read()

    pos = 0

    ## 读一行文本(到下一个换行符)| Read one text line (up to the next newline)
    def readline():
        nonlocal pos
        end = buf.index( b'\n', pos )
        line = buf[pos:end]
        pos = end + 1
        return line.decode('ascii', 'replace').strip()

    if ( not readline().startswith("# vtk DataFile") ):
        raise RuntimeError( "read_vtk_file: not a VTK legacy file: " + filename )

    ## 文件头第二行写着物理时间 "AMSS-NCKU dump: t = ..." | The second header line carries the physical time
    title  = readline()
    fmt    = readline()
    if ( fmt != "BINARY" ):
        raise RuntimeError( "read_vtk_file: only BINARY VTK files are supported: " + filename )

    matched = re.search( r"t\s*=\s*([-+0-9.eE]+)", title )
    physical_time = float( matched.group(1) ) if matched else 0.0

    time  = physical_time
    nx, ny, nz = 1, 1, 1
    coords = { "X": None, "Y": None, "Z": None }
    variables = {}

    ## 逐段解析:文本行说明下一段的内容,二进制段按字节数精确读取
    ## Parse section by section: text lines describe the next section, binary
    ## sections are read by exact byte counts.
    npts = None
    while ( pos < len(buf) ):

        line = readline()

        ## 二进制数据段之后补的空行,直接跳过 | Skip the blank separators after binary sections
        if ( line == "" ):
            continue

        matched = re.match( r"DIMENSIONS\s+(\d+)\s+(\d+)\s+(\d+)", line )
        if ( matched ):
            nx, ny, nz = ( int(matched.group(i)) for i in (1, 2, 3) )
            continue

        matched = re.match( r"([XYZ])_COORDINATES\s+(\d+)\s+double", line )
        if ( matched ):
            axis = matched.group(1)
            count = int( matched.group(2) )
            coords[axis] = numpy.frombuffer( buf, dtype='>f8', count=count, offset=pos ).astype( numpy.float64 )
            pos += 8 * count
            continue

        matched = re.match( r"POINT_DATA\s+(\d+)", line )
        if ( matched ):
            npts = int( matched.group(1) )
            continue

        matched = re.match( r"SCALARS\s+(\S+)\s+double", line )
        if ( matched ):
            varname = matched.group(1)
            if ( readline() != "LOOKUP_TABLE default" ):
                raise RuntimeError( "read_vtk_file: unexpected line after SCALARS in " + filename )
            count = npts if npts is not None else nx*ny*nz
            variables[varname] = numpy.frombuffer( buf, dtype='>f8', count=count, offset=pos ).astype( numpy.float64 )
            pos += 8 * count
            continue

        if ( line.startswith("DATASET") or line.startswith("FIELD") ):
            continue

        raise RuntimeError( "read_vtk_file: unrecognized line '" + line + "' in " + filename )

    Rmin = [ float(coords["X"][0]), float(coords["Y"][0]), float(coords["Z"][0]) ]
    Rmax = [ float(coords["X"][-1]), float(coords["Y"][-1]), float(coords["Z"][-1]) ]

    return time, [nx, ny, nz], Rmin, Rmax, variables

#########################################################################################

## 对一个 VTK 文件中的所有变量画图 | Plot all variables of one VTK file
## 画图核心(截面选择、对数/线性、图风格)与 C-bin 画图共用同一套函数
## The plotting core (plane selection, log/linear, figure style) is shared
## with the C-bin plotting.

def plot_vtk_data( input_language, filename, binary_outdir, figure_outdir ):

    filename_original = os.path.join( binary_outdir, filename )

    if ( input_language == "Chinese" ):
        print( " 正在读取 VTK 数据文件 = ", filename )
    elif ( input_language == "English" ):
        print( " reading VTK data file = ", filename )

    time, N, Rmin, Rmax, variables = read_vtk_file( filename_original )

    ## 与 C-bin 的图标题保持一致(如 "Lev00-00_gxx0"),使变量名识别、
    ## 对数设定等辅助函数照常工作 | Keep the figure titles identical to the
    ## C-bin ones (e.g. "Lev00-00_gxx0") so the variable-name helpers work
    groupname = re.sub( r"_\d{5}$", "", filename.replace(".vtk", "") )

    for varname in sorted( variables ):

        data_reshape = variables[varname].reshape( (N[2], N[1], N[0]) )  # (nz, ny, nx),x 最快 | x fastest
        ## 只传裸变量名(如 "gxx0"),与 C-bin 分支一致,使 get_variable_*
        ## 的锚定正则/startswith 能解析出数学符号;网格信息已在目录路径中
        ## | pass the bare variable name (e.g. "gxx0"), exactly as the
        ## C-bin branch, so the anchored regexes resolve the math symbols
        figure_title_new = varname

        if ( input_language == "Chinese" ):
            print( " 画图: ", figure_title_new, " t = ", time )
        elif ( input_language == "English" ):
            print( " plotting: ", figure_title_new, " t = ", time )

        figure_outdir_xy = os.path.join( figure_outdir, "XY plot" )
        figure_outdir_xz = os.path.join( figure_outdir, "XZ plot" )
        figure_outdir_yz = os.path.join( figure_outdir, "YZ plot" )

        if ( input_data.plot_binary_data_set == "xy-xz-yz-plot" ):
            plot_binary_data.get_data_xy( Rmin, Rmax, N, data_reshape, time, figure_title_new, figure_outdir_xy )
            plot_binary_data.get_data_xz( Rmin, Rmax, N, data_reshape, time, figure_title_new, figure_outdir_xz )
            plot_binary_data.get_data_yz( Rmin, Rmax, N, data_reshape, time, figure_title_new, figure_outdir_yz )
        elif ( input_data.plot_binary_data_set == "xy-plot" ):
            plot_binary_data.get_data_xy( Rmin, Rmax, N, data_reshape, time, figure_title_new, figure_outdir_xy )
        elif ( input_data.plot_binary_data_set == "xz-plot" ):
            plot_binary_data.get_data_xz( Rmin, Rmax, N, data_reshape, time, figure_title_new, figure_outdir_xz )
        elif ( input_data.plot_binary_data_set == "yz-plot" ):
            plot_binary_data.get_data_yz( Rmin, Rmax, N, data_reshape, time, figure_title_new, figure_outdir_yz )

        del data_reshape

    if ( input_language == "Chinese" ):
        print( " VTK 数据文件 = ", filename, " 画图已完成 " )
    elif ( input_language == "English" ):
        print( " VTK data file = ", filename, " plot has finished " )

    return

#########################################################################################

def _plot_vtk_data_worker( task ):
    plot_vtk_data( *task )
    return

#########################################################################################

## 多进程并行画图(与 plot_xiaoqu._plot_binary_data_parallel 相同模式)
## Parallel plotting (same pattern as plot_xiaoqu._plot_binary_data_parallel)

def _plot_vtk_data_parallel( tasks ):

    if ( len(tasks) == 0 ):
        return

    if ( input_data.plot_binary_data_processes > 0 ):
        nproc = min( input_data.plot_binary_data_processes, len(tasks) )
    else:
        nproc = min( os.cpu_count(), len(tasks) )

    if ( nproc <= 1 ):
        for task in tasks:
            _plot_vtk_data_worker( task )
        return

    if ( tasks[0][0] == "Chinese" ):
        print(                                             )
        print( " 使用 ", nproc, " 个进程并行画 VTK 数据图 "  )
        print(                                             )
    else:
        print(                                                    )
        print( " plotting VTK data in parallel with ", nproc, " processes " )
        print(                                                    )

    with multiprocessing.get_context("fork").Pool( processes=nproc ) as pool:
        for _ in pool.imap_unordered( _plot_vtk_data_worker, tasks, chunksize=1 ):
            pass

    return

#########################################################################################

## VTK 数据画图的总入口 | Main entry for the VTK data plotting
## 目录结构与 C-bin 画图一致:levelXX/(固定层)、levelXX/punctureYY/(移动层)
## The directory layout matches the C-bin plots: levelXX/ (static levels) and
## levelXX/punctureYY/ (moving levels).

def generate_vtk_data_plot( input_language, binary_outdir, figure_outdir ):

    if ( input_language == "Chinese" ):
        print(                                                )
        print( " 开始 AMSS-NCKU 程序输出的 VTK 数据画图 "       )
        print(                                                )
    elif ( input_language == "English" ):
        print(                                                            )
        print( " Beginning the AMSS-NCKU VTK-format Data Plotting "        )
        print(                                                            )

    os.makedirs( figure_outdir, exist_ok=True )

    ## 抓取全部 VTK 文件 | Grab all VTK files
    vtk_files = sorted( glob.glob( os.path.join( binary_outdir, '*.vtk' ) ) )

    tasks = []
    made_dirs = set()

    for fullpath in vtk_files:

        filename  = fullpath.replace( binary_outdir + "/", "" )
        groupname = re.sub( r"_\d{5}$", "", filename.replace(".vtk", "") )

        matched = re.match( r"Lev(\d{2})(?:-(\d{2}))?$", groupname )
        if ( not matched ):
            continue
        lev = int( matched.group(1) )
        grd = int( matched.group(2) ) if matched.group(2) is not None else None

        ## 遵循输入文件的单层/全层画图设定 | Honor the single-level / all-level setting
        if ( input_data.plot_binary_data_level == "Single-Level" and
             lev != input_data.plot_binary_data_levelnumber ):
            continue

        ## 固定层与移动层的目录映射 | Directory mapping for static and moving levels
        if ( lev < input_data.static_grid_level ):
            outdir = os.path.join( figure_outdir, "level" + str(lev) )
        elif ( grd is not None and 0 <= grd < input_data.puncture_number ):
            outdir = os.path.join( figure_outdir, "level" + str(lev), "puncture" + str(grd) )
        else:
            outdir = os.path.join( figure_outdir, "level" + str(lev) )

        if ( outdir not in made_dirs ):
            os.makedirs( outdir, exist_ok=True )
            plot_binary_data.generate_binary_data_plot_directory( outdir )
            made_dirs.add( outdir )

        tasks.append( ( input_language, filename, binary_outdir, outdir ) )

    _plot_vtk_data_parallel( tasks )

    if ( input_language == "Chinese" ):
        print(                          )
        print( " VTK 数据画图已完成 "    )
        print(                          )
    elif ( input_language == "English" ):
        print(                                      )
        print( " VTK-format data plotting finished " )
        print(                                      )

    return

#########################################################################################
