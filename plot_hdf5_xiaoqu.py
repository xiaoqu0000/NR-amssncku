#################################################
##
## 这个文件用来读取 AMSS-NCKU 输出的 HDF5 格式二进制数据并画图
## This file reads and plots the HDF5-format binary data output by AMSS-NCKU
##
## HDF5 文件由 ABE_common/write_hdf5.C 生成:每个输出时刻一个 dump_XXXXX.h5,
## 内含所有网格(LevXX-YY 为 group)的所有变量(double 数据集,维度 (nz,ny,nx)),
## 以及坐标数组 X/Y/Z 和 time/bbox/shape 属性。
## The HDF5 files are produced by ABE_common/write_hdf5.C: one dump_XXXXX.h5 per
## dump time holding every grid (groups LevXX-YY) and every variable (double
## datasets of dims (nz,ny,nx)), plus the X/Y/Z coordinate arrays and the
## time/bbox/shape attributes.
##
## 读取使用 h5py;画图核心复用 plot_binary_data.py 的 get_data_xy/xz/yz,
## 图风格与 C-bin 画图完全一致。
## Reading uses h5py; the plotting core reuses get_data_xy/xz/yz from
## plot_binary_data.py, so the figure style matches the C-bin plots exactly.
##
#################################################

import os
import re
import glob
import multiprocessing                            ## 导入 multiprocessing 包进行多进程并行画图 | Import the multiprocessing package for parallel plotting

import numpy                                      ## 导入 numpy 包进行数组的操作 | Import the numpy package for array operations
import h5py                                       ## 导入 h5py 包读取 HDF5 文件 | Import the h5py package to read HDF5 files

import plot_binary_data
import AMSS_NCKU_Input as input_data

#########################################################################################

## 对一个 HDF5 文件中一个网格的所有变量画图 | Plot all variables of one grid in an HDF5 file

def plot_hdf5_data( input_language, filename, groupname, binary_outdir, figure_outdir ):

    filename_original = os.path.join( binary_outdir, filename )

    if ( input_language == "Chinese" ):
        print( " 正在读取 HDF5 数据文件 = ", filename, " 网格 = ", groupname )
    elif ( input_language == "English" ):
        print( " reading HDF5 data file = ", filename, " grid = ", groupname )

    with h5py.File( filename_original, 'r' ) as h5file:

        grp = h5file[groupname]

        time = float( grp.attrs["time"] )
        bbox = numpy.asarray( grp.attrs["bbox"], dtype=numpy.float64 )  # [xmin,xmax,ymin,ymax,zmin,zmax]
        shape = numpy.asarray( grp.attrs["shape"] )                     # [nx,ny,nz]

        N    = [ int(shape[0]), int(shape[1]), int(shape[2]) ]
        Rmin = [ float(bbox[0]), float(bbox[2]), float(bbox[4]) ]
        Rmax = [ float(bbox[1]), float(bbox[3]), float(bbox[5]) ]

        ## 画图子目录由驱动端在分发任务前统一创建,worker 不按需创建
        ## (避免多进程竞争 os.mkdir) | the plotting subdirectories are created
        ## up front by the driver; workers must not create them on demand
        ## (avoids the os.mkdir race)

        ## 与 C-bin 的图标题保持一致(如 "Lev00-00_gxx0")| Keep the figure
        ## titles identical to the C-bin ones (e.g. "Lev00-00_gxx0")
        for varname in sorted( grp.keys() ):

            if ( varname in ("X", "Y", "Z") ):
                continue

            data_reshape = grp[varname][()]          # 形状已是 (nz,ny,nx) | already (nz,ny,nx)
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
        print( " HDF5 数据文件 = ", filename, " 网格 = ", groupname, " 画图已完成 " )
    elif ( input_language == "English" ):
        print( " HDF5 data file = ", filename, " grid = ", groupname, " plot has finished " )

    return

#########################################################################################

def _plot_hdf5_data_worker( task ):
    plot_hdf5_data( *task )
    return

#########################################################################################

## 多进程并行画图(与 plot_xiaoqu._plot_binary_data_parallel 相同模式)
## Parallel plotting (same pattern as plot_xiaoqu._plot_binary_data_parallel)

def _plot_hdf5_data_parallel( tasks ):

    if ( len(tasks) == 0 ):
        return

    if ( input_data.plot_binary_data_processes > 0 ):
        nproc = min( input_data.plot_binary_data_processes, len(tasks) )
    else:
        nproc = min( os.cpu_count(), len(tasks) )

    if ( nproc <= 1 ):
        for task in tasks:
            _plot_hdf5_data_worker( task )
        return

    if ( tasks[0][0] == "Chinese" ):
        print(                                              )
        print( " 使用 ", nproc, " 个进程并行画 HDF5 数据图 "  )
        print(                                              )
    else:
        print(                                                     )
        print( " plotting HDF5 data in parallel with ", nproc, " processes " )
        print(                                                     )

    with multiprocessing.get_context("fork").Pool( processes=nproc ) as pool:
        for _ in pool.imap_unordered( _plot_hdf5_data_worker, tasks, chunksize=1 ):
            pass

    return

#########################################################################################

## HDF5 数据画图的总入口 | Main entry for the HDF5 data plotting
## 目录结构与 C-bin 画图一致:levelXX/(固定层)、levelXX/punctureYY/(移动层)
## The directory layout matches the C-bin plots: levelXX/ (static levels) and
## levelXX/punctureYY/ (moving levels).

def generate_hdf5_data_plot( input_language, binary_outdir, figure_outdir ):

    if ( input_language == "Chinese" ):
        print(                                                )
        print( " 开始 AMSS-NCKU 程序输出的 HDF5 数据画图 "     )
        print(                                                )
    elif ( input_language == "English" ):
        print(                                                            )
        print( " Beginning the AMSS-NCKU HDF5-format Data Plotting "      )
        print(                                                            )

    os.makedirs( figure_outdir, exist_ok=True )

    ## 抓取全部 HDF5 dump 文件 | Grab all HDF5 dump files
    h5_files = sorted( glob.glob( os.path.join( binary_outdir, 'dump_*.h5' ) ) )

    tasks = []
    made_dirs = set()

    for fullpath in h5_files:

        filename = fullpath.replace( binary_outdir + "/", "" )

        ## 一个任务对应一个网格 group | One task per grid group
        with h5py.File( fullpath, 'r' ) as h5file:
            groupnames = list( h5file.keys() )

        for groupname in sorted( groupnames ):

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

            tasks.append( ( input_language, filename, groupname, binary_outdir, outdir ) )

    _plot_hdf5_data_parallel( tasks )

    if ( input_language == "Chinese" ):
        print(                           )
        print( " HDF5 数据画图已完成 "    )
        print(                           )
    elif ( input_language == "English" ):
        print(                                       )
        print( " HDF5-format data plotting finished " )
        print(                                       )

    return

#########################################################################################
