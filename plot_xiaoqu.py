
#################################################
##
## 这个文件对 AMSS-NCKU 数值相对论的结果进行画图 | This file plots the results of the AMSS-NCKU numerical relativity code
## 小曲 | XiaoQu
## 2024/10/01 --- 2026/02/27
## 2026/08/21 修改为2进制并行画图 | Modified on 2026/08/21 for parallel plotting of binary files
##
#################################################

import numpy                               ## 导入 numpy 包进行数组的操作 | Import the numpy package for array operations
import matplotlib                          ## 导入 matplotlib 包 | Import the matplotlib package
matplotlib.use('Agg')                      ## 强制使用无界面的 Agg 后端，避免 GUI 后端（如 gtk4agg）在多进程 fork 画图时死锁 | Force the headless Agg backend to avoid GUI backends (e.g. gtk4agg) deadlocking when forking for multi-process plotting
import matplotlib.pyplot    as     plt     ## 导入 matplotlib 包进行画图 | Import the matplotlib package for plotting
from   mpl_toolkits.mplot3d import Axes3D  ## 画 3 维图需要 | Needed for 3D plotting
import glob
import os                                  ## 导入 os 包进行系统操作 | Import the os package for system operations
import multiprocessing                     ## 导入 multiprocessing 包进行多进程并行画图 | Import the multiprocessing package for multi-process parallel plotting

import plot_binary_data
import AMSS_NCKU_Input as input_data

# plt.rcParams['text.usetex'] = True  ## 在绘图中允许使用 latex 字体 | Allow LaTeX fonts in plots



####################################################################################

## 读取数据文件；只有一行数据时也保证返回二维数组
## read a data file and always return a 2-D array, even for a single data row

def _loadtxt( file_name ):

    return numpy.atleast_2d( numpy.loadtxt( file_name ) )

####################################################################################

## 检查数据行数是否能被探测器数整除；最后一块不完整时给出明确警告，避免静默丢弃尾部
## Check that the data rows form complete detector blocks; warn explicitly instead of silently dropping an incomplete tail

detector_block_warnings = set()

def detector_block_length( time, detector_number, file_name ):

    if ( detector_number <= 0 ):
        raise ValueError( " Detector_Number must be a positive integer. " )

    total_rows = len(time)
    length     = total_rows // detector_number
    remainder  = total_rows % detector_number

    if ( length == 0 ):
        raise ValueError( f" {file_name} has only {total_rows} data rows, fewer than Detector_Number = {detector_number}; cannot split detector data. " )

    if ( ( remainder != 0 ) and ( file_name not in detector_block_warnings ) ):
        detector_block_warnings.add( file_name )
        print()
        print( f" 警告：{file_name} 有 {total_rows} 行数据，不能被 Detector_Number = {detector_number} 整除；" )
        print( f"       最后 {remainder} 行不构成完整的探测器块，将被忽略；保留 {length} 个完整时刻（{length*detector_number} 行）。" )
        print( f" Warning: {file_name} has {total_rows} rows, not a multiple of Detector_Number = {detector_number};" )
        print( f"          the last {remainder} row(s) do not form a complete detector block and will be ignored;" )
        print( f"          keeping {length} complete time samples ({length*detector_number} rows)." )
        print()

    return length

####################################################################################

## 该函数是在并行画图中被子进程调用的函数 | This function is the one called by child processes in parallel plotting
## 每个子进程负责一个二进制文件的画图任务 | Each child process handles the plotting task of one binary file

def _plot_binary_data_worker( args ):

    input_language, filename, binary_outdir, figure_outdir = args

    plot_binary_data.plot_binary_data( input_language, filename, binary_outdir, figure_outdir )

    return filename

####################################################################################

## 该函数对若干二进制文件的画图任务进行多进程并行处理 | This function processes the plotting tasks of several binary files with multiple processes in parallel
## 并行画图不改变每个文件的画图算法和输出内容 | Parallel plotting does not change the plotting algorithm or the output of each file

def _plot_binary_data_parallel( tasks ):

    ## 没有任务时直接返回 | Return directly when there are no tasks
    if ( len(tasks) == 0 ):
        return

    ## 进程数目取输入文件中设定的进程数与任务数目的较小值 | The number of processes is the smaller of the process count set in the input file and the number of tasks
    if ( input_data.plot_binary_data_processes > 0 ):
        nproc = min( input_data.plot_binary_data_processes, len(tasks) )
    else:
        ## 如果输入文件中进程数目设为 0，则自动使用所有 CPU 核数 | If the number of processes in the input file is set to 0, all CPU cores are used automatically
        nproc = min( os.cpu_count(), len(tasks) )

    ## 任务数目不超过 1 个时，直接按顺序画图 | When the number of tasks is no more than 1, plot sequentially
    if ( nproc <= 1 ):
        for task in tasks:
            _plot_binary_data_worker( task )
        return

    if ( tasks[0][0] == "Chinese" ):
        print(                                             )
        print( " 使用 ", nproc, " 个进程并行画图 "          )
        print(                                             )
    else:
        print(                                                  )
        print( " plotting in parallel with ", nproc, " processes " )
        print(                                                  )

    ## 利用进程池并行处理所有画图任务 | Process all plotting tasks in parallel with a process pool
    with multiprocessing.get_context("fork").Pool( processes=nproc ) as pool:
        for _ in pool.imap_unordered( _plot_binary_data_worker, tasks, chunksize=1 ):
            pass

    return

####################################################################################

## 该函数根据二进制数据画出所有二维图 | This function plots all 2D figures from the binary data

def generate_binary_data_plot( input_language, binary_outdir, figure_outdir ):


    if ( input_language == "Chinese" ):
        print(                                        )
        print( " 开始 AMSS-NCKU 程序输出的二进制数据画图 " )
        print(                                        )
    elif ( input_language == "English" ):
        print(                                                              )
        print( " Beginning the AMSS-NCKU Binary Data Plotting From Output " )
        print(                                                              )

    ###########################################

    ## 根据输入文件的输出格式设定分派画图 | Dispatch the plotting according to the output-format setting in the input file
    ## C-bin 图保持原有目录与流程;VTK/HDF5 图分别放在 "VTK plot"/"HDF5 plot" 子目录
    ## C-bin figures keep the original layout and flow; VTK/HDF5 figures go
    ## to the "VTK plot"/"HDF5 plot" subdirectories.
    output_format = getattr( input_data, "output_binary_format", "C-bin-format" )

    if ( output_format in ("vtk-format", "all-format") ):
        import plot_vtk_xiaoqu
        plot_vtk_xiaoqu.generate_vtk_data_plot( input_language, binary_outdir, os.path.join(figure_outdir, "VTK plot") )

    if ( output_format in ("hdf5-format", "all-format") ):
        import plot_hdf5_xiaoqu
        plot_hdf5_xiaoqu.generate_hdf5_data_plot( input_language, binary_outdir, os.path.join(figure_outdir, "HDF5 plot") )

    ## 未包含 C-bin 的格式直接返回,不再执行下面的 .bin 画图流程
    ## formats without C-bin return here, skipping the .bin plotting flow below
    if ( output_format not in ("C-bin-format", "all-format") ):
        return

    ###########################################

    ## 设定画图的文件夹目录 | Set the plotting folder directories
    
    ## 每个 puncture 的移动层数（支持逐 puncture 设置；标量广播为等长列表） | per-puncture moving levels (a scalar input is broadcast to a list)
    moving_grid_level_k = [ input_data.moving_grid_level  ]*input_data.puncture_number if isinstance( input_data.moving_grid_level,  int ) else list( input_data.moving_grid_level )
    max_moving_level    = max( moving_grid_level_k )
    ## 每个全局移动层上实际存在的 puncture 列表（某颗 puncture 层数少时，深层只有它自己） | punctures actually present at each global moving level
    level_puncture_map  = [ [ k for k in range(input_data.puncture_number) if j < moving_grid_level_k[k] ] for j in range(max_moving_level) ]

    ## 利用 numpy 设置空数组，用于存放字符串 | Use numpy to create empty arrays for storing strings
    ## 设置 dtype='U200'，确保存放的是字符串，长度为 200（防止长度不够） | Set dtype='U200' to ensure strings of length 200 are stored (to avoid insufficient length)
    figure_outdir_static  = numpy.empty( input_data.static_grid_level, dtype='U200' )
    figure_outdir_moving  = numpy.empty( max_moving_level, dtype='U200' )
    figure_outdir_moving2 = numpy.empty( (max_moving_level, input_data.puncture_number), dtype='U200' )

    ## 设置每层网格画图文件夹的目录 | Set the plotting folder directory of each grid level
    for i in range(input_data.static_grid_level):
        figure_outdir_static[i] = os.path.join( figure_outdir, "level" + str(i) )
    for i in range(max_moving_level):
        j = i + input_data.static_grid_level
        for k in level_puncture_map[i]:
            figure_outdir_moving[i] = os.path.join( figure_outdir, "level" + str(j) )
            figure_outdir_moving2[i,k] = os.path.join( figure_outdir_moving[i], "puncture" + str(k) )

    ###########################################

    if ( input_language == "Chinese" ):
        print(                                  )
        print( " 读取 AMSS-NCKU 程序的二进制数据 " )
        print(                                  )
    elif ( input_language == "English" ):
        print(                                               )
        print( " Reading AMSS-NCKU Binary Data From Output " )
        print(                                               )
    
    if ( input_language == "Chinese" ):
        print(                               ) 
        print( " 输出文件中的二进制数据文件列表 " )
        print(                               )
    elif ( input_language == "English" ):
        print(                                        )
        print( " The output binary data files list: " )
        print(                                        )

    ## 初始化文件列表 | Initialize the file list
    file_list_all   = []
    ## 生成用于存放字符串的空数组 | Generate empty arrays for storing strings
    file_list_static_grid = [ [] for _ in range(input_data.static_grid_level) ]
    ## empty_list = [[] for _ in range(m)]  # 创建5个空列表的列表 | Create a list of 5 empty lists
    file_list_moving_grid = []
    for i in range(max_moving_level):
        xx = [ [] for _ in range(input_data.puncture_number) ]
        file_list_moving_grid.append(xx)
    
    ## 抓取所有的文件名称 | Grab all the file names
    globby_all_files = glob.glob( os.path.join(binary_outdir, '*.bin') ) 

    ## 将抓取到的文件名输出，并组成列表 | Print the grabbed file names and assemble them into a list
    file_list_all = []
    for filename in sorted(globby_all_files):
        filename1 = filename.replace(binary_outdir + "/", "") # 去掉路径中的前缀 | Remove the prefix from the path
        file_list_all.append(filename1)
        print(filename1)

    ## 测试代码 | Test code
    ## print( globby_all_files )
    ## print( file_list_all    )

    for i in range(input_data.static_grid_level):

        if ( input_language == "Chinese" ):
            print(                                           ) 
            print( " 输出文件中的二进制数据文件列表  对应网格层", i )
            print(                                           ) 
        elif ( input_language == "English" ):
            print(                                                       ) 
            print( " The output binary data files list in grid level", i )
            print(                                                       ) 

        ## 筛选出该层固定网格对应的二进制数据文件 | Filter out the binary data files of this static grid level
        for filename in sorted(file_list_all):
            ## 筛选开头字母为 “Lev-0x” 的文件 | Filter files whose names begin with "Lev-0x"
            ## 利用 fstring 来补充确保整数的长度为 2 | Use an f-string to pad and ensure the integer has length 2
            if filename.startswith( "Lev" + f"{i:02d}" ):
                file_list_static_grid[i].append(filename)    
                print(filename)

    for i in range(max_moving_level):

        j = i + input_data.static_grid_level

        ## 只遍历该层实际存在移动盒的 puncture；C 端输出文件名 LevXX-YY 中的 YY 是层内盒子序号 kp（紧凑编号），不是 puncture 序号
        ## iterate only the punctures present at this level; in the C-side file names LevXX-YY, YY is the compact box index kp within the level, not the puncture index
        for kp, k in enumerate(level_puncture_map[i]):

            if ( input_language == "Chinese" ):
                print(                                                           )
                print( " 输出文件中的二进制数据文件列表  对应网格层", j, " puncture", k )
                print(                                                           )
            elif ( input_language == "English" ):
                print(                                                                       )
                print( " The output binary data files list in grid level", j, " puncture", k )
                print(                                                                       )

            ## 筛选出该层移动网格对应的二进制数据文件 | Filter out the binary data files of this moving grid level
            for filename in sorted(file_list_all):
                if filename.startswith( "Lev" + f"{j:02d}" + "-" + f"{kp:02d}" ):
                    file_list_moving_grid[i][k].append(filename)
                    print(filename)
    
    ## 使用 glob 抓取文件的例子 | Example of grabbing files with glob
    '''
    # 第一步：抓取当前目录下所有 .bin 文件 | Step 1: grab all .bin files in the current directory
    bin_files = glob.glob("*.bin")

    # 第二步：在第一步结果基础上，筛选文件名以 "abc" 开头的文件 | Step 2: based on the results of step 1, filter files whose names start with "abc"
    # 使用 str.startswith() 方法精确匹配前缀 | Use the str.startswith() method to match the prefix exactly
    abc_bin_files = [f for f in bin_files if f.lower().startswith("abc")]
    '''

    ###########################################

    ## 收集所有需要画图的二进制文件任务 | Collect all binary file plotting tasks
    tasks = []

    ## 如果输入文件中 plot_binary_data_level 设定为 "All-Level"，对所有网格层的二进制文件进行画图 | If plot_binary_data_level in the input file is set to "All-Level", plot the binary files of all grid levels

    if (input_data.plot_binary_data_level == "All-Level"): 
        
        ## 对固定网格层的二进制数画图 | Plot the binary data of the static grid levels
        for i in range(input_data.static_grid_level):

            ## 生成该层二进制数据画图的文件夹目录 | Create the plotting folder directory for this level's binary data
            os.mkdir( figure_outdir_static[i] )
            ## 生成该层二进制数据画图的各种子文件夹目录 | Create the various subfolder directories for this level's binary data plotting
            plot_binary_data.generate_binary_data_plot_directory( figure_outdir_static[i] )

            ## 收集该网格层的所有二进制文件的画图任务 | Collect the plotting tasks of all binary files in this grid level
            for filename in file_list_static_grid[i]:     
                tasks.append( ( input_language, filename, binary_outdir, figure_outdir_static[i] ) )

        ## 对移动网格层的二进制数画图（只处理实际存在的 (层, puncture) 对） | Plot the binary data of the moving grid levels (only the (level, puncture) pairs that exist)
        for i in range(max_moving_level):

            ## 生成该层二进制数据画图的文件夹目录 | Create the plotting folder directory for this level's binary data
            os.mkdir( figure_outdir_moving[i] )

            j = i + input_data.static_grid_level

            for k in level_puncture_map[i]:

                ## 生成该层二进制数据画图的各种子文件夹目录 | Create the various subfolder directories for this level's binary data plotting
                os.mkdir( figure_outdir_moving2[i,k] )
                plot_binary_data.generate_binary_data_plot_directory( figure_outdir_moving2[i,k] )

                ## 收集该网格层的所有二进制文件的画图任务 | Collect the plotting tasks of all binary files in this grid level
                for filename in file_list_moving_grid[i][k]:     
                    tasks.append( ( input_language, filename, binary_outdir, figure_outdir_moving2[i,k] ) )

    ###########################################

    ## 如果输入文件中 plot_binary_data_level 设定为 "Single-Level"，对设定的网格层的二进制文件进行画图 | If plot_binary_data_level in the input file is set to "Single-Level", plot the binary files of the specified grid level

    elif (input_data.plot_binary_data_level == "Single-Level"):

        ## 设定的网格层在固定网格层 | The specified grid level is among the static grid levels
        if (input_data.plot_binary_data_levelnumber < input_data.static_grid_level):

            i = input_data.plot_binary_data_levelnumber

            ## 生成该层二进制数据画图的文件夹目录 | Create the plotting folder directory for this level's binary data
            os.mkdir( figure_outdir_static[i] )
            ## 生成该层二进制数据画图的各种子文件夹目录 | Create the various subfolder directories for this level's binary data plotting
            plot_binary_data.generate_binary_data_plot_directory( figure_outdir_static[i] )

            ## 收集该网格层的所有二进制文件的画图任务 | Collect the plotting tasks of all binary files in this grid level
            for filename in file_list_static_grid[i]:     
                tasks.append( ( input_language, filename, binary_outdir, figure_outdir_static[i] ) )

        ## 设定的网格层在移动网格层 | The specified grid level is among the moving grid levels
        elif ( input_data.plot_binary_data_levelnumber < input_data.grid_level ):

            j = input_data.plot_binary_data_levelnumber - input_data.static_grid_level

            ## 生成该层二进制数据画图的文件夹目录 | Create the plotting folder directory for this level's binary data
            os.mkdir( figure_outdir_moving[j] )

            for k in level_puncture_map[j]:

                ## 生成该层二进制数据画图的各种子文件夹目录 | Create the various subfolder directories for this level's binary data plotting
                os.mkdir( figure_outdir_moving2[j,k] )
                plot_binary_data.generate_binary_data_plot_directory( figure_outdir_moving2[j,k] )

                ## 收集该网格层的所有二进制文件的画图任务 | Collect the plotting tasks of all binary files in this grid level
                for filename in file_list_moving_grid[j][k]:     
                    tasks.append( ( input_language, filename, binary_outdir, figure_outdir_moving2[j,k] ) )

    ###########################################

    ## 对所有收集到的二进制文件画图任务进行多进程并行画图 | Plot all the collected binary file plotting tasks in parallel with multiple processes
    _plot_binary_data_parallel( tasks )

    if ( input_language == "Chinese" ):
        print(                         )
        print( " 二进制数据画图已完成 " )
        print(                         )
    elif ( input_language == "English" ):
        print(                                        )
        print( " Binary Data Plot Has been Finished " )
        print(                                        )

    return

####################################################################################



####################################################################################

## 该函数对黑洞轨迹画图 | This function plots the black holes' trajectory

def generate_puncture_orbit_plot( input_language, outdir, figure_outdir ):

    if ( input_language == "Chinese" ):
        print(                        )
        print( " 正在对黑洞轨迹进行画图 " )
        print(                        )
    elif ( input_language == "English" ):
        print(                                                   )
        print( " Plotting the black holes' trajectory (2D plot)" )
        print(                                                   )
    
    # 打开文件路径 | Open the file path
    file0 = os.path.join(outdir, "bssn_BH.dat")
    
    if ( input_language == "Chinese" ):
        print( " 对应数据文件为 ",              file0 )
    elif ( input_language == "English" ):
        print( " Corresponding data file = ", file0 )

    # 读取整个文件数据，假设数据是以空格分隔的浮点数 | Read the whole file data, assuming the data are floats separated by spaces
    data = _loadtxt(file0)

    # print(data[:,0])
    # print(data[:,2])

    # 初始化黑洞坐标的最大值和最小值 | Initialize the maxima and minima of the black hole coordinates
    BH_Xmin = numpy.zeros(input_data.puncture_number)
    BH_Xmax = numpy.zeros(input_data.puncture_number)
    BH_Ymin = numpy.zeros(input_data.puncture_number)
    BH_Ymax = numpy.zeros(input_data.puncture_number)
    BH_Zmin = numpy.zeros(input_data.puncture_number)
    BH_Zmax = numpy.zeros(input_data.puncture_number)

    # 设定曲线的颜色 | Set the colors of the curves
    line_color = [ 'red', 'green', 'blue', 'black', 'gray', 'cyan', 'pink', 'magenta', 'yellow', 'navy' ]
    
    # --------------------------
    
    # 画出黑洞位移的轨迹图（XY图） | Plot the trajectory of the black hole displacements (XY plot)
    
    plt.figure( figsize=(8,8)                         )   ## 这里 figsize 可以设定图形的大小 | Here figsize sets the figure size
    plt.title( " Black Hole Trajectory ", fontsize=18 )   ## 这里 fontsize 可以设定文字大小 | Here fontsize sets the font size
    
    for i in range(input_data.puncture_number):
        BH_x       = data[:, 3*i+1]
        BH_y       = data[:, 3*i+2]
        BH_z       = data[:, 3*i+3]
        BH_Xmin[i] = min( BH_x )
        BH_Xmax[i] = max( BH_x )
        BH_Ymin[i] = min( BH_y )
        BH_Ymax[i] = max( BH_y )
        plt.plot( BH_x, BH_y, color=line_color[i], label=f"Black Hole {i+1}", linewidth=2 )
            
    plt.xlabel( r"$x/M$",          fontsize=16 )
    plt.ylabel( r"$y/M$",          fontsize=16 )
    plt.legend( loc='upper right'             )

    # 设置坐标轴的范围 | Set the range of the coordinate axes
    Xmin0 = min( BH_Xmin )
    Xmax0 = max( BH_Xmax )
    Ymin0 = min( BH_Ymin )
    Ymax0 = max( BH_Ymax )
    Xmin  = min( Xmin0-2.0, -3.0 )
    Xmax  = max( Xmax0+2.0, +3.0 )
    Ymin  = min( Ymin0-2.0, -3.0 )
    Ymax  = max( Ymax0+2.0, +3.0 )
    plt.xlim( Xmin, Xmax )          # x 轴范围从 Xmin 到 Xmax | The x-axis range goes from Xmin to Xmax
    plt.ylim( Ymin, Ymax )          # y 轴范围从 Ymin 到 Ymax | The y-axis range goes from Ymin to Ymax
    
    plt.grid( color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines

    # plt.show(                                                      )
    plt.savefig( os.path.join(figure_outdir, "BH_Trajectory_XY.pdf") )
    plt.close(                                                       )
    
    # --------------------------
    
    # 画出黑洞位移的轨迹图（XZ图） | Plot the trajectory of the black hole displacements (XZ plot)
    
    plt.figure( figsize=(8,8)                         )   ## 这里 figsize 可以设定图形的大小 | Here figsize sets the figure size
    plt.title( " Black Hole Trajectory ", fontsize=18 )   ## 这里 fontsize 可以设定文字大小 | Here fontsize sets the font size
    
    for i in range(input_data.puncture_number):
        BH_x       = data[:, 3*i+1]
        BH_y       = data[:, 3*i+2]
        BH_z       = data[:, 3*i+3]
        BH_Xmin[i] = min( BH_x )
        BH_Xmax[i] = max( BH_x )
        BH_Zmin[i] = min( BH_z )
        BH_Zmax[i] = max( BH_z )
        plt.plot( BH_x, BH_z, color=line_color[i], label=f"Black Hole {i+1}", linewidth=2 )
            
    plt.xlabel( r"$x/M$",          fontsize=16 )
    plt.ylabel( r"$z/M$",          fontsize=16 )
    plt.legend( loc='upper right'             )

    # 设置坐标轴的范围 | Set the range of the coordinate axes
    Xmin0 = min( BH_Xmin )
    Xmax0 = max( BH_Xmax )
    Zmin0 = min( BH_Zmin )
    Zmax0 = max( BH_Zmax )
    Xmin  = min( Xmin0-2.0, -3.0 )
    Xmax  = max( Xmax0+2.0, +3.0 )
    Zmin  = min( Zmin0-2.0, -3.0 )
    Zmax  = max( Zmax0+2.0, +3.0 )
    plt.xlim( Xmin, Xmax )         # x 轴范围从 Xmin 到 Xmax | The x-axis range goes from Xmin to Xmax
    plt.ylim( Zmin, Zmax )         # y 轴范围从 Zmin 到 Zmax | The y-axis range goes from Zmin to Zmax
    
    plt.grid( color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines

    # plt.show(                                                      )
    plt.savefig( os.path.join(figure_outdir, "BH_Trajectory_XZ.pdf") )
    plt.close(                                                       )
    
    # --------------------------
    
    # 画出黑洞位移的轨迹图（YZ图） | Plot the trajectory of the black hole displacements (YZ plot)
    
    plt.figure( figsize=(8,8)                         )   ## 这里 figsize 可以设定图形的大小 | Here figsize sets the figure size
    plt.title( " Black Hole Trajectory ", fontsize=18 )   ## 这里 fontsize 可以设定文字大小 | Here fontsize sets the font size
    
    for i in range(input_data.puncture_number):
        BH_x       = data[:, 3*i+1]
        BH_y       = data[:, 3*i+2]
        BH_z       = data[:, 3*i+3]
        BH_Ymin[i] = min( BH_y )
        BH_Ymax[i] = max( BH_y )
        BH_Zmin[i] = min( BH_z )
        BH_Zmax[i] = max( BH_z )
        plt.plot( BH_y, BH_z, color=line_color[i], label=f"Black Hole {i+1}", linewidth=2 )
            
    plt.xlabel( r"$y/M$",          fontsize=16 )
    plt.ylabel( r"$z/M$",          fontsize=16 )
    plt.legend( loc='upper right'             )

    # 设置坐标轴的范围 | Set the range of the coordinate axes
    Ymin0 = min( BH_Ymin )
    Ymax0 = max( BH_Ymax )
    Zmin0 = min( BH_Zmin )
    Zmax0 = max( BH_Zmax )
    Ymin  = min( Ymin0-2.0, -3.0 )
    Ymax  = max( Ymax0+2.0, +3.0 )
    Zmin  = min( Zmin0-2.0, -3.0 )
    Zmax  = max( Zmax0+2.0, +3.0 )
    plt.xlim( Ymin, Ymax )          # x 轴范围从 Ymin 到 Ymax | The x-axis range goes from Ymin to Ymax
    plt.ylim( Zmin, Zmax )          # y 轴范围从 Zmin 到 Zmax | The y-axis range goes from Zmin to Zmax
    
    plt.grid( color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines

    # plt.show(                                                      )
    plt.savefig( os.path.join(figure_outdir, "BH_Trajectory_YZ.pdf") )
    plt.close(                                                       )
    
    # --------------------------
    
    # 得到黑洞 1 和黑洞 2 的坐标 | Get the coordinates of black hole 1 and black hole 2
    BH_x1 = data[:, 1]
    BH_y1 = data[:, 2]
    BH_z1 = data[:, 3]
    BH_x2 = data[:, 4]
    BH_y2 = data[:, 5]
    BH_z2 = data[:, 6]
    
    # --------------------------
    
    # 画出黑洞位移的轨迹图（X2-X1 Y2-Y1） | Plot the trajectory of the black hole displacements (X2-X1, Y2-Y1)

    plt.figure( figsize=(8,8)                                           )                          
    plt.title(  r"Black Hole Relative Trajectory",          fontsize=18 )   
    plt.plot(   (BH_x2-BH_x1), (BH_y2-BH_y1), color='blue', linewidth=2,
                label="Black Hole 2 - Black Hole 1" )
    plt.xlabel( r"$(x_2 - x_1)/M$",                        fontsize=16 )
    plt.ylabel( r"$(y_2 - y_1)/M$",                        fontsize=16 )
    plt.legend( loc='upper right'                                       )

    # 设置坐标轴的范围 | Set the range of the coordinate axes
    Xmin0 = min( (BH_x2 - BH_x1) )
    Xmax0 = max( (BH_x2 - BH_x1) ) 
    Ymin0 = min( (BH_y2 - BH_y1) )
    Ymax0 = max( (BH_y2 - BH_y1) ) 
    Xmin  = min( Xmin0-2.0, -3.0 )
    Xmax  = max( Xmax0+2.0, +3.0 )
    Ymin  = min( Ymin0-2.0, -3.0 )
    Ymax  = max( Ymax0+2.0, +3.0 )
    plt.xlim( Xmin, Xmax )          # x 轴范围从 Xmin 到 Xmax | The x-axis range goes from Xmin to Xmax
    plt.ylim( Ymin, Ymax )          # y 轴范围从 Ymin 到 Ymax | The y-axis range goes from Ymin to Ymax
    
    plt.grid( color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines

    plt.savefig( os.path.join(figure_outdir, "BH_Trajectory_21_XY.pdf")  )
    plt.close(                                                           )
    
    # --------------------------
    
    # 画出黑洞位移的轨迹图（X2-X1 Z2-Z1） | Plot the trajectory of the black hole displacements (X2-X1, Z2-Z1)
    
    plt.figure( figsize=(8,8)                                           )                          
    plt.title(  r"Black Hole Relative Trajectory",          fontsize=18 )   
    plt.plot(   (BH_x2-BH_x1), (BH_z2-BH_z1), color='blue', linewidth=2,
                label="Black Hole 2 - Black Hole 1" )
    plt.xlabel( r"$(x_2 - x_1)/M$",                        fontsize=16 )
    plt.ylabel( r"$(z_2 - z_1)/M$",                        fontsize=16 )
    plt.legend( loc='upper right'                                       )

    # 设置坐标轴的范围 | Set the range of the coordinate axes
    Xmin0 = min( (BH_x2 - BH_x1) )
    Xmax0 = max( (BH_x2 - BH_x1) ) 
    Zmin0 = min( (BH_z2 - BH_z1) )
    Zmax0 = max( (BH_z2 - BH_z1) ) 
    Xmin  = min( Xmin0-2.0, -3.0 )
    Xmax  = max( Xmax0+2.0, +3.0 )
    Zmin  = min( Zmin0-2.0, -3.0 )
    Zmax  = max( Zmax0+2.0, +3.0 )
    plt.xlim( Xmin, Xmax )          # x 轴范围从 Xmin 到 Xmax | The x-axis range goes from Xmin to Xmax
    plt.ylim( Zmin, Zmax )          # y 轴范围从 Zmin 到 Zmax | The y-axis range goes from Zmin to Zmax
    
    plt.grid( color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines

    plt.savefig( os.path.join(figure_outdir, "BH_Trajectory_21_XZ.pdf")  )
    plt.close(                                                           )
    
    # --------------------------
    
    # 画出黑洞位移的轨迹图（Y2-Y1 Z2-Z1） | Plot the trajectory of the black hole displacements (Y2-Y1, Z2-Z1)
    
    plt.figure( figsize=(8,8)                                           )                          
    plt.title(  r"Black Hole Relative Trajectory",          fontsize=18 )   
    plt.plot(   (BH_y2-BH_y1), (BH_z2-BH_z1), color='blue', linewidth=2,
                label="Black Hole 2 - Black Hole 1" )
    plt.xlabel( r"$(y_2 - y_1)/M$",                        fontsize=16 )
    plt.ylabel( r"$(z_2 - z_1)/M$",                        fontsize=16 )
    plt.legend( loc='upper right'                                       )

    # 设置坐标轴的范围 | Set the range of the coordinate axes
    Ymin0 = min( (BH_y2 - BH_y1) )
    Ymax0 = max( (BH_y2 - BH_y1) ) 
    Zmin0 = min( (BH_z2 - BH_z1) )
    Zmax0 = max( (BH_z2 - BH_z1) ) 
    Ymin  = min( Ymin0-2.0, -3.0 )
    Ymax  = max( Ymax0+2.0, +3.0 )
    Zmin  = min( Zmin0-2.0, -3.0 )
    Zmax  = max( Zmax0+2.0, +3.0 )
    plt.xlim( Ymin, Ymax )          # x 轴范围从 Ymin 到 Ymax | The x-axis range goes from Ymin to Ymax
    plt.ylim( Zmin, Zmax )          # y 轴范围从 Zmin 到 Zmax | The y-axis range goes from Zmin to Zmax
    
    plt.grid( color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines

    plt.savefig( os.path.join(figure_outdir, "BH_Trajectory_21_YZ.pdf")  )
    plt.close(                                                           )
    
    # --------------------------
    
    # 报错 | Error reporting
    # 这里 file0 只是个文件名，不涉及 file.open 操作 | Here file0 is only a file name and involves no file.open operation
    # file0.close()
    
    if ( input_language == "Chinese" ):
        print(                       )
        print( " 对黑洞轨迹画图完成 " )
        print(                       )
    elif ( input_language == "English" ):
        print(                                                             )
        print( " Black holes' trajectory plot has been finished (2D plot)" )
        print(                                                             )

    return

####################################################################################



####################################################################################

## 该函数对黑洞的相对距离画图 | This function plots the relative distance of the black holes

def generate_puncture_distence_plot( input_language, outdir, figure_outdir ):

    if ( input_language == "Chinese" ):
        print(                           )
        print( " 正在对黑洞间距进行画图 " )
        print(                           )
    elif ( input_language == "English" ):
        print(                                               )
        print( " Plotting the black hole relative distance " )
        print(                                               )
    
    # 打开文件路径 | Open the file path
    file0 = os.path.join(outdir, "bssn_BH.dat")
    
    if ( input_language == "Chinese" ):
        print( " 对应数据文件为 ",             file0 )
    elif ( input_language == "English" ):
        print( " Corresponding data file = ", file0 )

    # 读取整个文件数据，假设数据是以空格分隔的浮点数 | Read the whole file data, assuming the data are floats separated by spaces
    data = _loadtxt(file0)
    
    # --------------------------
    
    # 画出每个黑洞距坐标原点的距离 R 随时间的变化图 | Plot the distance R of each black hole from the coordinate origin versus time

    # 初始化黑洞距离的最大值和最小值 | Initialize the maxima and minima of the black hole distances
    BH_Rmin = numpy.zeros(input_data.puncture_number)
    BH_Rmax = numpy.zeros(input_data.puncture_number)
    
    # 创建一个新的图 | Create a new figure
    fig = plt.figure( figsize=(8,8) )
    plt.title( r"Black Hole Distance $R$ ", fontsize=18 )   # 添加标题 | Add a title
    
    BH_time = data[:, 0]

    # 设定曲线的颜色 | Set the colors of the curves
    line_color = [ 'red', 'green', 'blue', 'black', 'gray', 'cyan', 'pink', 'magenta', 'yellow', 'navy' ]
    
    for i in range(input_data.puncture_number):
        BH_x = data[:, 3*i+1]
        BH_y = data[:, 3*i+2]
        BH_z = data[:, 3*i+3]
        BH_R = (BH_x*BH_x + BH_y*BH_y + BH_z*BH_z)**0.5
        # 利用 numpy 直接平方和求出距离 R | Use numpy to compute the distance R directly from the sum of squares
        BH_Rmin[i] = min( BH_R )
        BH_Rmax[i] = max( BH_R )
        plt.plot( BH_time, BH_R, color=line_color[i], label=f"Black Hole {i+1}", linewidth=2 )
        

    # 设置坐标轴标签 | Set the coordinate axis labels
    plt.xlabel( r"$t\ [M]$",      fontsize=16 )
    plt.ylabel( r"$R\ [M]$",      fontsize=16 )
    plt.legend( loc='upper right'             )

    # 设置坐标轴的范围 | Set the range of the coordinate axes
    R_min0 = min( BH_Rmin ) 
    R_max0 = max( BH_Rmax )
    R_min  = max( R_min0-2.0,  0.0 )
    R_max  = max( R_max0+2.0, +3.0 )
    plt.ylim( R_min, R_max )             # y 轴范围从 R_min 到 R_max | The y-axis range goes from R_min to R_max
    
    plt.grid( color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines

    # plt.show(                                                   )
    plt.savefig( os.path.join(figure_outdir, "BH_Distance_R.pdf") )
    plt.close(                                                    )
    
    # --------------------------
    
    # 得到黑洞 1 和黑洞 2 的坐标 | Get the coordinates of black hole 1 and black hole 2
    BH_x1  = data[:, 1]
    BH_y1  = data[:, 2]
    BH_z1  = data[:, 3]
    BH_x2  = data[:, 4]
    BH_y2  = data[:, 5]
    BH_z2  = data[:, 6]
    
    # 利用 numpy 直接计算平方和开根号，得到黑洞 1 和黑洞 2 的相对距离 | Use numpy to directly compute the square root of the sum of squares, giving the relative distance between black hole 1 and black hole 2
    BH_R12 = ( (BH_x2-BH_x1)**2 + (BH_y2-BH_y1)**2 + (BH_z2*BH_z1)**2 )**0.5
    
    # --------------------------
    
    # 画出黑洞 1 和黑洞 2 的相对轨迹图 R12 | Plot the relative trajectory R12 of black hole 1 and black hole 2

    plt.figure( figsize=(8,8)                              )                          
    plt.title(  r"Black Hole Separation $R_{12}$",       fontsize=18 )   
    plt.plot(   BH_time, BH_R12, color='blue', linewidth=2,
                label="Black Hole 2 - Black Hole 1" )
    plt.xlabel( r"$t\ [M]$",                   fontsize=16 )
    plt.ylabel( r"$R_{12}\ [M]$",              fontsize=16 )
    plt.legend( loc='upper right'                          )

    # 设置坐标轴的范围 | Set the range of the coordinate axes
    R12_min0 = min( BH_R12 )
    R12_max0 = max( BH_R12 ) 
    R12_min  = max( R12_min0-2.0,  0.0 )
    R12_max  = max( R12_max0+2.0, +3.0 )
    plt.ylim( R12_min, R12_max )             # y 轴范围从 R12_min 到 R12_max | The y-axis range goes from R12_min to R12_max
    
    plt.grid( color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines

    plt.savefig( os.path.join(figure_outdir, "BH_Distance_21.pdf")  )
    plt.close(                                                      )
    
    if ( input_language == "Chinese" ):
        print(                           )
        print( " 正在对黑洞间距画图完成 " )
        print(                           )
    elif ( input_language == "English" ):
        print(                                                         )
        print( " black hole relative distance plot has been finished " )
        print(                                                         )
    
    # --------------------------
 
    return

####################################################################################



####################################################################################

## 该函数对黑洞轨迹画 3 维图 | This function plots the 3D figure of the black holes' trajectory

def generate_puncture_orbit_plot3D( input_language, outdir, figure_outdir ):

    if ( input_language == "Chinese" ):
        print(                             )
        print( " 正在对黑洞轨迹进行画 3 维图 " )
        print(                             )
    elif ( input_language == "English" ):
        print(                                                    )
        print( " Plotting the black holes' trajectory (3D plot) " )
        print(                                                    )
    
    # 打开文件路径 | Open the file path
    file0 = os.path.join(outdir, "bssn_BH.dat")
    
    if ( input_language == "Chinese" ):
        print(" 对应数据文件为 ",               file0 )
    elif ( input_language == "English" ):
        print( " Corresponding data file = ", file0 )

    # 读取整个文件数据，假设数据是以空格分隔的浮点数 | Read the whole file data, assuming the data are floats separated by spaces
    data = _loadtxt(file0)

    # 初始化黑洞坐标的最大值和最小值 | Initialize the maxima and minima of the black hole coordinates
    BH_Xmin = numpy.zeros(input_data.puncture_number)
    BH_Xmax = numpy.zeros(input_data.puncture_number)
    BH_Ymin = numpy.zeros(input_data.puncture_number)
    BH_Ymax = numpy.zeros(input_data.puncture_number)
    BH_Zmin = numpy.zeros(input_data.puncture_number)
    BH_Zmax = numpy.zeros(input_data.puncture_number)
    
    # 创建一个新的图 | Create a new figure
    fig = plt.figure( figsize=(8,8) )
 
    # 创建一个3D坐标轴 | Create a 3D coordinate axis
    ax = fig.add_subplot( 111, projection='3d' )
    # 添加标题 | Add a title
    ax.set_title( " Black Hole Trajectory ", fontsize=18 )

    # 设定曲线的颜色 | Set the colors of the curves
    line_color = [ 'red', 'green', 'blue', 'black', 'gray', 'cyan', 'pink', 'magenta', 'yellow', 'navy' ]
    
    for i in range(input_data.puncture_number):
        BH_x = data[:, 3*i+1]
        BH_y = data[:, 3*i+2]
        BH_z = data[:, 3*i+3]
        BH_Xmin[i] = min( BH_x )
        BH_Xmax[i] = max( BH_x )
        BH_Ymin[i] = min( BH_y )
        BH_Ymax[i] = max( BH_y )
        BH_Zmin[i] = min( BH_z )
        BH_Zmax[i] = max( BH_z )
        ax.plot( BH_x, BH_y, BH_z, color=line_color[i], label=f"Black Hole {i+1}", linewidth=2 )
        

    # 设置坐标轴标签 | Set the coordinate axis labels
    ax.set_xlabel( r"$x/M$",          fontsize=16 )
    ax.set_ylabel( r"$y/M$",          fontsize=16 )
    ax.set_zlabel( r"$z/M$",          fontsize=16 )
    ax.legend(     loc='upper right'             )

    # 设置坐标轴的范围 | Set the range of the coordinate axes
    Xmin0 = min( BH_Xmin )
    Xmax0 = max( BH_Xmax )
    Ymin0 = min( BH_Ymin )
    Ymax0 = max( BH_Ymax )
    Zmin0 = min( BH_Zmin )
    Zmax0 = max( BH_Zmax )
    Xmin  = min( Xmin0-2.0, -3.0 )
    Xmax  = max( Xmax0+2.0, +3.0 )
    Ymin  = min( Ymin0-2.0, -3.0 )
    Ymax  = max( Ymax0+2.0, +3.0 )
    Zmin  = min( Zmin0-2.0, -3.0 )
    Zmax  = max( Zmax0+2.0, +3.0 )
    ax.set_xlim( [Xmin, Xmax] )      # y 轴范围从 Ymin 到 Ymax | The y-axis range goes from Ymin to Ymax
    ax.set_ylim( [Ymin, Ymax] )      # y 轴范围从 Ymin 到 Ymax | The y-axis range goes from Ymin to Ymax
    ax.set_zlim( [Zmin, Zmax] )      # z 轴范围从 Zmin 到 Zmax | The z-axis range goes from Zmin to Zmax

    plt.savefig( os.path.join(figure_outdir, "BH_Trajectory_3D.pdf") )
    plt.close(                                                       )
    
    if ( input_language == "Chinese" ):
        print(                          )
        print( " 对黑洞轨迹 3 维画图完成 " )
        print(                          )
    elif ( input_language == "English" ):
        print(                                                             )
        print( " Black holes' trajectory plot has been finished (3D plot)" )
        print(                                                             )
 
    return


####################################################################################



####################################################################################

## 该函数对引力波波形 Psi4 画图 | This function plots the gravitational wave waveform Psi4

def generate_gravitational_wave_psi4_plot( input_language, outdir, figure_outdir, detector_number_i ):
    

    # 打开文件路径 | Open the file path
    file0 = os.path.join(outdir, "bssn_psi4.dat")

    if ( detector_number_i == 0 ):
        if ( input_language == "Chinese" ):
            print(                                  )
            print( " 对 Weyl 共形变量 Psi4 进行画图 " )
            print(                                  )
            print( " 对应数据文件为 ", file0         )
            print(                                  )
        elif ( input_language == "English" ):
            print(                                                )
            print( " Plotting the Weyl conformal component Psi4 " )
            print(                                                )
            print( " corresponding data file = ", file0           )
            print(                                                )

    if ( input_language == "Chinese" ):
        print( " 对第 ", detector_number_i, " 个探测器半径数据进行画图 " )
    elif ( input_language == "English" ):
        print( " Begin the Weyl conformal Psi4 plot for detector number = ", detector_number_i )
    
    # 读取整个文件数据，假设数据是以空格分隔的浮点数 | Read the whole file data, assuming the data are floats separated by spaces
    data = _loadtxt(file0)
    
    # 取出 phi4 文件中各列的数据 | Extract the data of each column from the phi4 file
    time                 = data[:,0]
    psi4_l2m2m_real      = data[:,1]
    psi4_l2m2m_imaginary = data[:,2]
    psi4_l2m1m_real      = data[:,3]
    psi4_l2m1m_imaginary = data[:,4]
    psi4_l2m0_real       = data[:,5]
    psi4_l2m0_imaginary  = data[:,6]
    psi4_l2m1_real       = data[:,7]
    psi4_l2m1_imaginary  = data[:,8]
    psi4_l2m2_real       = data[:,9]
    psi4_l2m2_imaginary  = data[:,10]
    
    # 报错 | Error reporting
    # 这里 file0 只是个文件名，不涉及 file.open 操作 | Here file0 is only a file name and involves no file.open operation
    # file0.close()
    
    # 检查行数是否能被探测器数整除；最后一块不完整时显式警告并忽略尾部
    # Check that the rows form complete detector blocks; warn explicitly and ignore an incomplete tail
    length = detector_block_length( time, input_data.Detector_Number, file0 )
    
    time2                 = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m2m_real2      = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m2m_imaginary2 = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m1m_real2      = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m1m_imaginary2 = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m0_real2       = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m0_imaginary2  = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m1_real2       = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m1_imaginary2  = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m2_real2       = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m2_imaginary2  = numpy.zeros( (input_data.Detector_Number, length) )
    
    # 将数据拆分为各探测器半径对应的数据 | Split the data into the parts corresponding to each detector radius
    for i in range(input_data.Detector_Number):
        for j in range(length):
            time2[i,j]                 = time[                 j*input_data.Detector_Number + i ]
            psi4_l2m2m_real2[i,j]      = psi4_l2m2m_real[      j*input_data.Detector_Number + i ]
            psi4_l2m2m_imaginary2[i,j] = psi4_l2m2m_imaginary[ j*input_data.Detector_Number + i ]
            psi4_l2m1m_real2[i,j]      = psi4_l2m1m_real[      j*input_data.Detector_Number + i ]
            psi4_l2m1m_imaginary2[i,j] = psi4_l2m1m_imaginary[ j*input_data.Detector_Number + i ]
            psi4_l2m0_real2[i,j]       = psi4_l2m0_real[       j*input_data.Detector_Number + i ]
            psi4_l2m0_imaginary2[i,j]  = psi4_l2m0_imaginary[  j*input_data.Detector_Number + i ]
            psi4_l2m1_real2[i,j]       = psi4_l2m1_real[       j*input_data.Detector_Number + i ]
            psi4_l2m1_imaginary2[i,j]  = psi4_l2m1_imaginary[  j*input_data.Detector_Number + i ]
            psi4_l2m2_real2[i,j]       = psi4_l2m2_real[       j*input_data.Detector_Number + i ]
            psi4_l2m2_imaginary2[i,j]  = psi4_l2m2_imaginary[  j*input_data.Detector_Number + i ]
            
    # 根据输入数据推算出探测器距离 | Deduce the detector distance from the input data
    Detector_Interval   = ( input_data.Detector_Rmax - input_data.Detector_Rmin ) / ( input_data.Detector_Number - 1 )
    Detector_Distance_R = input_data.Detector_Rmax - Detector_Interval * detector_number_i
    
    plt.figure( figsize=(8,8) )                                   ## 这里 figsize 可以设定图形的大小 | Here figsize sets the figure size
    plt.title( rf"Gravitational Wave $\Psi_4$   $R = {Detector_Distance_R}\,M$ ", fontsize=18 )   ## 这里 fontsize 可以设定文字大小 | Here fontsize sets the font size
    plt.plot( time2[detector_number_i], psi4_l2m0_real2[detector_number_i],      \
              color='red',    label=r"$\ell=2,\ m=0$: $\mathrm{Re}\,\Psi_4$",                       linewidth=2 )
    plt.plot( time2[detector_number_i], psi4_l2m0_imaginary2[detector_number_i], \
              color='orange', label=r"$\ell=2,\ m=0$: $\mathrm{Im}\,\Psi_4$",  linestyle='--', linewidth=2 )
    plt.plot( time2[detector_number_i], psi4_l2m1_real2[detector_number_i],      \
              color='green',  label=r"$\ell=2,\ m=1$: $\mathrm{Re}\,\Psi_4$",                       linewidth=2 )
    plt.plot( time2[detector_number_i], psi4_l2m1_imaginary2[detector_number_i], \
              color='cyan',   label=r"$\ell=2,\ m=1$: $\mathrm{Im}\,\Psi_4$",  linestyle='--', linewidth=2 )
    plt.plot( time2[detector_number_i], psi4_l2m2_real2[detector_number_i],      \
              color='black',  label=r"$\ell=2,\ m=2$: $\mathrm{Re}\,\Psi_4$",                       linewidth=2 )
    plt.plot( time2[detector_number_i], psi4_l2m2_imaginary2[detector_number_i], \
              color='gray',   label=r"$\ell=2,\ m=2$: $\mathrm{Im}\,\Psi_4$",  linestyle='--', linewidth=2 )
    plt.xlabel( r"$t\ [M]$",      fontsize=16 )
    plt.ylabel( r"$R\,\Psi_4$",   fontsize=16 )
    plt.legend( loc='upper right'             )
    plt.grid(   color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines
    plt.savefig( os.path.join(figure_outdir, "Gravitational_Psi4_Detector_" + str(detector_number_i) + ".pdf") )
    
    
    if ( input_language == "Chinese" ):
        print( " 第 ", detector_number_i, " 个探测器半径数据画图完成 " )
        print(                                                     )
    elif ( input_language == "English" ):
        print( " The Weyl Conformal component Psi4 plot has been finished ", " detector number ", detector_number_i )
        print(                                                                                                      )

    if ( detector_number_i == (input_data.Detector_Number-1) ):
        if ( input_language == "Chinese" ):
            print(                                   )
            print( " 对 Weyl 共形变量 Psi4 的画图完成 " )
            print(                                   )
        elif ( input_language == "English" ):
            print(                                                                )
            print( " The Weyl conformal component Psi4 plots have been finished " )
            print(                                                                )


    return

####################################################################################



####################################################################################

## 该函数对时空 ADM 质量画图 | This function plots the ADM mass of the spacetime

def generate_ADMmass_plot( input_language, outdir, figure_outdir, detector_number_i ):

    
    # 打开文件路径 | Open the file path
    file0 = os.path.join(outdir, "bssn_ADMQs.dat")

    if ( detector_number_i == 0 ):
        if ( input_language == "Chinese" ):
            print(                                 )
            print( " 对时空 ADM 质量和角动量进行画图 " )
            print(                                 )
            print( " 对应数据文件为 ", file0         )
            print(                                 )
        elif ( input_language == "English" ):
            print(                                                )
            print( " Plotting the ADM mass and angular momentum " )
            print(                                                )
            print( " corresponding data file = ", file0           )
            print(                                                )
    
    if ( input_language == "Chinese" ):
        print( " 对第 ", detector_number_i, " 个探测器半径数据进行画图 " )
    elif ( input_language == "English" ):
        print( " Begin the ADM momentum plot for detector number =  ", detector_number_i )


    # 读取整个文件数据，假设数据是以空格分隔的浮点数 | Read the whole file data, assuming the data are floats separated by spaces
    data = _loadtxt(file0)
    
    # 取出 AMD 动量文件中各列的数据 | Extract the data of each column from the AMD momentum file
    time     = data[:,0]
    ADM_mass = data[:,1]
    ADM_Px   = data[:,2]
    ADM_Py   = data[:,3]
    ADM_Pz   = data[:,4]
    ADM_Jx   = data[:,5]
    ADM_Jy   = data[:,6]
    ADM_Jz   = data[:,7]
    
    # 报错 | Error reporting
    # 这里 file0 只是个文件名，不涉及 file.open 操作 | Here file0 is only a file name and involves no file.open operation
    # file0.close()
    
    # 检查行数是否能被探测器数整除；最后一块不完整时显式警告并忽略尾部
    # Check that the rows form complete detector blocks; warn explicitly and ignore an incomplete tail
    length = detector_block_length( time, input_data.Detector_Number, file0 )
    
    '''
    # 将数据拆分为各探测器半径对应的数据 | Split the data into the parts corresponding to each detector radius
    time2     = time.reshape( (input_data.Detector_Number, length) )
    ADM_mass2 = ADM_mass.reshape( (input_data.Detector_Number, length) )
    ADM_Px2   = ADM_Px.reshape( (input_data.Detector_Number, length) )
    ADM_Py2   = ADM_Py.reshape( (input_data.Detector_Number, length) )
    ADM_Pz2   = ADM_Pz.reshape( (input_data.Detector_Number, length) )
    ADM_Jx2   = ADM_Jx.reshape( (input_data.Detector_Number, length) )
    ADM_Jy2   = ADM_Jy.reshape( (input_data.Detector_Number, length) )
    ADM_Jz2   = ADM_Jz.reshape( (input_data.Detector_Number, length) )
    '''
    # reshape 的行和列没有搞清楚，换成笨办法 | The rows and columns of reshape were not figured out, so switch to a clumsy method
    time2     = numpy.zeros( (input_data.Detector_Number, length) )
    ADM_mass2 = numpy.zeros( (input_data.Detector_Number, length) )
    ADM_Px2   = numpy.zeros( (input_data.Detector_Number, length) )
    ADM_Py2   = numpy.zeros( (input_data.Detector_Number, length) )
    ADM_Pz2   = numpy.zeros( (input_data.Detector_Number, length) )
    ADM_Jx2   = numpy.zeros( (input_data.Detector_Number, length) )
    ADM_Jy2   = numpy.zeros( (input_data.Detector_Number, length) )
    ADM_Jz2   = numpy.zeros( (input_data.Detector_Number, length) )
    
    # 将数据拆分为各探测器半径对应的数据 | Split the data into the parts corresponding to each detector radius
    for i in range(input_data.Detector_Number):
        for j in range(length):
            time2[i,j]     = time[     j*input_data.Detector_Number + i ]
            ADM_mass2[i,j] = ADM_mass[ j*input_data.Detector_Number + i ]
            ADM_Px2[i,j]   = ADM_Px[   j*input_data.Detector_Number + i ]
            ADM_Py2[i,j]   = ADM_Py[   j*input_data.Detector_Number + i ]
            ADM_Pz2[i,j]   = ADM_Pz[   j*input_data.Detector_Number + i ]
            ADM_Jx2[i,j]   = ADM_Jx[   j*input_data.Detector_Number + i ]
            ADM_Jy2[i,j]   = ADM_Jy[   j*input_data.Detector_Number + i ]
            ADM_Jz2[i,j]   = ADM_Jz[   j*input_data.Detector_Number + i ]
            
    # 根据输入数据推算出探测器距离 | Deduce the detector distance from the input data
    Detector_Interval   = ( input_data.Detector_Rmax - input_data.Detector_Rmin ) / ( input_data.Detector_Number - 1 )
    Detector_Distance_R = input_data.Detector_Rmax - Detector_Interval * detector_number_i
            
    # 画出当前 detector 半径的 AMD 动量 | Plot the AMD momentum at the current detector radius
    plt.figure( figsize=(8,8) )                  
    plt.title(rf"ADM Mass and Momentum   $R = {Detector_Distance_R}\,M$", fontsize=18 )   
    plt.plot( time2[detector_number_i], ADM_mass2[detector_number_i], color='red',   label=r"$M_{\mathrm{ADM}}$", linewidth=2 )
    plt.plot( time2[detector_number_i], ADM_Px2[detector_number_i],   color='green', label=r"$P_x^{\mathrm{ADM}}$",   linewidth=2 )
    plt.plot( time2[detector_number_i], ADM_Py2[detector_number_i],   color='cyan',  label=r"$P_y^{\mathrm{ADM}}$",   linewidth=2 )
    plt.plot( time2[detector_number_i], ADM_Pz2[detector_number_i],   color='blue',  label=r"$P_z^{\mathrm{ADM}}$",   linewidth=2 )
    plt.xlabel( r"$t\ [M]$",            fontsize=16 )
    plt.ylabel( r"$M_{\mathrm{ADM}},\ P_i^{\mathrm{ADM}}\ [M]$", fontsize=16 )
    plt.legend( loc='upper right'               )
    plt.grid(   color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines
    plt.savefig( os.path.join(figure_outdir, "ADM_Mass_Dector_" + str(detector_number_i) + ".pdf") )
    
    # 画出当前 detector 半径的 AMD 角动量 | Plot the AMD angular momentum at the current detector radius
    plt.figure( figsize=(8,8) )                  
    plt.title(rf"ADM Angular Momentum   $R = {Detector_Distance_R}\,M$", fontsize=18 )   
    # plt.plot( time2[detector_number_i], ADM_mass2[detector_number_i], color='red',   label="ADM Mass", linewidth=2 )
    plt.plot( time2[detector_number_i], ADM_Jx2[detector_number_i],   color='green', label=r"$J_x^{\mathrm{ADM}}$",   linewidth=2 )
    plt.plot( time2[detector_number_i], ADM_Jy2[detector_number_i],   color='cyan',  label=r"$J_y^{\mathrm{ADM}}$",   linewidth=2 )
    plt.plot( time2[detector_number_i], ADM_Jz2[detector_number_i],   color='blue',  label=r"$J_z^{\mathrm{ADM}}$",   linewidth=2 )
    plt.xlabel( r"$t\ [M]$",                        fontsize=16 )
    plt.ylabel( r"$J_i^{\mathrm{ADM}}\ [M^2]$",     fontsize=16 )
    plt.legend( loc='upper right'                           )
    plt.grid(   color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines
    plt.savefig( os.path.join(figure_outdir, "ADM_Angular_Momentum_Dector_" + str(detector_number_i) + ".pdf") )
    

    if ( input_language == "Chinese" ):
        print( " 第 ", detector_number_i, " 个探测器半径数据画图完成 " )
        print(                                                        )
    elif ( input_language == "English" ):
        print( " ADM momentum plot has been finished, detector number =  ", detector_number_i )
        print(                                                                                )

    if ( detector_number_i == (input_data.Detector_Number-1) ):
        if ( input_language == "Chinese" ):
            print( " 对时空 ADM 质量和角动量的画图完成 " )
            print(                                  )
        elif ( input_language == "English" ):
            print( " The ADM mass and augular momentum plots have been finished " )
            print(                                                                )

    return
    
####################################################################################



####################################################################################

## 该函数对哈密顿约束违反性况画图 | This function plots the Hamiltonian constraint violation

def generate_constraint_check_plot( input_language, outdir, figure_outdir, input_level_number ):

    # 打开文件路径 | Open the file path
    file0 = os.path.join(outdir, "bssn_constraint.dat")

    if ( input_level_number == 0 ):
        if ( input_language == "Chinese" ):
            print(                             )
            print( " 对哈密顿约束违反性况进行画图 " )
            print(                             )
            print( " 对应数据文件为 ", file0     )
            print(                             )
        elif ( input_language == "English" ):
            print(                                                          )
            print( " Plotting the constraint violation for each grid level" )
            print(                                                          )
            print( " corresponding data file = ", file0                     )
            print(                                                          )

    if ( input_language == "Chinese" ):
        print( " 对第 ", input_level_number, " 层网格数据进行画图 " )
    elif ( input_language == "English" ):
        print( " Begin the constraint violation plot for grid level number =  ", input_level_number )
    
    # 读取整个文件数据，假设数据是以空格分隔的浮点数 | Read the whole file data, assuming the data are floats separated by spaces
    data = _loadtxt(file0)
    
    # 取出约束数据文件中各列的数据 | Extract the data of each column from the constraint data file
    time          = data[:,0]
    Constraint_H  = data[:,1]
    Constraint_Px = data[:,2]
    Constraint_Py = data[:,3]
    Constraint_Pz = data[:,4]
    Constraint_Gx = data[:,5]
    Constraint_Gy = data[:,6]
    Constraint_Gz = data[:,7]
    
    # 报错 | Error reporting
    # 这里 file0 只是个文件名，不涉及 file.open 操作 | Here file0 is only a file name and involves no file.open operation
    # file0.close()
    
    # 初始化各类数据 | Initialize the various kinds of data
    
    if (input_data.basic_grid_set == "Patch"):
        level_number = input_level_number   
        length0      = input_data.grid_level
        # python 中除法会返回浮点数，因此这里设置为整除 | Division in python returns a float, so integer division is used here
        length1      = len(time) // length0   
    elif (input_data.basic_grid_set == "Shell-Patch"):
        # 如果格点类型选择为 Shell-Patch，网格层数加 1 | If the grid type is set to Shell-Patch, add 1 to the number of grid levels
        level_number = input_level_number + 1
        length0      = input_data.grid_level + 1 
        # python 中除法会返回浮点数，因此这里设置为整除 | Division in python returns a float, so integer division is used here
        length1      = len(time) // length0   
    
    time2          = numpy.zeros( (length0, length1) )
    Constraint_H2  = numpy.zeros( (length0, length1) )
    Constraint_Px2 = numpy.zeros( (length0, length1) )
    Constraint_Py2 = numpy.zeros( (length0, length1) )
    Constraint_Pz2 = numpy.zeros( (length0, length1) )
    Constraint_Gx2 = numpy.zeros( (length0, length1) )
    Constraint_Gy2 = numpy.zeros( (length0, length1) )
    Constraint_Gz2 = numpy.zeros( (length0, length1) )
    
    # 将数据拆分为各探测器半径对应的数据 | Split the data into the parts corresponding to each detector radius
    for i in range(length0):
        for j in range(length1):
            time2[i,j]          = time[          j*length0 + i ]
            Constraint_H2[i,j]  = Constraint_H[  j*length0 + i ]
            Constraint_Px2[i,j] = Constraint_Px[ j*length0 + i ]
            Constraint_Py2[i,j] = Constraint_Py[ j*length0 + i ]
            Constraint_Pz2[i,j] = Constraint_Pz[ j*length0 + i ]
    
    # 画出最外 detector 半径的约束违反 | Plot the constraint violation at the outermost detector radius
    plt.figure( figsize=(8,8) )                    
    plt.title( rf"ADM Constraints   Grid Level $= {input_level_number}$", fontsize=18 )   
    plt.plot( time2[level_number], Constraint_H2[level_number],  color='red',   label=r"$\mathcal{H}$",  linewidth=2 )
    plt.plot( time2[level_number], Constraint_Px2[level_number], color='green', label=r"$P_x$", linewidth=2 )
    plt.plot( time2[level_number], Constraint_Py2[level_number], color='cyan',  label=r"$P_y$", linewidth=2 )
    plt.plot( time2[level_number], Constraint_Pz2[level_number], color='blue',  label=r"$P_z$", linewidth=2 )
    plt.xlabel( r"$t\ [M]$",          fontsize=16 )
    plt.ylabel( r"$\mathcal{H},\ P_i$", fontsize=16 )
    plt.legend( loc='upper right'             )
    plt.grid(   color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show grid lines
    plt.savefig( os.path.join(figure_outdir, "ADM_Constraint_Grid_Level_" + str(input_level_number) + ".pdf") )
    

    if ( input_language == "Chinese" ):
        print( " 第 ", input_level_number, " 层网格数据的约束违反情况的画图完成 " )
        print(                                                                  )
    elif ( input_language == "English" ):
        print( " Constraint violation plot has been finished, grid level number = ", input_level_number )
        print(                                                                                          )
    
    if ( input_level_number == (input_data.grid_level-1) ):
        if ( input_language == "Chinese" ):
            print( " 对约束违反情况的画图完成 " )
            print(                          )
        elif ( input_language == "English" ):
            print( " Constraint violation plot has been finished " )
            print(                                                 )

    return

####################################################################################



####################################################################################

# 单独使用的例子 | Example of standalone usage
'''
outdir = "./GW190521-Hierarchical/AMSS_NCKU_output/"
figure_dir = "./GW190521-Hierarchical/figure/"

input_language = 'English'

generate_puncture_orbit_plot(    input_language, outdir, figure_dir )
generate_puncture_orbit_plot3D(  input_language, outdir, figure_dir )
generate_puncture_distence_plot( input_language, outdir, figure_dir )

for i in range(input_data.grid_level):
    generate_constraint_check_plot( input_language, outdir, figure_dir, i )

for i in range(input_data.Detector_Number):
    generate_ADMmass_plot( input_language, outdir, figure_dir, i )

for i in range(input_data.Detector_Number):
    generate_gravitational_wave_psi4_plot( input_language, outdir, figure_dir, i )
'''
####################################################################################



####################################################################################

## 单独使用本文件时直接运行即可，数据与图片目录取自输入文件 AMSS_NCKU_Input.py
## When using this file standalone, just run it; the data and figure directories are taken from the input file AMSS_NCKU_Input.py

if ( __name__ == "__main__" ):

    ## 数据目录为运行目录下的 AMSS_NCKU_output/binary_output | The data directory is AMSS_NCKU_output/binary_output under the running directory
    outdir     = os.path.join( input_data.File_directory, "AMSS_NCKU_output", input_data.Output_directory )

    ## 图片输出到运行目录下的 figure 文件夹 | The figures are saved into the folder "figure" under the running directory
    figure_dir = os.path.join( input_data.File_directory, "figure" )

    input_language = "Chinese"

    ## 画出黑洞轨迹图 | Plot the black-hole trajectory
    generate_puncture_orbit_plot(    input_language, outdir, figure_dir )
    generate_puncture_orbit_plot3D(  input_language, outdir, figure_dir )

    ## 画出黑洞间距随时间的变化图 | Plot the black-hole separation versus time
    generate_puncture_distence_plot( input_language, outdir, figure_dir )

    ## 画出各层网格约束违反性况的变化图 | Plot the constraint violation of each grid level versus time
    for i in range( input_data.grid_level ):
        generate_constraint_check_plot( input_language, outdir, figure_dir, i )

    ## 画出时空 ADM 质量和角动量的变化图 | Plot the ADM mass and angular momentum of the spacetime versus time
    for i in range( input_data.Detector_Number ):
        generate_ADMmass_plot( input_language, outdir, figure_dir, i )

    ## 画出各探测器半径的引力波波形图 | Plot the gravitational-wave waveform of each detector radius
    for i in range( input_data.Detector_Number ):
        generate_gravitational_wave_psi4_plot( input_language, outdir, figure_dir, i )

####################################################################################


