
#################################################
##
## 这个文件为黑洞的轨迹制作 GIF 动图（二维和三维） | This file makes GIF animations of the black holes' trajectories (2D and 3D)
## 小曲 | XiaoQu
## 2026/10/25
##
#################################################

import os                                          ## 导入 os 包进行系统操作 | Import the os package for system operations
import numpy                                       ## 导入 numpy 包进行数组的操作 | Import the numpy package for array operations
import matplotlib                                  ## 导入 matplotlib 包 | Import the matplotlib package
matplotlib.use('Agg')                              ## 强制使用无界面的 Agg 后端，保证在无显示环境（超算、后台）也能出图 | Force the headless Agg backend so that figures can be produced without a display (supercomputers, background jobs)
import matplotlib.pyplot    as     plt             ## 导入 matplotlib 包进行画图 | Import the matplotlib package for plotting
from   mpl_toolkits.mplot3d import Axes3D          ## 画 3 维图需要 | Needed for 3D plotting
import matplotlib.animation                        ## 导入 matplotlib 的动画模块，用来合成 GIF | Import the animation module of matplotlib for making GIFs

import AMSS_NCKU_Input as input_data               ## 导入输入文件 | Import the input file



## GIF 动图的总帧数 | Total number of frames of the GIF animation
## 数据只有每隔 Check_Time 一行，这里在时间上插值加密到该帧数，使动画平滑 | The data only have one row every Check_Time, so they are interpolated in time up to this number to make the animation smooth
gif_total_frames = 200

## GIF 的帧率（每秒显示的帧数），200 帧 × 20 帧率 ≈ 10 秒 | Frame rate of the GIF (frames per second); 200 frames at 20 fps ≈ 10 seconds
fps_set = 20

## GIF 图片的分辨率（DPI）与大小 | The resolution (DPI) and the size of the GIF figure
gif_dpi     = 100
figure_size = (8, 8)

## 3 维动图的观察视角（仰角与方位角） | The viewing angles (elevation and azimuth) of the 3D animation
view_elevation_3d = 30
view_azimuth_3d   = -60


####################################################################################

## 该函数读取黑洞轨迹数据文件 bssn_BH.dat | This function reads the black hole trajectory data file bssn_BH.dat
## 文件每行为 time x1 y1 z1 x2 y2 z2 ...，共 1 + 3 × puncture_number 列 | Each row is time x1 y1 z1 x2 y2 z2 ..., 1 + 3 × puncture_number columns

def read_trajectory_data( input_language, outdir ):

    # 打开文件路径 | Open the file path
    file0 = os.path.join( outdir, "bssn_BH.dat" )

    if ( input_language == "Chinese" ):
        print( " 对应数据文件为 ",              file0 )
    elif ( input_language == "English" ):
        print( " Corresponding data file = ", file0 )

    # 文件不存在时报错 | Raise an error when the file does not exist
    if ( not os.path.isfile(file0) ):
        if ( input_language == "Chinese" ):
            raise FileNotFoundError( f" 找不到黑洞轨迹数据文件：{file0} " )
        elif ( input_language == "English" ):
            raise FileNotFoundError( f" The black hole trajectory data file is not found: {file0} " )

    # 读取整个文件数据，假设数据是以空格分隔的浮点数；只有一行数据时也保证返回二维数组 | Read the whole file data, assuming the data are floats separated by spaces; always return a 2-D array even for a single data row
    data = numpy.atleast_2d( numpy.loadtxt(file0) )

    return data

####################################################################################

## 该函数把轨迹数据在时间上线性插值加密到指定帧数 | This function interpolates the trajectory data linearly in time up to the given number of frames
## bssn_BH.dat 每隔 Check_Time 才有一行，直接当帧会太少，插值后动画更平滑 | bssn_BH.dat only has one row every Check_Time, which is too few frames; the interpolation makes the animation smoother

def interpolate_trajectory( data, n_frames ):

    # 原始时间列，并生成等间隔的新时刻 | The original time column, and the new equally spaced times
    time  = data[:, 0]
    t_new = numpy.linspace( time[0], time[-1], n_frames )

    # 对时间列和每个坐标列分别插值 | Interpolate the time column and every coordinate column
    interpolated         = numpy.zeros( (n_frames, data.shape[1]) )
    interpolated[:, 0]   = t_new
    for col in range( 1, data.shape[1] ):
        interpolated[:, col] = numpy.interp( t_new, time, data[:, col] )

    return interpolated

####################################################################################

## 该函数把若干黑洞的轨迹动画存成 GIF（二维通用内核） | This function saves the trajectory animation of the black holes as a GIF (the common 2D kernel)
## x_list / y_list 分别是每个黑洞的横、纵坐标数组 | x_list / y_list are the arrays of the horizontal and vertical coordinates of each black hole

def generate_trajectory_gif_2d( input_language, figure_outdir, gif_name, time, x_list, y_list, x_label, y_label, gif_title, label_list = None ):

    # 动画的黑洞数目与帧数 | The number of black holes and the number of frames of the animation
    BH_number = len( x_list )
    n_frames  = len( time     )

    # 设定曲线的颜色（与静态轨迹图一致） | Set the colors of the curves (the same as the static trajectory plots)
    line_color = [ 'red', 'green', 'blue', 'black', 'gray', 'cyan', 'pink', 'magenta', 'yellow', 'navy' ]

    # 创建图与坐标轴 | Create the figure and the axis
    fig, ax = plt.subplots( figsize=figure_size )
    ax.set_title( gif_title, fontsize=18 )

    # 为每个黑洞创建一条轨迹线和当前位置的标记点 | Create a trajectory line and a marker of the current position for each black hole
    line_list   = []
    marker_list = []
    for i in range( BH_number ):
        ## 不指定 label_list 时默认按黑洞编号生成图例 | When label_list is not given, the legend labels are generated by the black hole numbers by default
        if ( label_list is None ):
            label_i = f"Black Hole {i+1}"
        else:
            label_i = label_list[i]
        line,   = ax.plot( [], [], color=line_color[i], linewidth=2, label=label_i )
        marker, = ax.plot( [], [], color=line_color[i], linestyle='none', marker='o', markersize=8 )
        line_list.append( line   )
        marker_list.append( marker )

    # 显示当前物理时间的文字（放在左上角，避开右上角的图例） | The text showing the current physical time (upper left, away from the legend at the upper right)
    time_text = ax.text( 0.03, 0.95, "", transform=ax.transAxes, ha='left', va='top', fontsize=14 )

    # 坐标轴的范围按完整轨迹预先固定，动画过程中保持不变 | The axis limits are fixed by the full trajectory and kept unchanged during the animation
    x_all = numpy.concatenate( x_list )
    y_all = numpy.concatenate( y_list )
    Xmin  = min( min(x_all)-2.0, -3.0 )
    Xmax  = max( max(x_all)+2.0, +3.0 )
    Ymin  = min( min(y_all)-2.0, -3.0 )
    Ymax  = max( max(y_all)+2.0, +3.0 )
    ax.set_xlim( Xmin, Xmax )
    ax.set_ylim( Ymin, Ymax )

    # 坐标轴标签、图例和网格线 | The axis labels, the legend and the grid lines
    ax.set_xlabel( x_label, fontsize=16 )
    ax.set_ylabel( y_label, fontsize=16 )
    ax.legend( loc='upper right' )
    ax.grid( color='gray', linestyle='--', linewidth=0.5 )

    # ----------------------------------------

    ## 动画初始帧：轨迹线和标记点都为空 | The initial frame of the animation: empty lines and markers

    def init_func( ):

        for i in range( BH_number ):
            line_list[i]  .set_data( [], [] )
            marker_list[i].set_data( [], [] )
        time_text.set_text( "" )
        return line_list + marker_list + [time_text]

    ## 动画第 frame 帧：轨迹线从起点画到当前时刻，标记点位于当前位置 | The frame-th frame: each line is drawn from the beginning to the current time, the marker sits at the current position

    def update_func( frame ):

        for i in range( BH_number ):
            line_list[i]  .set_data( x_list[i][:frame+1], y_list[i][:frame+1] )
            marker_list[i].set_data( [x_list[i][frame]], [y_list[i][frame]] )
        time_text.set_text( f" t = {time[frame]:.1f} M " )
        return line_list + marker_list + [time_text]

    # ----------------------------------------

    # 用 FuncAnimation 合成动画并保存为 GIF | Compose the animation with FuncAnimation and save it as a GIF
    animation = matplotlib.animation.FuncAnimation( fig, update_func, init_func=init_func,
                                                    frames=n_frames, blit=False, cache_frame_data=False )

    ## 每生成若干帧在屏幕上报告一次进度 | Report the progress on the screen every few frames
    def progress_callback( frame_index, total_frames ):
        if ( frame_index % 50 == 0 ):
            if ( input_language == "Chinese" ):
                print( f"   已生成第 {frame_index} / {total_frames} 帧 " )
            elif ( input_language == "English" ):
                print( f"   frame {frame_index} / {total_frames} has been generated " )
        return

    animation.save( os.path.join(figure_outdir, gif_name), writer=matplotlib.animation.PillowWriter(fps=fps_set),
                    dpi=gif_dpi, progress_callback=progress_callback )

    plt.close( fig )

    return

####################################################################################

## 该函数为黑洞轨迹制作二维 GIF 动图 | This function makes the 2D GIF animations of the black holes' trajectory
## 依次生成 XY、XZ、YZ 三个投影平面和黑洞相对轨迹 (x2-x1, y2-y1) 的动图 | It generates the GIFs of the XY, XZ and YZ projections and of the relative trajectory (x2-x1, y2-y1)

def generate_puncture_orbit_gif_2d( input_language, outdir, figure_outdir ):

    if ( input_language == "Chinese" ):
        print(                                )
        print( " 正在对黑洞轨迹制作二维 GIF 动图 " )
        print(                                )
    elif ( input_language == "English" ):
        print(                                                          )
        print( " Making the GIF animation of the black holes' trajectory (2D) " )
        print(                                                          )

    # 读取数据并在时间上插值加密 | Read the data and interpolate them in time
    data  = read_trajectory_data( input_language, outdir )
    data  = interpolate_trajectory( data, gif_total_frames )
    time  = data[:, 0]

    # 每个黑洞的三维坐标 | The 3D coordinates of each black hole
    BH_x = [ data[:, 3*i+1] for i in range(input_data.puncture_number) ]
    BH_y = [ data[:, 3*i+2] for i in range(input_data.puncture_number) ]
    BH_z = [ data[:, 3*i+3] for i in range(input_data.puncture_number) ]

    # 生成三个投影平面的动图 | Make the GIFs of the three projected planes
    generate_trajectory_gif_2d( input_language, figure_outdir, "BH_Trajectory_XY.gif", time,
                                 BH_x, BH_y, r"$x/M$", r"$y/M$", " Black Hole Trajectory " )
    generate_trajectory_gif_2d( input_language, figure_outdir, "BH_Trajectory_XZ.gif", time,
                                 BH_x, BH_z, r"$x/M$", r"$z/M$", " Black Hole Trajectory " )
    generate_trajectory_gif_2d( input_language, figure_outdir, "BH_Trajectory_YZ.gif", time,
                                 BH_y, BH_z, r"$y/M$", r"$z/M$", " Black Hole Trajectory " )

    # 生成黑洞相对轨迹 (x2-x1, y2-y1) 的动图（至少要有两个黑洞） | Make the GIF of the relative trajectory (x2-x1, y2-y1) (at least two black holes are needed)
    if ( input_data.puncture_number >= 2 ):
        generate_trajectory_gif_2d( input_language, figure_outdir, "BH_Trajectory_21_XY.gif", time,
                                    [BH_x[1]-BH_x[0]], [BH_y[1]-BH_y[0]],
                                    r"$(x_2 - x_1)/M$", r"$(y_2 - y_1)/M$", "Black Hole Relative Trajectory",
                                    label_list = ["Black Hole 2 - Black Hole 1"] )

    if ( input_language == "Chinese" ):
        print(                            )
        print( " 黑洞轨迹二维 GIF 动图制作完成 " )
        print(                            )
    elif ( input_language == "English" ):
        print(                                                                    )
        print( " The GIF animation of the black holes' trajectory has been finished (2D) " )
        print(                                                                    )

    return

####################################################################################

## 该函数为黑洞轨迹制作三维 GIF 动图 | This function makes the 3D GIF animation of the black holes' trajectory
## 动画中视角固定，轨迹随时间逐渐延伸，黑洞标记随之移动 | The viewing angle is fixed in the animation, the trajectories extend with time and the markers move along

def generate_puncture_orbit_gif_3d( input_language, outdir, figure_outdir ):

    if ( input_language == "Chinese" ):
        print(                                )
        print( " 正在对黑洞轨迹制作三维 GIF 动图 " )
        print(                                )
    elif ( input_language == "English" ):
        print(                                                          )
        print( " Making the GIF animation of the black holes' trajectory (3D) " )
        print(                                                          )

    # 读取数据并在时间上插值加密 | Read the data and interpolate them in time
    data  = read_trajectory_data( input_language, outdir )
    data  = interpolate_trajectory( data, gif_total_frames )
    time  = data[:, 0]

    # 每个黑洞的三维坐标 | The 3D coordinates of each black hole
    BH_x = [ data[:, 3*i+1] for i in range(input_data.puncture_number) ]
    BH_y = [ data[:, 3*i+2] for i in range(input_data.puncture_number) ]
    BH_z = [ data[:, 3*i+3] for i in range(input_data.puncture_number) ]

    # 动画的黑洞数目与帧数 | The number of black holes and the number of frames of the animation
    BH_number = input_data.puncture_number
    n_frames  = len(time)

    # 设定曲线的颜色（与静态轨迹图一致） | Set the colors of the curves (the same as the static trajectory plots)
    line_color = [ 'red', 'green', 'blue', 'black', 'gray', 'cyan', 'pink', 'magenta', 'yellow', 'navy' ]

    # 创建图与 3 维坐标轴 | Create the figure and the 3D axis
    fig = plt.figure( figsize=figure_size )
    ax  = fig.add_subplot( 111, projection='3d' )
    ax.set_title( " Black Hole Trajectory ", fontsize=18 )
    ax.view_init( elev=view_elevation_3d, azim=view_azimuth_3d )

    # 为每个黑洞创建一条轨迹线和当前位置的标记点 | Create a trajectory line and a marker of the current position for each black hole
    line_list   = []
    marker_list = []
    for i in range( BH_number ):
        line,   = ax.plot( [], [], [], color=line_color[i], linewidth=2, label=f"Black Hole {i+1}" )
        marker, = ax.plot( [], [], [], color=line_color[i], linestyle='none', marker='o', markersize=8 )
        line_list.append( line   )
        marker_list.append( marker )

    # 显示当前物理时间的文字 | The text showing the current physical time
    time_text = ax.text2D( 0.03, 0.95, "", transform=ax.transAxes, ha='left', va='top', fontsize=14 )

    # 坐标轴的范围按完整轨迹预先固定 | The axis limits are fixed by the full trajectory
    Xmin = min( min( [min(x) for x in BH_x] )-2.0, -3.0 )
    Xmax = max( max( [max(x) for x in BH_x] )+2.0, +3.0 )
    Ymin = min( min( [min(y) for y in BH_y] )-2.0, -3.0 )
    Ymax = max( max( [max(y) for y in BH_y] )+2.0, +3.0 )
    Zmin = min( min( [min(z) for z in BH_z] )-2.0, -3.0 )
    Zmax = max( max( [max(z) for z in BH_z] )+2.0, +3.0 )
    ax.set_xlim( [Xmin, Xmax] )
    ax.set_ylim( [Ymin, Ymax] )
    ax.set_zlim( [Zmin, Zmax] )

    # 三个方向等比例，轨迹形状不因坐标范围不同而失真 | Equal aspect ratio of the three directions, so the shape of the trajectory is not distorted by different axis ranges
    ax.set_box_aspect( (Xmax-Xmin, Ymax-Ymin, Zmax-Zmin) )

    # 坐标轴标签与图例 | The axis labels and the legend
    ax.set_xlabel( r"$x/M$", fontsize=16 )
    ax.set_ylabel( r"$y/M$", fontsize=16 )
    ax.set_zlabel( r"$z/M$", fontsize=16 )
    ax.legend(     loc='upper right'             )

    # ----------------------------------------

    ## 动画初始帧：轨迹线和标记点都为空 | The initial frame of the animation: empty lines and markers

    def init_func( ):

        for i in range( BH_number ):
            line_list[i]  .set_data( [], [] )
            line_list[i]  .set_3d_properties( [] )
            marker_list[i].set_data( [], [] )
            marker_list[i].set_3d_properties( [] )
        time_text.set_text( "" )
        return line_list + marker_list + [time_text]

    ## 动画第 frame 帧：轨迹线从起点画到当前时刻，标记点位于当前位置 | The frame-th frame: each line is drawn from the beginning to the current time, the marker sits at the current position

    def update_func( frame ):

        for i in range( BH_number ):
            line_list[i].set_data( BH_x[i][:frame+1], BH_y[i][:frame+1] )
            line_list[i].set_3d_properties( BH_z[i][:frame+1] )
            marker_list[i].set_data( [BH_x[i][frame]], [BH_y[i][frame]] )
            marker_list[i].set_3d_properties( [BH_z[i][frame]] )
        time_text.set_text( f" t = {time[frame]:.1f} M " )
        return line_list + marker_list + [time_text]

    # ----------------------------------------

    # 用 FuncAnimation 合成动画并保存为 GIF | Compose the animation with FuncAnimation and save it as a GIF
    animation = matplotlib.animation.FuncAnimation( fig, update_func, init_func=init_func,
                                                    frames=n_frames, blit=False, cache_frame_data=False )

    ## 每生成若干帧在屏幕上报告一次进度 | Report the progress on the screen every few frames
    def progress_callback( frame_index, total_frames ):
        if ( frame_index % 50 == 0 ):
            if ( input_language == "Chinese" ):
                print( f"   已生成第 {frame_index} / {total_frames} 帧 " )
            elif ( input_language == "English" ):
                print( f"   frame {frame_index} / {total_frames} has been generated " )
        return

    animation.save( os.path.join(figure_outdir, "BH_Trajectory_3D.gif"), writer=matplotlib.animation.PillowWriter(fps=fps_set),
                    dpi=gif_dpi, progress_callback=progress_callback )

    plt.close( fig )

    if ( input_language == "Chinese" ):
        print(                            )
        print( " 黑洞轨迹三维 GIF 动图制作完成 " )
        print(                            )
    elif ( input_language == "English" ):
        print(                                                                    )
        print( " The GIF animation of the black holes' trajectory has been finished (3D) " )
        print(                                                                    )

    return

####################################################################################

## 单独使用本脚本时直接运行即可，数据与图片目录取自输入文件 AMSS_NCKU_Input.py
## When using this file standalone, just run it; the data and figure directories are taken from the input file AMSS_NCKU_Input.py

if ( __name__ == "__main__" ):

    ## 数据目录为运行目录下的 AMSS_NCKU_output/binary_output | The data directory is AMSS_NCKU_output/binary_output under the running directory
    outdir     = os.path.join( input_data.File_directory, "AMSS_NCKU_output", input_data.Output_directory )

    ## 图片输出到运行目录下的 figure 文件夹 | The figures are saved into the folder "figure" under the running directory
    figure_dir = os.path.join( input_data.File_directory, "figure" )

    generate_puncture_orbit_gif_2d( "Chinese", outdir, figure_dir )
    generate_puncture_orbit_gif_3d( "Chinese", outdir, figure_dir )

####################################################################################

# 单独对任意已有输出目录制作动图的例子 | Example of making the animations for any existing output directory
'''
outdir     = "./GW190521-Hierarchical/AMSS_NCKU_output/binary_output"
figure_dir = "./GW190521-Hierarchical/figure"

input_language = 'English'

generate_puncture_orbit_gif_2d( input_language, outdir, figure_dir )
generate_puncture_orbit_gif_3d( input_language, outdir, figure_dir )
'''
####################################################################################
