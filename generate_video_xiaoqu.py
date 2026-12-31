
#################################################
##
## 这个文件用于生成 AMSS-NCKU 数值相对论计算结果的视频 | This file generates videos of the AMSS-NCKU numerical relativity results
## 小曲 | XiaoQu
## 2026/02/27
##
#################################################

import os
import shutil
import gc
import cv2
import numpy
import re

import AMSS_NCKU_Input as input_data



## 图片帧率（每秒显示的图片数量） | Frame rate of the images (number of images displayed per second)
## 你可以根据需要调整这个值 | You can adjust this value as needed

fps_set = 4


####################################################################################

## 该函数根据二进制数据画出所有二维图 | This function draws all two-dimensional plots from the binary data

def generate_binary_data_video( input_language, figure_outdir, video_outdir ):


    if ( input_language == "Chinese" ):
        print(                                             )
        print( " 开始对 AMSS-NCKU 程序输出的二进制数据制作动画 " )
        print(                                             )
    elif ( input_language == "English" ):
        print(                                                               )
        print( " Beginning the AMSS-NCKU Binary Data Plotting From Figures " )
        print(                                                               )

    ###########################################

    ## 根据输入文件的输出格式设定，在对应的图片目录中查找并生成视频
    ## Locate the figure directories according to the output-format setting in the input file
    ## C-bin 图在 figure/ 原有目录；vtk/hdf5/all 格式的自动画图分别位于
    ## figure/"VTK plot"/"HDF5 plot" 子目录（其 levelXX/XY plot/... 目录结构与 C-bin 完全一致）
    ## C-bin figures live directly under figure/; the vtk/hdf5/all-format plots
    ## live under the figure/"VTK plot"/"HDF5 plot" subdirectories (whose
    ## levelXX/XY plot/... layout is identical to the C-bin one).
    output_format = getattr( input_data, "output_binary_format", "C-bin-format" )

    format_bases = []
    if ( output_format in ("C-bin-format", "all-format") ):
        format_bases.append( ( "C-bin", figure_outdir, video_outdir ) )
    if ( output_format in ("vtk-format", "all-format") ):
        format_bases.append( ( "VTK",  os.path.join( figure_outdir, "VTK plot"  ), os.path.join( video_outdir, "VTK plot"  ) ) )
    if ( output_format in ("hdf5-format", "all-format") ):
        format_bases.append( ( "HDF5", os.path.join( figure_outdir, "HDF5 plot" ), os.path.join( video_outdir, "HDF5 plot" ) ) )

    for ( format_tag, figure_base, video_base ) in format_bases:

        ## 该格式的图片目录不存在时，提示并跳过 | Skip with a notice when the figure directory of this format is absent
        if not os.path.isdir( figure_base ):
            if input_language == "Chinese":
                print( " 未找到 " + format_tag + " 格式对应的图片目录，跳过其视频的生成：", figure_base )
                print(                                                                                )
            elif input_language == "English":
                print( " Figure directory for " + format_tag + " data not found; skip its video generation: ", figure_base )
                print(                                                                                                     )
            continue

        ## 生成该格式的视频根目录 | Create the video base directory of this format
        os.makedirs( video_base, exist_ok=True )

        ## 对该格式的图片制作动画 | Make the animations for this format
        generate_binary_data_video_of_base( input_language, figure_base, video_base )

    return


####################################################################################



####################################################################################

## 对某一格式（C-bin / VTK / HDF5）的图片制作动画；两种格式的图片目录结构完全一致
## Make the animations of one format (C-bin / VTK / HDF5); the figure-directory
## layouts of the formats are identical.

####################################################################################


def generate_binary_data_video_of_base( input_language, figure_outdir, video_outdir ):

    ###########################################

    ## 设定画图的文件夹目录 | Set the directory of the plotting folder
    
    ## 每个 puncture 的移动层数（支持逐 puncture 设置；标量广播为等长列表） | per-puncture moving levels (a scalar input is broadcast to a list)
    moving_grid_level_k = [ input_data.moving_grid_level  ]*input_data.puncture_number if isinstance( input_data.moving_grid_level,  int ) else list( input_data.moving_grid_level )
    max_moving_level    = max( moving_grid_level_k )
    ## 每个全局移动层上实际存在的 puncture 列表 | punctures actually present at each global moving level
    level_puncture_map  = [ [ k for k in range(input_data.puncture_number) if j < moving_grid_level_k[k] ] for j in range(max_moving_level) ]

    ## 利用 numpy 设置空数组，用于存放字符串 | Use numpy to set up empty arrays for storing strings
    ## 设置 dtype='U200'，确保存放的是字符串，长度为 200（防止长度不够） | Set dtype='U200' to ensure that strings of length 200 are stored (to avoid that the length is insufficient)
    figure_outdir_static  = numpy.empty( input_data.static_grid_level, dtype='U200' )
    figure_outdir_moving  = numpy.empty( max_moving_level, dtype='U200' )
    figure_outdir_moving2 = numpy.empty( (max_moving_level, input_data.puncture_number), dtype='U200' )

    ## 设置每层网格画图文件夹的目录 | Set the directory of the plotting folder of each grid level
    for i in range(input_data.static_grid_level):
        figure_outdir_static[i] = os.path.join( figure_outdir, "level" + str(i) )
    for i in range(max_moving_level):
        j = i + input_data.static_grid_level
        for k in level_puncture_map[i]:
            figure_outdir_moving[i] = os.path.join( figure_outdir, "level" + str(j) )
            figure_outdir_moving2[i,k] = os.path.join( figure_outdir_moving[i], "puncture" + str(k) )

    ## 设定产生视频的文件夹目录 | Set the directory of the folder for generating videos

    ## 利用 numpy 设置空数组，用于存放字符串 | Use numpy to set up empty arrays for storing strings
    ## 设置 dtype='U200'，确保存放的是字符串，长度为 200（防止长度不够） | Set dtype='U200' to ensure that strings of length 200 are stored (to avoid that the length is insufficient)
    video_outdir_static  = numpy.empty( input_data.static_grid_level, dtype='U200' )
    video_outdir_moving  = numpy.empty( max_moving_level, dtype='U200' )
    video_outdir_moving2 = numpy.empty( (max_moving_level, input_data.puncture_number), dtype='U200' )

    ## 设置每层网格画图文件夹的目录 | Set the directory of the plotting folder of each grid level
    for i in range(input_data.static_grid_level):
        video_outdir_static[i] = os.path.join( video_outdir, "level" + str(i) )
    for i in range(max_moving_level):
        j = i + input_data.static_grid_level
        for k in level_puncture_map[i]:
            video_outdir_moving[i] = os.path.join( video_outdir, "level" + str(j) )
            video_outdir_moving2[i,k] = os.path.join( video_outdir_moving[i], "puncture" + str(k) )


    ###########################################

    ## 如果输入文件中 plot_binary_data_level 设定为 "All-Level"，对所有网格层的二进制和数据制作动画 | If plot_binary_data_level in the input file is set to "All-Level", make animations of the binary data of all grid levels

    if (input_data.plot_binary_data_level == "All-Level"): 
        
        ## 对固定网格层的二进制数制作动画 | Make animations of the binary data of the static grid levels
        for i in range(input_data.static_grid_level):
            
            ## 生成该层二进制数据制作动画的文件夹目录 | Create the directory of the folder for the animation of this level's binary data
            os.mkdir( video_outdir_static[i] )
            
            ## 生成该层二进制数据制作动画的各种子文件夹目录 | Create the directories of the various subfolders for the animation of this level's binary data
            generate_binary_data_video_directory( video_outdir_static[i] )

            ## 对该固定网格层的二进制数据制作动画 | Make an animation of the binary data of this static grid level
            generate_vedio_from_each_level( input_language, i, 0, figure_outdir_static[i], video_outdir_static[i] )

        ## 对移动网格层的二进制数制作动画（只处理实际存在的 (层, puncture) 对） | Make animations of the moving levels (only the (level, puncture) pairs that exist)
        for i in range(max_moving_level):

            ## 生成该层二进制数据制作动画的文件夹目录 | Create the directory of the folder for the animation of this level's binary data
            os.mkdir( video_outdir_moving[i] )

            j = i + input_data.static_grid_level

            for k in level_puncture_map[i]:

                ## 生成该层二进制数据制作动画的各种子文件夹目录 | Create the directories of the various subfolders for the animation of this level's binary data
                os.mkdir( video_outdir_moving2[i,k] )
                generate_binary_data_video_directory( video_outdir_moving2[i,k] )

                ## 对该移动网格层的二进制数据制作动画 | Make an animation of the binary data of this moving grid level
                generate_vedio_from_each_level( input_language, i, k, figure_outdir_moving2[i,k], video_outdir_moving2[i,k] )

    ###########################################

    ## 如果输入文件中 plot_binary_data_level 设定为 "Single-Level"，对设定的网格层的二进制和数据制作动画 | If plot_binary_data_level in the input file is set to "Single-Level", make animations of the binary data of the specified grid level

    elif (input_data.plot_binary_data_level == "Single-Level"):

        ## 设定的网格层在固定网格层 | The specified grid level is among the static grid levels
        if (input_data.plot_binary_data_levelnumber < input_data.static_grid_level):

            ## 生成该层二进制数据制作动画的文件夹目录 | Create the directory of the folder for the animation of this level's binary data
            os.mkdir( video_outdir_static[input_data.plot_binary_data_levelnumber] )
            
            ## 生成该层二进制数据制作动画的各种子文件夹目录 | Create the directories of the various subfolders for the animation of this level's binary data
            generate_binary_data_video_directory( video_outdir_static[i] )

            ## 对该固定网格层的二进制数据制作动画 | Make an animation of the binary data of this static grid level
            generate_vedio_from_each_level( input_language, input_data.plot_binary_data_levelnumber, figure_outdir_static[input_data.plot_binary_data_levelnumber] )

        ## 设定的网格层在移动网格层 | The specified grid level is among the moving grid levels
        elif ( input_data.plot_binary_data_levelnumber < input_data.grid_level ):

            j = input_data.plot_binary_data_levelnumber - input_data.static_grid_level

            ## 生成该层二进制数据制作动画的文件夹目录 | Create the directory of the folder for the animation of this level's binary data
            os.mkdir( video_outdir_moving[j] )

            for k in level_puncture_map[j]:

                ## 生成该层二进制数据制作动画的各种子文件夹目录 | Create the directories of the various subfolders for the animation of this level's binary data
                os.mkdir( video_outdir_moving2[j,k] )
                generate_binary_data_video_directory( video_outdir_moving2[j,k] )

                ## 对该移动网格层的二进制数据制作动画 | Make an animation of the binary data of this moving grid level
                generate_vedio_from_each_level( input_language, j, k, figure_outdir_moving2[j,k], video_outdir_moving2[j,k] )


    ###########################################

    if ( input_language == "Chinese" ):
        print(                          )
        print( " 二进制数据制作动画已完成 " )
        print(                          )
    elif ( input_language == "English" ):
        print(                                              )
        print( " Video for Binary Data Has been Generated " )
        print(                                              )

    return

####################################################################################




####################################################################################

## 该函数生成若干文件夹存放二进制数据对应的动画 | This function creates several folders to store the animations of the binary data

def generate_binary_data_video_directory( video_outdir ):

    ## 设定文件夹目录 | Set the directory of the folder
    video_outdir_xy = os.path.join( video_outdir, "XY video" )
    video_outdir_xz = os.path.join( video_outdir, "XZ video" )
    video_outdir_yz = os.path.join( video_outdir, "YZ video" )
    
    surface_plot_video_outdir_xy = os.path.join( video_outdir_xy, "surface plot video" )
    surface_plot_video_outdir_xz = os.path.join( video_outdir_xz, "surface plot video" )
    surface_plot_video_outdir_yz = os.path.join( video_outdir_yz, "surface plot video" )
    
    density_plot_video_outdir_xy = os.path.join( video_outdir_xy, "density plot video" )
    density_plot_video_outdir_xz = os.path.join( video_outdir_xz, "density plot video" )
    density_plot_video_outdir_yz = os.path.join( video_outdir_yz, "density plot video" )

    contour_plot_video_outdir_xy = os.path.join( video_outdir_xy, "contour plot video" )
    contour_plot_video_outdir_xz = os.path.join( video_outdir_xz, "contour plot video" )
    contour_plot_video_outdir_yz = os.path.join( video_outdir_yz, "contour plot video" )
    
    ## 根据输入文件设定生成对应的文件夹 | Create the corresponding folders according to the input-file settings

    if (input_data.plot_binary_data_set == "xy-xz-yz-plot"):
        
        os.mkdir( video_outdir_xy )
        os.mkdir( video_outdir_xz )
        os.mkdir( video_outdir_yz )

        os.mkdir( surface_plot_video_outdir_xy )
        os.mkdir( surface_plot_video_outdir_xz )
        os.mkdir( surface_plot_video_outdir_yz )

        os.mkdir( density_plot_video_outdir_xy )
        os.mkdir( density_plot_video_outdir_xz )
        os.mkdir( density_plot_video_outdir_yz )

        os.mkdir( contour_plot_video_outdir_xy )
        os.mkdir( contour_plot_video_outdir_xz )
        os.mkdir( contour_plot_video_outdir_yz )

    elif (input_data.plot_binary_data_set == "xy-plot"):

        os.mkdir( video_outdir_xy )

        os.mkdir( surface_plot_video_outdir_xy )
        os.mkdir( density_plot_video_outdir_xy )
        os.mkdir( contour_plot_video_outdir_xy )

    elif (input_data.plot_binary_data_set == "xz-plot"):

        os.mkdir( video_outdir_xz )

        os.mkdir( surface_plot_video_outdir_xz )
        os.mkdir( density_plot_video_outdir_xz )
        os.mkdir( contour_plot_video_outdir_yz )

    elif (input_data.plot_binary_data_set == "yz-plot"):

        os.mkdir( video_outdir_yz )

        os.mkdir( surface_plot_video_outdir_yz )
        os.mkdir( density_plot_video_outdir_yz )
        os.mkdir( contour_plot_video_outdir_yz )

    return

####################################################################################




####################################################################################

## 这个函数对某一个网格层中的数据制作动画 | This function makes an animation of the data in a certain grid level
## 函数输入为 | The function inputs are
## 网格层编号      level_number | grid level number      level_number
## puncture 编号  puncture_number | puncture number  puncture_number
## 该网格层对应的图片文件夹 figure_outdir | the figure folder corresponding to this grid level: figure_outdir
## 该网格层对应的视频文件夹 video_outdir | the video folder corresponding to this grid level: video_outdir

def generate_vedio_from_each_level( input_language, level_number, puncture_number, figure_outdir, video_outdir ):

    ## 若该网格层的图片文件夹不存在（例如输出格式为 vtk/hdf5、或演化时间未达到 Dump_Time 而没有场数据图片），
    ## 跳过该层视频的制作 | Skip this level when its figure folder does not exist (e.g. vtk/hdf5 output,
    ## or no field-data figures because the evolution time did not reach Dump_Time)
    if not os.path.isdir( figure_outdir ):
        if input_language == "Chinese":
            print( " 未找到该网格层的图片文件夹，跳过该层视频的生成：", figure_outdir )
            print(                                                                    )
        elif input_language == "English":
            print( " Figure folder of this grid level not found; skip the video generation for this level: ", figure_outdir )
            print(                                                                                                          )
        return

    ## 屏幕输出开始生成该网格层的视频 | Print to the screen that the video of this grid level starts to be generated
    if input_language == "Chinese":
        if level_number < input_data.static_grid_level:
            print( " 正在生成固定网格层二进制数据对应的视频 level number =", level_number )
            print(                                                                 )
        else:
            print( " 正在生成移动网格层二进制数据对应的视频 level number =", level_number, " puncture number =", puncture_number )
            print(                                                                                                        )
    elif input_language == "English":
        if level_number < input_data.static_grid_level:
            print( " Generating Videos for Binary Data in Static Level, level number =", level_number )
            print(                                                                                    )
        else:
            print( " Generating Videos for Binary Data in Moving Level, level number =", level_number, " puncture number =", puncture_number )
            print(                                                                                                                           )

 
    ## 设定图片文件夹目录 | Set the directory of the figure folder
    figure_outdir_xy = os.path.join( figure_outdir, "XY plot" )
    figure_outdir_xz = os.path.join( figure_outdir, "XZ plot" )
    figure_outdir_yz = os.path.join( figure_outdir, "YZ plot" )

    surface_plot_figure_outdir_xy = os.path.join( figure_outdir_xy, "surface plot" )
    surface_plot_figure_outdir_xz = os.path.join( figure_outdir_xz, "surface plot" )
    surface_plot_figure_outdir_yz = os.path.join( figure_outdir_yz, "surface plot" )
    
    density_plot_figure_outdir_xy = os.path.join( figure_outdir_xy, "density plot" )
    density_plot_figure_outdir_xz = os.path.join( figure_outdir_xz, "density plot" )
    density_plot_figure_outdir_yz = os.path.join( figure_outdir_yz, "density plot" )

    contour_plot_figure_outdir_xy = os.path.join( figure_outdir_xy, "contour plot" )
    contour_plot_figure_outdir_xz = os.path.join( figure_outdir_xz, "contour plot" )
    contour_plot_figure_outdir_yz = os.path.join( figure_outdir_yz, "contour plot" )

    ## 设定视频文件夹目录 | Set the directory of the video folder
    video_outdir_xy = os.path.join( video_outdir, "XY video" )
    video_outdir_xz = os.path.join( video_outdir, "XZ video" )
    video_outdir_yz = os.path.join( video_outdir, "YZ video" )

    surface_plot_video_outdir_xy = os.path.join( video_outdir_xy, "surface plot video" )
    surface_plot_video_outdir_xz = os.path.join( video_outdir_xz, "surface plot video" )
    surface_plot_video_outdir_yz = os.path.join( video_outdir_yz, "surface plot video" )
    
    density_plot_video_outdir_xy = os.path.join( video_outdir_xy, "density plot video" )
    density_plot_video_outdir_xz = os.path.join( video_outdir_xz, "density plot video" )
    density_plot_video_outdir_yz = os.path.join( video_outdir_yz, "density plot video" )

    contour_plot_video_outdir_xy = os.path.join( video_outdir_xy, "contour plot video" )
    contour_plot_video_outdir_xz = os.path.join( video_outdir_xz, "contour plot video" )
    contour_plot_video_outdir_yz = os.path.join( video_outdir_yz, "contour plot video" )
    
    ## 根据输入文件设定对哪个平面的数据进行画图 | Decide for which planes to plot the data according to the input-file settings
    ## 对 xy yz zx 平面数据都画图 | Plot the data of the xy, yz and zx planes
    if (input_data.plot_binary_data_set == "xy-xz-yz-plot"):
        ## xy 部分 | xy part
        generate_video_from_each_folder( input_language, surface_plot_figure_outdir_xy, surface_plot_video_outdir_xy )
        generate_video_from_each_folder( input_language, density_plot_figure_outdir_xy, density_plot_video_outdir_xy )
        generate_video_from_each_folder( input_language, contour_plot_figure_outdir_xy, contour_plot_video_outdir_xy )
        ## xz 部分 | xz part
        generate_video_from_each_folder( input_language, surface_plot_figure_outdir_xz, surface_plot_video_outdir_xz )
        generate_video_from_each_folder( input_language, density_plot_figure_outdir_xz, density_plot_video_outdir_xz )
        generate_video_from_each_folder( input_language, contour_plot_figure_outdir_xz, contour_plot_video_outdir_xz )
        ## yz 部分 | yz part
        generate_video_from_each_folder( input_language, surface_plot_figure_outdir_yz, surface_plot_video_outdir_yz )
        generate_video_from_each_folder( input_language, density_plot_figure_outdir_yz, density_plot_video_outdir_yz )
        generate_video_from_each_folder( input_language, contour_plot_figure_outdir_yz, contour_plot_video_outdir_yz )
    ## 只对 xy 平面数据都画图 | Plot only the data of the xy plane
    elif (input_data.plot_binary_data_set == "xy-plot"):
        generate_video_from_each_folder( input_language, surface_plot_figure_outdir_xy, surface_plot_video_outdir_xy )
        generate_video_from_each_folder( input_language, density_plot_figure_outdir_xy, density_plot_video_outdir_xy )
        generate_video_from_each_folder( input_language, contour_plot_figure_outdir_xy, contour_plot_video_outdir_xy )
    ## 只对 xz 平面数据都画图 | Plot only the data of the xz plane
    elif (input_data.plot_binary_data_set == "xz-plot"):
        generate_video_from_each_folder( input_language, surface_plot_figure_outdir_xz, surface_plot_video_outdir_xz )
        generate_video_from_each_folder( input_language, density_plot_figure_outdir_xz, density_plot_video_outdir_xz )
        generate_video_from_each_folder( input_language, contour_plot_figure_outdir_xz, contour_plot_video_outdir_xz )
    ## 只对 yz 平面数据都画图 | Plot only the data of the yz plane
    elif (input_data.plot_binary_data_set == "yz-plot"):
        generate_video_from_each_folder( input_language, surface_plot_figure_outdir_yz, surface_plot_video_outdir_yz )
        generate_video_from_each_folder( input_language, density_plot_figure_outdir_yz, density_plot_video_outdir_yz )
        generate_video_from_each_folder( input_language, contour_plot_figure_outdir_yz, contour_plot_video_outdir_yz )


    ## 屏幕输出该网格层的视频已经完成 | Print to the screen that the video of this grid level has been completed
    if input_language == "Chinese":
        if level_number < input_data.static_grid_level:
            print( " 已经生成固定网格层二进制数据对应的视频 level number =", level_number )
            print(                                                                 )
        else:
            print( " 正在生成移动网格层二进制数据对应的视频 level number =", level_number, " puncture number =", puncture_number )
            print(                                                                                                        )
    elif input_language == "English":
        if level_number < input_data.static_grid_level:
            print( " Having Generated Videos for Binary Data in Static Level, level number =", level_number )
            print(                                                                                          )
        else:
            print( " Having Generated Videos for Binary Data in Moving Level, level number =", level_number, " puncture number =", puncture_number )
            print(                                                                                                                                 )
 
    return

####################################################################################



####################################################################################

## 对某各个变量的数据制作动画 | Make animations of the data of each variable
## 函数输入 | Function inputs
## 图片文件夹 image_folder | image folder: image_folder
## 视频文件夹 video_folder | video folder: video_folder

####################################################################################


def generate_video_from_each_folder( input_language, image_folder, video_folder ):

    ###########################################
    
    ## 设定生成的视频文件名称 | Set the names of the generated video files

    video_name_TrK      = "TrK.mp4"
    video_name_Lapse    = "Lapse_Alpha.mp4"
    video_name_Phi      = "Conformal_Phi.mp4"
    video_name_Hamilton = "Constraint_H.mp4"

    video_output_TrK      = os.path.join( video_folder, "TrK.mp4"           )
    video_output_Lapse    = os.path.join( video_folder, "Lapse_Alpha.mp4"   )
    video_output_Phi      = os.path.join( video_folder, "Conformal_Phi.mp4" )
    video_output_Hamilton = os.path.join( video_folder, "Constraint_H.mp4"  )

    ###########################################

    ## 图片文件夹不存在时跳过 | Skip when the image folder does not exist
    if not os.path.isdir( image_folder ):
        if input_language == "Chinese":
            print( " 未找到图片文件夹，跳过这部分视频的生成：", image_folder )
        elif input_language == "English":
            print( " Image folder not found; skip this part of the video generation: ", image_folder )
        return

    # 获取图片列表 | Get the list of images
    image_files =  [ f for f in os.listdir(image_folder) if f.endswith(('.png', '.jpg', '.jpeg')) ]

    ## 文件夹中没有图片时也跳过 | Skip as well when the folder contains no images
    if ( len(image_files) == 0 ):
        if input_language == "Chinese":
            print( " 图片文件夹中没有图片，跳过这部分视频的生成：", image_folder )
        elif input_language == "English":
            print( " No images in the image folder; skip this part of the video generation: ", image_folder )
        return

    ## 筛选出关于各个变量的数据图片 | Filter out the data images of each variable
    image_files_TrK      =  [ f for f in image_files if f.startswith(('trK')) ]
    image_files_Lapse    =  [ f for f in image_files if f.startswith(('Lap')) ]
    image_files_Phi      =  [ f for f in image_files if f.startswith(('phi')) ]
    image_files_Hamilton =  [ f for f in image_files if f.startswith(('Cons_Ham')) ]

    ###########################################

    ## 对数据图片进行排序，这样生成视频中才是沿着时间前进方向 | Sort the data images so that the generated video advances forward in time
    ## 可利用文件名中包含 time = xx.xx 来进行排序 | The sorting can be done using the time = xx.xx contained in the file names

    ## 对数据图片进行排序 | Sort the data images
    ## image_files_TrK.sort( key=lambda x: int(x) ) 表示对 x 进行排序，int(x) 将 x转换为整数 | image_files_TrK.sort( key=lambda x: int(x) ) means sorting by x, where int(x) converts x to an integer
    ## 但由于图片文件名中又有文本又有数字，所以要利用re.search来提取数字部分 | But since the image file names contain both text and numbers, re.search must be used to extract the numeric part

    ## 以下是一个例子 | The following is an example
    '''
    text = "aabbss23.226a.pdf"
    # 使用正则表达式查找所有数字，包括小数点 | Use a regular expression to find all numbers, including decimal points
    match = re.search(r'\d+\.\d+', text)
    '''

    image_files_TrK.sort(      key=lambda x: float( re.search(r'\d+\.\d+', x[6:]).group() ) )  ## 为了防止前面的 trk0 进入，从第6位开始索引 | To prevent the preceding trk0 from entering, start indexing from the 6th position
    image_files_Lapse.sort(    key=lambda x: float( re.search(r'\d+\.\d+', x[6:]).group() ) )  ## 为了防止前面的 Lap0 进入，从第6位开始索引 | To prevent the preceding Lap0 from entering, start indexing from the 6th position
    image_files_Phi.sort(      key=lambda x: float( re.search(r'\d+\.\d+', x[6:]).group() ) )  ## 为了防止前面的 phi0 进入，从第6位开始索引 | To prevent the preceding phi0 from entering, start indexing from the 6th position
    image_files_Hamilton.sort( key=lambda x: float( re.search(r'\d+\.\d+', x[6:]).group() ) )

    ## 只使用 re.search(r'\d+\.\d+', x[6:]) 是不行的 | Using only re.search(r'\d+\.\d+', x[6:]) does not work
    ## TypeError: float() argument must be a string or a real number, not 're.Match'
    ## 我们使用 re.search() 来查找第一个匹配项。如果找到了匹配项，我们使用 match.group() 来获取匹配的字符串，然后将其转换为浮点数 | We use re.search() to find the first match. If a match is found, we use match.group() to get the matched string and then convert it to a float

    ###########################################

    ## 对 TrK 的数据进行制作动画 | Make an animation of the TrK data

    if len(image_files_TrK) == 0:

        if input_language == "Chinese":
            print( " 没有 TrK 的图片数据，跳过: ", video_name_TrK )
        elif input_language == "English":
            print( " No TrK images available, skip: ", video_name_TrK )

    else:

        # 获取第一张图片的尺寸，所有图片都应该具有相同的尺寸 | Get the size of the first image; all images should have the same size
        frame                 = cv2.imread( os.path.join(image_folder, image_files_TrK[0]) )
        height, width, layers = frame.shape
        size                  = (width, height)

        # 创建VideoWriter对象 | Create a VideoWriter object
        out = cv2.VideoWriter( video_output_TrK, cv2.VideoWriter_fourcc(*'mp4v'), fps_set, size )

        ## 将图片写入每一帧 | Write the images into each frame
        for image_file in image_files_TrK:
            img_path = os.path.join( image_folder, image_file )
            frame    = cv2.imread( img_path )
            out.write( frame )     # 写入每一帧 | Write each frame

        out.release()   # 释放资源 | Release resources

        if input_language == "Chinese":
            print( " 视频已生成: ", video_output_TrK )
        elif input_language == "English":
            print( " Video has been generated: ", video_output_TrK )

    ###########################################

    ## 对 Lapse 函数 alpha 的数据进行制作动画 | Make an animation of the Lapse function alpha data

    if len(image_files_Lapse) == 0:

        if input_language == "Chinese":
            print( " 没有 Lapse 的图片数据，跳过: ", video_name_Lapse )
        elif input_language == "English":
            print( " No Lapse images available, skip: ", video_name_Lapse )

    else:

        ## 获取第一张图片的尺寸，所有图片都应该具有相同的尺寸 | Get the size of the first image; all images should have the same size
        frame                 = cv2.imread( os.path.join(image_folder, image_files_Lapse[0]) )
        height, width, layers = frame.shape
        size                  = (width, height)

        # 创建VideoWriter对象 | Create a VideoWriter object
        out = cv2.VideoWriter( video_output_Lapse, cv2.VideoWriter_fourcc(*'mp4v'), fps_set, size )

        ## 将图片写入每一帧 | Write the images into each frame
        for image_file in image_files_Lapse:
            img_path = os.path.join( image_folder, image_file )
            frame    = cv2.imread( img_path )
            out.write( frame )    # 写入帧 | Write frame

        out.release()   # 释放资源 | Release resources

        if input_language == "Chinese":
            print( " 视频已生成: ", video_name_Lapse )
        elif input_language == "English":
            print( " Video has been generated: ", video_name_Lapse )

    ###########################################

    ## 对共形因子 phi 的数据进行制作动画 | Make an animation of the conformal factor phi data

    if len(image_files_Phi) == 0:

        if input_language == "Chinese":
            print( " 没有共形因子 phi 的图片数据，跳过: ", video_name_Phi )
        elif input_language == "English":
            print( " No conformal factor phi images available, skip: ", video_name_Phi )

    else:

        ## 获取第一张图片的尺寸，所有图片都应该具有相同的尺寸 | Get the size of the first image; all images should have the same size
        frame                 = cv2.imread( os.path.join(image_folder, image_files_Phi[0]) )
        height, width, layers = frame.shape
        size                  = (width, height)

        # 创建VideoWriter对象 | Create a VideoWriter object
        out = cv2.VideoWriter( video_output_Phi, cv2.VideoWriter_fourcc(*'mp4v'), fps_set, size )

        ## 将图片写入每一帧 | Write the images into each frame
        for image_file in image_files_Phi:
            img_path = os.path.join( image_folder, image_file )
            frame    = cv2.imread( img_path )
            out.write( frame )    # 写入帧 | Write frame

        out.release()   # 释放资源 | Release resources

        if input_language == "Chinese":
            print( " 视频已生成: ", video_name_Phi )
        elif input_language == "English":
            print( " Video has been generated: ", video_name_Phi )

    ###########################################

    ## 对哈密顿约束的数据进行制作动画 | Make an animation of the Hamiltonian constraint data

    if len(image_files_Hamilton) == 0:

        if input_language == "Chinese":
            print( " 没有哈密顿约束的图片数据，跳过: ", video_name_Hamilton )
        elif input_language == "English":
            print( " No Hamiltonian constraint images available, skip: ", video_name_Hamilton )

    else:

        ## 获取第一张图片的尺寸，所有图片都应该具有相同的尺寸 | Get the size of the first image; all images should have the same size
        frame                 = cv2.imread( os.path.join(image_folder, image_files_Hamilton[0]) )
        height, width, layers = frame.shape
        size                  = (width, height)

        # 创建VideoWriter对象 | Create a VideoWriter object
        out = cv2.VideoWriter( video_output_Hamilton, cv2.VideoWriter_fourcc(*'mp4v'), fps_set, size )

        ## 将图片写入每一帧 | Write the images into each frame
        for image_file in image_files_Hamilton:
            img_path = os.path.join( image_folder, image_file )
            frame    = cv2.imread( img_path )
            out.write( frame )    # 写入帧 | Write frame

        out.release()   # 释放资源 | Release resources

        if input_language == "Chinese":
            print( " 视频已生成: ", video_name_Hamilton )
        elif input_language == "English":
            print( " Video has been generated: ", video_name_Hamilton )

    ###########################################

    return

####################################################################################


####################################################################################

# 单独使用的例子 | An example of standalone usage
'''
outdir = "./BBH_test"

figure_directory = os.path.join(outdir, "figure")
video_directory  = os.path.join(outdir, "video")

os.mkdir( video_directory )

generate_binary_data_video( "Chinese", figure_directory, video_directory )
'''
####################################################################################
