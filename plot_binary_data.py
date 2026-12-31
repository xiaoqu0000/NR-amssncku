
#################################################
##
## 这个文件包含了数值相对论所的二进制数据画图 | This file contains the binary-data plotting needed for numerical relativity
## 小曲 | Xiao Qu
## 2024/10/01 --- 2026/03/10 
##
#################################################

import numpy
import scipy
import matplotlib                                       ## 导入 matplotlib 包 | Import the matplotlib package
matplotlib.use('Agg')                                   ## 强制使用无界面的 Agg 后端，避免 GUI 后端（如 gtk4agg）在多进程 fork 画图时死锁 | Force the headless Agg backend to avoid deadlocks of GUI backends (e.g. gtk4agg) when plotting with multiprocessing fork
import matplotlib.pyplot    as     plt
from   matplotlib.colors    import LogNorm, SymLogNorm
from   mpl_toolkits.mplot3d import Axes3D
## import torch
import AMSS_NCKU_Input      as input_data

import os
import re


#########################################################################################

## 对数画图支持的变量 | Variables supported by the logarithmic plots
## 返回 (符号, 变量名, 是否为有符号量) | Returns (symbol, variable name, is_signed)

def get_log_variable_info( figure_title ):

    if ( "Cons_Ham" in figure_title ):
        return r"$\mathcal{H}$", "Hamiltonian constraint", True
    if ( figure_title.startswith("phi") ):
        return r"$\phi$", "conformal factor", False
    if ( figure_title.startswith("trK") ):
        return r"$\mathrm{tr}K$", "trace of extrinsic curvature", True
    if ( figure_title.startswith("Lap") ):
        return r"$\alpha$", "lapse", False

    return None

#########################################################################################

## 线性画图使用的变量显示符号 | Variable display symbol used by the linear plots

def get_variable_display( figure_title ):

    variable_info = get_log_variable_info(figure_title)
    if ( variable_info is not None ):
        return variable_info[0]

    match = re.match(r"^g([xyz])([xyz])0$", figure_title)
    if ( match is not None ):
        return rf"$g_{{{match.group(1)}{match.group(2)}}}$"

    match = re.match(r"^Cons_P([xyz])$", figure_title)
    if ( match is not None ):
        return rf"$P_{{{match.group(1)}}}$"

    return figure_title

#########################################################################################

## 变量名（用于标题中的文字说明） | Variable name used in the titles

def get_variable_name( figure_title ):

    if ( "Cons_Ham" in figure_title ):
        return "Hamiltonian constraint"

    match = re.match(r"^Cons_P([xyz])$", figure_title)
    if ( match is not None ):
        return f"{match.group(1)}-momentum constraint"

    match = re.match(r"^g([xyz])([xyz])0$", figure_title)
    if ( match is not None ):
        return "conformal metric component"

    variable_info = get_log_variable_info(figure_title)
    if ( variable_info is not None ):
        return variable_info[1]

    return figure_title

#########################################################################################

## 为对数色标选择整齐的刻度值（1,2,3,5,7,9 × 10^n）
## Choose tidy tick values for logarithmic colorbars (1,2,3,5,7,9 x 10^n)

def get_nice_log_ticks( vmin, vmax ):

    candidates = []

    exponent_min = int(numpy.floor(numpy.log10(vmin))) - 1
    exponent_max = int(numpy.ceil(numpy.log10(vmax)))  + 1

    for exponent in range(exponent_min, exponent_max + 1):
        for multiplier in [1.0, 2.0, 3.0, 5.0, 7.0, 9.0]:
            value = multiplier * 10.0**exponent
            if ( vmin <= value <= vmax ):
                candidates.append(value)

    if ( len(candidates) < 3 ):
        candidates = list(numpy.geomspace(vmin, vmax, 4))

    if ( len(candidates) > 8 ):
        indices = numpy.linspace(0, len(candidates)-1, 8).astype(int)
        candidates = [candidates[i] for i in indices]

    return candidates

#########################################################################################

## 对数色标的 log10 刻度值（0.1 的整数倍） | log10 tick values in steps of 0.1

def get_log_tick_values( vmin, vmax ):

    log_min = numpy.log10(vmin)
    log_max = numpy.log10(vmax)

    tick_min = numpy.ceil (log_min * 10.0) / 10.0
    tick_max = numpy.floor(log_max * 10.0) / 10.0

    if ( tick_max < tick_min ):
        return numpy.array([0.5 * (log_min + log_max)])

    return numpy.arange(tick_min, tick_max + 0.05, 0.1)

#########################################################################################

def format_power_tick( value ):

    if ( value == 0.0 ):
        return "0"

    sign = "-" if ( value < 0.0 ) else ""
    exponent = int(numpy.round(numpy.log10(abs(value))))

    return rf"${sign}10^{{{exponent}}}$"

#########################################################################################

def get_nice_symlog_ticks( scale_max, linthresh ):

    positive = []

    exponent_min = int(numpy.floor(numpy.log10(max(linthresh, 1.0e-300))))
    exponent_max = int(numpy.floor(numpy.log10(scale_max)))

    for exponent in range(exponent_min, exponent_max + 1):
        value = 10.0**exponent
        if ( linthresh <= value <= scale_max ):
            positive.append(value)

    if ( len(positive) == 0 ):
        positive = [scale_max]

    if ( len(positive) > 5 ):
        indices = numpy.linspace(0, len(positive)-1, 5).astype(int)
        positive = [positive[i] for i in indices]

    return [-v for v in positive[::-1]] + [0.0] + positive

#########################################################################################

def variable_is_signed( figure_title ):

    variable_info = get_log_variable_info(figure_title)
    if ( variable_info is not None ):
        return variable_info[2]

    return False

#########################################################################################

def get_linear_limits( data, figure_title ):

    data = numpy.asarray(data, dtype=float)
    finite = data[numpy.isfinite(data)]

    if ( finite.size == 0 ):
        return None, None

    if ( variable_is_signed(figure_title) ):
        vmax = numpy.nanpercentile(numpy.abs(finite), 99.5)
    else:
        vmax = numpy.nanmax(finite)
        vmin = numpy.nanmin(finite)
        ## 数据完全平坦（vmin == vmax）时，以数据中心对称展开，保证 levels 严格递增
        ## If the data are flat (vmin == vmax), expand symmetrically about the data
        ## centre so that the contour levels are strictly increasing
        if ( not numpy.isfinite(vmax) ):
            return None, None
        if ( vmin == vmax ):
            half = max( abs(vmax) * 1.0e-6, 1.0e-12 )
            return vmin - half, vmax + half
        return vmin, vmax

    ## signed 变量：vmax 为 0 或非有限时同样展开 | For signed variables expand when vmax is 0 or non-finite
    if ( not numpy.isfinite(vmax) ):
        return None, None
    if ( vmax <= 0.0 ):
        vmax = 1.0e-12

    return -vmax, vmax

#########################################################################################

## 构造严格递增的 contour levels | Build strictly increasing contour levels

def get_linear_levels( vmin, vmax, n_levels=101 ):

    if ( ( vmin is None ) or ( vmax is None ) ):
        return None

    if ( not ( numpy.isfinite(vmin) and numpy.isfinite(vmax) ) ):
        return None

    if ( vmax <= vmin ):
        half = max( abs(vmax) * 1.0e-6, 1.0e-12 )
        vmin, vmax = vmin - half, vmax + half

    ## 去掉浮点重复值：近平坦切片的 linspace 可能生成重复 level，contourf 会拒绝
    ## Remove floating-point duplicates: near-flat slices can make linspace produce repeated levels, which contourf rejects
    levels = numpy.unique( numpy.linspace(vmin, vmax, n_levels) )

    if ( levels.size < 2 ):
        return None

    return levels

#########################################################################################

def get_linear_colormap( figure_title ):

    if ( variable_is_signed(figure_title) ):
        return "RdBu_r"

    return "viridis"

#########################################################################################

def format_linear_title( figure_title, time ):

    symbol = get_variable_display(figure_title)
    name   = get_variable_name(figure_title)

    if ( name == symbol or name == figure_title ):
        headline = symbol
    else:
        headline = f"{symbol} ({name})"

    return headline + "\n" + rf"$t = {time:.2f}\,M$"

#########################################################################################

## 判断当前变量是否应该走对数画图分支 | Decide whether the current variable uses the log branch

def plot_binary_data_is_log( figure_title ):

    data_type = str(
        getattr(input_data, "plot_binary_data_type", "Linear")).lower()

    if ( data_type not in ("log", "logarithmic") ):
        return False

    return get_log_variable_info(figure_title) is not None

#########################################################################################

## 生成对数版的 contour/density/surface 图 | Generate logarithmic contour/density/surface plots
## 有符号量 (Cons_Ham, trK) 用 SymLogNorm；正定量 (phi, Lapse) 用 LogNorm
## Signed quantities use SymLogNorm; positive quantities use LogNorm

def plot_log_data_2d( X_raw, Y_raw, X_fit, Y_fit, data_raw, data_fit,
                      time, figure_title, figure_outdir, plane, xlabel, ylabel ):

    variable_info = get_log_variable_info(figure_title)
    if ( variable_info is None ):
        return False

    symbol, variable_name, is_signed = variable_info

    ## Lap0 的数据已在 get_data_* 中换成物理 lapse 1 + Lap0
    ## The Lap0 data have already been converted to the physical lapse 1 + Lap0 in get_data_*
    if ( figure_title.startswith("Lap") ):
        variable_name = "lapse"

    data_for_scale = numpy.asarray(data_fit, dtype=float)
    finite_mask    = numpy.isfinite(data_for_scale)

    if ( not numpy.any(finite_mask) ):
        print( " Warning: no finite data for ", figure_title, "; falling back to linear plots. " )
        return False

    data_min = numpy.nanmin(data_for_scale[finite_mask])
    data_max = numpy.nanmax(data_for_scale[finite_mask])

    symbol_display = symbol
    symbol_math    = symbol.replace("$", "")

    ## 全负数据（例如 phi0）：画 |data| 的对数图，避免 signed log 只用到半个色标
    ## All-negative data (e.g., phi0): plot log|data| so that the whole colorbar is used
    if ( data_max < 0.0 ):
        data_raw       = numpy.abs(data_raw)
        data_fit       = numpy.abs(data_fit)
        data_for_scale = numpy.abs(data_for_scale)
        finite_mask    = numpy.isfinite(data_for_scale)
        data_min       = numpy.nanmin(data_for_scale[finite_mask])
        data_max       = numpy.nanmax(data_for_scale[finite_mask])
        is_signed      = False
        if ( symbol == r"$\phi$" ):
            symbol_display = r"$|\phi|$"
            variable_name  = "conformal factor, phi < 0, plotting |phi|"
        else:
            variable_name  = variable_name + ", plotting |value| (data < 0)"
    elif ( data_min < 0.0 ):
        is_signed = True

    abs_values = numpy.abs(data_for_scale[finite_mask])
    abs_values = abs_values[abs_values > 0.0]

    if ( abs_values.size == 0 ):
        print( " Warning: all data are zero for ", figure_title, "; falling back to linear plots. " )
        return False

    max_abs = numpy.nanmax(abs_values)
    if ( ( not numpy.isfinite(max_abs) ) or ( max_abs <= 0.0 ) ):
        print( " Warning: all data are zero for ", figure_title, "; falling back to linear plots. " )
        return False

    tiny = max( max_abs * 1.0e-12, 1.0e-300 )

    ## 用 1% 和 99.5% 分位数，避免个别极端值把色标拉满
    ## Use the 1% and 99.5% percentiles so that extreme outliers do not dominate the color scale
    scale_max = numpy.nanpercentile(abs_values, 99.5)
    scale_min = max( numpy.nanpercentile(abs_values, 1.0), scale_max * 1.0e-8, tiny )
    ## 量级过小的数据会让 matplotlib 的 symlog 色标失效，回退线性图 | Extremely small data break matplotlib's symlog colorbar; fall back to linear plots
    if ( scale_max < 1.0e-285 ):
        print( " Warning: invalid data range for ", figure_title, "; falling back to linear plots. " )
        return False
    if ( scale_min >= scale_max ):
        scale_min = scale_max * 1.0e-3

    if ( is_signed ):
        vmin           = -scale_max
        vmax           =  scale_max
        linthresh      = max( scale_max * 1.0e-5, tiny )
        if ( linthresh >= scale_max ):
            linthresh = scale_max * 1.0e-2
            if ( not ( 0.0 < linthresh < scale_max ) ):
                print( " Warning: degenerate data range for ", figure_title, "; falling back to linear plots. " )
                return False
        norm           = SymLogNorm( linthresh=linthresh, linscale=1.0,
                                    vmin=vmin, vmax=vmax, base=10.0 )
        cmap           = "RdBu_r"
        n_decades      = max( 1, int(numpy.ceil(numpy.log10(scale_max/linthresh))) )
        n_levels       = max( 20, 8*n_decades )
        positive_levels  = numpy.geomspace(linthresh, scale_max, n_levels)
        levels           = numpy.concatenate( (-positive_levels[::-1], [0.0], positive_levels) )
        contour_positive = numpy.geomspace(linthresh, scale_max, 5)
        contour_levels   = numpy.concatenate( (-contour_positive[::-1], [0.0], contour_positive) )
        colorbar_label = symbol_display + "  (signed log scale)"
        surface_data   = numpy.sign(data_for_scale) * numpy.log10(
            1.0 + numpy.minimum(numpy.abs(data_for_scale), scale_max) )
        surface_label  = r"$\mathrm{sign}(" + symbol_math + r")\,\log_{10}(1+|" + symbol_math + r"|)$"
        signed_log_label = r"$\mathrm{sign}(" + symbol_math + r")\,\log_{10}|" + symbol_math + r"|$"
        scale_text     = "signed log scale"
    else:
        positive_mask = finite_mask & ( data_for_scale > 0.0 )
        if ( not numpy.any(positive_mask) ):
            print( " Warning: no positive data for ", figure_title, "; falling back to linear plots. " )
            return False

        vmax = scale_max
        vmin = scale_min

        norm           = LogNorm(vmin=vmin, vmax=vmax)
        cmap           = "viridis"
        levels         = numpy.geomspace(vmin, vmax, 101)
        contour_levels = numpy.geomspace(vmin, vmax, 13)
        colorbar_label = symbol_display + "  (log scale)"
        surface_data   = numpy.log10(
            numpy.clip(numpy.abs(data_for_scale), vmin, vmax) )
        surface_label  = r"$\log_{10}|" + symbol_math + r"|$"
        log_ticks      = get_log_tick_values(vmin, vmax)
        positive_log_label = r"$\log_{10}|" + symbol_math + r"|$"
        scale_text     = "log scale"

    ## 替换非有限值，避免 contour/surface 报错 | Replace non-finite values to avoid contour/surface errors
    data_fit_plot = numpy.where(finite_mask, data_for_scale, 0.0)
    surface_data  = numpy.where(finite_mask, surface_data,   0.0)

    title = ( f"{symbol_display} ({variable_name})\n"
              f"{plane} plane   t = {time:.2f} M   ({scale_text})" )

    contour_dir = os.path.join(figure_outdir, "contour plot")
    density_dir = os.path.join(figure_outdir, "density plot")
    surface_dir = os.path.join(figure_outdir, "surface plot")
    os.makedirs(contour_dir, exist_ok=True)
    os.makedirs(density_dir, exist_ok=True)
    os.makedirs(surface_dir, exist_ok=True)

    file_base = figure_title + " time = " + str(time) + " " + plane.lower() + " log"

    ## 等高线图 | Contour plot
    fig, ax = plt.subplots( figsize=(7.5, 6.5), constrained_layout=True )
    contourf = ax.contourf( X_fit, Y_fit, data_fit_plot, levels=levels,
                            norm=norm, cmap=cmap, extend="both" )
    ax.contour( X_fit, Y_fit, data_fit_plot, levels=contour_levels,
                colors="k", linewidths=0.4, alpha=0.7 )
    colorbar = fig.colorbar(contourf, ax=ax)
    if ( not is_signed ):
        colorbar.set_ticks(10.0**log_ticks)
        colorbar.set_ticklabels([f"{value:.1f}" for value in log_ticks])
        colorbar.set_label(positive_log_label)
        colorbar.minorticks_off()
    else:
        ticks = get_nice_symlog_ticks(scale_max, linthresh)
        colorbar.set_ticks(ticks)
        colorbar.set_ticklabels([format_power_tick(value) for value in ticks])
        colorbar.set_label(signed_log_label)
        colorbar.minorticks_off()
    ax.set_aspect("equal")
    ax.set_xlabel(xlabel, fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.tick_params(labelsize=10)
    ax.grid(color="gray", linestyle="--", linewidth=0.4, alpha=0.4)
    ax.set_title(title, fontsize=13)
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        fig.savefig(os.path.join(contour_dir, file_base + " contour_plot.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(contour_dir, file_base + " contour_plot.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)

    ## 密度图 | Density plot
    fig, ax = plt.subplots( figsize=(7.5, 6.5), constrained_layout=True )
    if ( is_signed ):
        data_density = numpy.ma.masked_invalid(data_raw)
    else:
        data_density = numpy.ma.masked_less_equal(
            numpy.ma.masked_invalid(data_raw), 0.0 )
    density = ax.imshow( data_density, interpolation="bicubic",
                         extent=[X_raw.min(), X_raw.max(), Y_raw.max(), Y_raw.min()],
                         norm=norm, cmap=cmap, aspect="equal" )
    colorbar = fig.colorbar(density, ax=ax)
    if ( not is_signed ):
        colorbar.set_ticks(10.0**log_ticks)
        colorbar.set_ticklabels([f"{value:.1f}" for value in log_ticks])
        colorbar.set_label(positive_log_label)
        colorbar.minorticks_off()
    else:
        ticks = get_nice_symlog_ticks(scale_max, linthresh)
        colorbar.set_ticks(ticks)
        colorbar.set_ticklabels([format_power_tick(value) for value in ticks])
        colorbar.set_label(signed_log_label)
        colorbar.minorticks_off()
    ax.invert_yaxis()
    ax.set_xlabel(xlabel, fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.tick_params(labelsize=10)
    ax.set_title(title, fontsize=13)
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        fig.savefig(os.path.join(density_dir, file_base + " density_plot.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(density_dir, file_base + " density_plot.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)

    ## 曲面图 | Surface plot
    fig = plt.figure( figsize=(8.5, 7.0), constrained_layout=True )
    ax  = fig.add_subplot( 111, projection="3d" )
    surface = ax.plot_surface( X_fit, Y_fit, surface_data, cmap=cmap,
                               linewidth=0, antialiased=True )
    colorbar = fig.colorbar(surface, ax=ax, shrink=0.65, pad=0.08)
    if ( not is_signed ):
        colorbar.set_ticks(log_ticks)
        colorbar.set_ticklabels([f"{value:.1f}" for value in log_ticks])
        colorbar.set_label(positive_log_label)
        colorbar.minorticks_off()
    else:
        t_max = numpy.log10(1.0 + scale_max)
        positive_ticks = numpy.linspace(t_max/4.0, t_max, 4)
        ticks = list(-positive_ticks[::-1]) + [0.0] + list(positive_ticks)
        colorbar.set_ticks(ticks)
        colorbar.set_ticklabels([f"{value:.3g}" for value in ticks])
        colorbar.set_label(surface_label)
        colorbar.minorticks_off()
    ax.view_init(elev=30, azim=45)
    ax.set_xlabel(xlabel, fontsize=11)
    ax.set_ylabel(ylabel, fontsize=11)
    ax.set_zlabel(
        r"$\log_{10}$" if ( not is_signed ) else r"$\mathrm{signed}\ \log_{10}$",
        fontsize=11, labelpad=6)
    ax.tick_params(labelsize=9)
    ax.set_title(title, fontsize=13)
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        fig.savefig(os.path.join(surface_dir, file_base + " surface_plot.pdf"), bbox_inches="tight", pad_inches=0.2)
    fig.savefig(os.path.join(surface_dir, file_base + " surface_plot.png"), dpi=150, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)

    return True

#########################################################################################

def plot_binary_data( input_language, filename, binary_outdir, figure_outdir ):

    
    if ( input_language == "Chinese" ):
        print(                                 )
        print( " 正在读取二进制文件 = ", filename )
    elif ( input_language == "English" ):
        print(                                               )
        print( " reading binary data from file = ", filename )


    ## 由于函数传入的文件名不包含路径中前缀，需要补充前缀来读取文件 | Since the filename passed into the function does not contain the path prefix, the prefix must be added back to read the file
    filename_oringinal = os.path.join( binary_outdir, filename )

    ###################################

    # 打开文件 | Open the file
    # 根据 AMSS-NCKU 输出二进制文件中的数据顺序依次读入数据 | Read in the data one by one according to the data order in the AMSS-NCKU binary output file
    with open(filename_oringinal, 'rb') as file:

        physical_time = numpy.fromfile( file, dtype=numpy.float64, count=1 )
        nx, ny, nz    = numpy.fromfile( file, dtype=numpy.int32,   count=3 )
        xmin, xmax    = numpy.fromfile( file, dtype=numpy.float64, count=2 )
        ymin, ymax    = numpy.fromfile( file, dtype=numpy.float64, count=2 )
        zmin, zmax    = numpy.fromfile( file, dtype=numpy.float64, count=2 )
        data          = numpy.fromfile( file, dtype=numpy.float64          )
        
        # 现在 data 数组包含了文件中的二进制数据 | Now the data array contains the binary data from the file

        # === 转为 Python 原生数值 === | Convert to native Python numeric values
        physical_time = physical_time.item()
        xmin, xmax = xmin.item(), xmax.item()
        ymin, ymax = ymin.item(), ymax.item()
        zmin, zmax = zmin.item(), zmax.item()
        nx, ny, nz = int(nx), int(ny), int(nz)

 
    if ( input_language == "Chinese" ):
        print( " 读取的数组大小 = ",    data.shape                            ) 
        print( " 读取的数组长度 = ",    data.size                             ) 
        print( " 原始设定的数组长度 = ", nx, "*", ny, "*", nz, " = ", nx*ny*nz )
    elif ( input_language == "English" ):
        print( " obtained data shape  = ", data.shape                            ) 
        print( " obtained data size   = ", data.size                             ) 
        print( " obtained data points = ", nx, "*", ny, "*", nz, " = ", nx*ny*nz )
    
    ###################################

    # 将读入的数据转化为多维数组 | Reshape the read-in data into a multidimensional array
    data_reshape = data.reshape( (nz, ny, nx) ) ## 经过测试，这样的排列方式画出来才正常（reshape的第一个需要是z方向） | Tests show the figure looks right only with this ordering (the first argument of reshape must be the z direction)
    # print(data_reshape)

    # data1 = data_reshape[0,:,:]
    # print(data1)

    Rmin = [xmin, ymin, zmin] 
    Rmax = [xmax, ymax, zmax]
    N    = [nx, ny, nz]
    
    if ( input_language == "Chinese" ):
        print( " 格点坐标最小值 = ", Rmin  )
        print( " 格点坐标最大值 = ", Rmax  )
        print( " 格点数目       = ", N    )
    elif ( input_language == "English" ):
        print( " coordinate minimum = ", Rmin )
        print( " coordinate maximum = ", Rmax )
        print( " grid point         = ", N    )
    
    if ( input_language == "Chinese" ):
        print(                             )
        print( " 数据读取完成，接下来开始画图 " )
        print(                             )
    elif ( input_language == "English" ):
        print(                                                )
        print( " Data file read successfully. Plotting data " )
        print(                                                )

    ###################################

    ## 利用画图函数进行画图 | Use the plotting functions to draw the figures

    ## 设定文件名称 | Set the file name
    ## 经过修改后，该函数传入的文件名已经不包含路径中前缀 | After the modification, the filename passed into this function no longer contains the path prefix
    ## figure_title0 = filename.replace(binary_outdir + "/", "")  # 去掉路径中的前缀 | Remove the prefix from the path
    ## figure_title  = figure_title0.replace(".bin", "")          # 去掉最后的".bin" | Remove the trailing ".bin"
    
    figure_title     = filename.replace(".bin", "")              # 去掉路径中的.bin | Remove ".bin" from the path
    figure_title1    = figure_title[:-6]                         # 再去掉末尾的6个字符，代表的是迭代次数 | Then remove the last 6 characters, which represent the iteration number
    figure_title_new = figure_title1[9:]                         # 再去掉开头的9个字符，代表的是"Lev0x-0x_" | Then remove the first 9 characters, which represent "Lev0x-0x_"

    ## 设定文件夹目录 | Set the folder directories
    figure_outdir_xy = os.path.join( figure_outdir, "XY plot" )
    figure_outdir_xz = os.path.join( figure_outdir, "XZ plot" )
    figure_outdir_yz = os.path.join( figure_outdir, "YZ plot" )
    
    ## 根据输入文件设定对哪个平面的数据进行画图 | According to the input file, decide which plane of the data to plot
    if (input_data.plot_binary_data_set == "xy-xz-yz-plot"):
        get_data_xy( Rmin, Rmax, N, data_reshape, physical_time, figure_title_new, figure_outdir_xy )
        get_data_xz( Rmin, Rmax, N, data_reshape, physical_time, figure_title_new, figure_outdir_xz )
        get_data_yz( Rmin, Rmax, N, data_reshape, physical_time, figure_title_new, figure_outdir_yz )
    elif (input_data.plot_binary_data_set == "xy-plot"):
        get_data_xy( Rmin, Rmax, N, data_reshape, physical_time, figure_title_new, figure_outdir_xy )
    elif (input_data.plot_binary_data_set == "xz-plot"):
        get_data_xz( Rmin, Rmax, N, data_reshape, physical_time, figure_title_new, figure_outdir_xz )
    elif (input_data.plot_binary_data_set == "yz-plot"):
        get_data_yz( Rmin, Rmax, N, data_reshape, physical_time, figure_title_new, figure_outdir_yz )
    ## 注意前面已经将读取的 physical_time 转换为实数 | Note that the physical_time read in above has already been converted to a real number
    ## 因此不再需要 physical_time[0] 来代表对应的时间值 | So physical_time[0] is no longer needed to represent the corresponding time value

    ###################################
    
    # 手动删除数据以清除内存 | Manually delete the data to free the memory
    del data
    del data_reshape
    
    if ( input_language == "Chinese" ):
        print( " 二进制文件 = ", filename," 画图已完成 " )
        print(                                        )
    elif ( input_language == "English" ):
        print( " binary data file = ", filename," plot has finished " )
        print(                                                        )

    return
    
    
#########################################################################################




####################################################################################

## 这是一个对某一二进制数据的画图函数 | This is a plotting function for a given binary data file
## 对 xy 平面数据进行画图 | Plot the data on the xy plane

def get_data_xy( Rmin, Rmax, n, data0, time, figure_title, figure_outdir ):

    figure_contourplot_outdir = os.path.join(figure_outdir, "contour plot")
    figure_densityplot_outdir = os.path.join(figure_outdir, "density plot")
    figure_surfaceplot_outdir = os.path.join(figure_outdir, "surface plot")
    ## 确保保存图像的子目录已存在 | Make sure the subdirectories exist before saving
    os.makedirs(figure_contourplot_outdir, exist_ok=True)
    os.makedirs(figure_densityplot_outdir, exist_ok=True)
    os.makedirs(figure_surfaceplot_outdir, exist_ok=True)

    # 根据读到的格点信息还原格点坐标 | Reconstruct the grid coordinates from the read-in grid information
    x = numpy.linspace(Rmin[0], Rmax[0], n[0])
    y = numpy.linspace(Rmin[1], Rmax[1], n[1])
    z = numpy.linspace(Rmin[2], Rmax[2], n[2])
    # print(x)
    # print(y)
    # print(z)

    # 用 meshgrid 建立二维格点坐标 | Build the 2D grid coordinates with meshgrid                             
    # X, Y = torch.meshgrid(torch.tensor(x), torch.tensor(y))    # 除了 numpy 以外，torch 也可以 meshgrid | Besides numpy, torch can also do meshgrid
    X, Y = numpy.meshgrid(x, y)    
    
    # 补充 numpy.meshgrid 的相关信息 | Supplementary information on numpy.meshgrid
    # 假设 x 是长度为 nx 的数组，y 为长度为 ny 的数组 | Suppose x is an array of length nx and y is an array of length ny
    # 而 X, Y = numpy.meshgrid(x, y) 得到的 X 和 Y 都是 (ny, nx) 数组，并且 X 的每一行都是 x 的副本，Y 的每一列都是 y 的副本 | Then X, Y = numpy.meshgrid(x, y) gives X and Y both as (ny, nx) arrays, where each row of X is a copy of x and each column of Y is a copy of y   
    
    # print( X.shape )
    # print( Y.shape )
    # print( X[0,:] )
    # print( Y[:,0] )

    # 获取 xy 平面上的数据 | Get the data on the xy plane
    '''
    if input_data.Symmetry == "no-symmetry":
        data_xy = data0[n[2]//2,:,:]
    else:
        data_xy = data0[0,:,:]
    '''
    index = 0
    ## 找出最接近 z=0 的数据 | Find the data closest to z=0
    for i in range( n[2] ):
        if i > 0:
            if z[i-1] <= 0.0 < z[i]:
                if ( abs(z[i] - 0.0) <= abs(z[i-1] - 0.0) ):
                    index = i
                else:
                    index = i - 1
    data_xy = data0[index,:,:]

    ## Lap0 是 lapse 的扰动，物理 lapse 是 1 + Lap0
    ## Lap0 is the lapse perturbation; the physical lapse is 1 + Lap0
    if ( figure_title.startswith("Lap") ):
        data_xy = 1.0 + data_xy
        
    ## 由于原始数据是按照列排列的，因此我们转置之后再画图 | Since the raw data are arranged in columns, we transpose them before plotting
    ## 经过测试后发现无需转置 | Tests showed that transposition is not needed
    ## data_xy_new = numpy.transpose(data_xy)
    
    ## print( data_xy.shape )
    ## print( data_xy_new.shape )
    
    ## 设置新坐标，方便对数据进行插值 | Set up new coordinates to make interpolating the data easier 
    x_new = numpy.linspace(Rmin[0], Rmax[0], int(2.5*n[0]))
    y_new = numpy.linspace(Rmin[1], Rmax[1], int(2.5*n[1]))
    z_new = numpy.linspace(Rmin[2], Rmax[2], int(2.5*n[2]))
    X_new, Y_new = numpy.meshgrid(x_new, y_new)
    
    ## 对数据进行插值 | Interpolate the data
    data_xy_fit = scipy.interpolate.griddata( (X.flatten(), Y.flatten()), data_xy.flatten(), (X_new, Y_new), method="cubic" )

    vmin_lin, vmax_lin = get_linear_limits(data_xy_fit, figure_title)
    levels_linear = get_linear_levels(vmin_lin, vmax_lin)

    ## 如果选择了对数画图，画 log 版本的 contour/density/surface 图 | If Log plotting is selected, draw log contour/density/surface plots
    if ( plot_binary_data_is_log(figure_title) ):
        if ( plot_log_data_2d( X, Y, X_new, Y_new, data_xy, data_xy_fit,
                               time, figure_title, figure_outdir, "XY", r"$x/M$", r"$y/M$" ) ):
            return

    ## 下面画出二维等高线图 | Below, draw the 2D contour plot
    fig, ax = plt.subplots(figsize=(7.5, 6.5), constrained_layout=True)
    # contourf = ax.contourf(X, Y, data_xy, 8, cmap='coolwarm', norm=LogNorm(vmin=1, vmax=10), levels=numpy.logspace(-2, 2, 8))  # 使用'coolwarm'色板，并设置标准色彩映射 | Use the 'coolwarm' colormap and set the standard color mapping
    # contourf = ax.contourf( X, Y, data_xy_0, cmap="viridis" )
    # contour  = ax.contour(  X, Y, data_xy_0, 8, colors='k', linewidths=0.5 )     # 添加等高线 | Add contour lines
    # 由于原始数据是按照列排列的，因此我们转置之后再画图 | Since the raw data are arranged in columns, we transpose them before plotting
    # contourf = ax.contourf( X, Y, data_xy, cmap="viridis" )
    # contour  = ax.contour(  X, Y, data_xy, 8, colors='k', linewidths=0.5 )       # 添加等高线 | Add contour lines
    # 对插值后的数据进行画图 | Plot the interpolated data
    if ( levels_linear is not None ):
        contourf = ax.contourf( X_new, Y_new, data_xy_fit, levels=levels_linear, cmap=get_linear_colormap(figure_title), vmin=vmin_lin, vmax=vmax_lin, extend="both" )
    else:
        contourf = ax.contourf( X_new, Y_new, data_xy_fit, cmap=get_linear_colormap(figure_title) )
    # 添加等高线 | Add contour lines
    ## 常数场没有有意义的等高线，跳过以避免 warning
    ## Constant fields have no meaningful contour lines; skip to avoid a warning
    finite_xy = data_xy_fit[numpy.isfinite(data_xy_fit)]
    if ( finite_xy.size > 0 and numpy.ptp(finite_xy) > 0.0 ):
        contour  = ax.contour(  X_new, Y_new, data_xy_fit, 8, colors='k', linewidths=0.5 )
    cbar     = plt.colorbar(contourf)
    cbar.set_label(get_variable_display(figure_title))                                                      # 添加色条 | Add a colorbar
    ax.set_title(  format_linear_title(figure_title, time) )                       # 设置标题和轴标签 | Set the title and axis labels
    ax.set_xlabel( r"$x/M$" )
    ax.set_ylabel( r"$y/M$" )
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        plt.savefig( os.path.join(figure_contourplot_outdir, figure_title + " time = " + str(time) + " xy contour_plot.pdf") )   # 保存图像 | Save the figure
    plt.savefig( os.path.join(figure_contourplot_outdir, figure_title + " time = " + str(time) + " xy contour_plot.png") )   # 由于后面需要使用cv2制作动画，再保存一份png图像 | Since cv2 is needed later to make animations, also save a png copy
    plt.close()
    
    # 下面画出二维热图 | Below, draw the 2D heat map    
    # fig1 = plt.figure()
    fig1, ax = plt.subplots(figsize=(7.5, 6.5), constrained_layout=True)
    # 经过测试后发现，似乎不用转置，直接用 imshowfig 画图就可以得到相应的 xy 图 | Tests showed that transposition seems unnecessary: plotting directly with imshowfig gives the correct xy figure
    # imshowfig = plt.imshow( data_xy, interpolation='bicubic', extent=[X.min(), X.max(), Y.min(), Y.max()] )
    # imshowfig = plt.imshow( numpy.transpose(data_xy), interpolation='bicubic', extent=[X.min(), X.max(), Y.min(), Y.max()] )
    # 不知道为什么，y轴坐标是反的，需要人为处理以下才能化成正确的图 | For some reason the y-axis coordinates are reversed, and manual handling is needed to get a correct figure
    imshowfig = plt.imshow( data_xy, interpolation='bicubic', extent=[X.min(), X.max(), Y.max(), Y.min()],
                            cmap=get_linear_colormap(figure_title), vmin=vmin_lin, vmax=vmax_lin )
    cbar      = plt.colorbar(imshowfig)
    cbar.set_label(get_variable_display(figure_title))                                     # 添加色条 | Add a colorbar
    ax.invert_yaxis()                                                       # 将 y 轴的正负翻转 | Flip the sign of the y axis
    ax.set_title(  format_linear_title(figure_title, time)  )       # 设置标题和轴标签 | Set the title and axis labels
    ax.set_xlabel( r"$x/M$" )
    ax.set_ylabel( r"$y/M$" )
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        plt.savefig( os.path.join(figure_densityplot_outdir, figure_title + " time = " + str(time) + " xy density_plot.pdf") )   # 保存图像 | Save the figure
    plt.savefig( os.path.join(figure_densityplot_outdir, figure_title + " time = " + str(time) + " xy density_plot.png") )   # 由于后面需要使用cv2制作动画，再保存一份png图像 | Since cv2 is needed later to make animations, also save a png copy
    plt.close()

    # 下面画出三维图 | Below, draw the 3D figure
    fig2 = plt.figure(figsize=(8.5, 7.0), constrained_layout=True)                                                       # 创建一个新的图像 | Create a new figure
    ax = fig2.add_subplot( 111, projection='3d' )                             # 创建一个 3D 绘图区域 | Create a 3D plotting area
    # 对插值后的数据进行画图 | Plot the interpolated data
    # ax.plot_surface( X, Y, data_xy, cmap='viridis' )                        # 绘制曲面 | Draw the surface
    surface = ax.plot_surface( X_new, Y_new, data_xy_fit, cmap=get_linear_colormap(figure_title), vmin=vmin_lin, vmax=vmax_lin, linewidth=0, antialiased=True )              # 绘制曲面 | Draw the surface
    cbar = fig2.colorbar(surface, ax=ax, shrink=0.65, pad=0.08)
    cbar.set_label(get_variable_display(figure_title))
    ax.view_init(elev=30, azim=45)
    ax.set_title(  format_linear_title(figure_title, time) )          # 设置标题和轴标签 | Set the title and axis labels
    ax.set_xlabel( r"$x/M$" )
    ax.set_ylabel( r"$y/M$" )
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        plt.savefig( os.path.join(figure_surfaceplot_outdir, figure_title + " time = " + str(time) + " xy surface_plot.pdf") )   # 保存图像 | Save the figure
    plt.savefig( os.path.join(figure_surfaceplot_outdir, figure_title + " time = " + str(time) + " xy surface_plot.png") )   # 由于后面需要使用cv2制作动画，再保存一份png图像 | Since cv2 is needed later to make animations, also save a png copy
    plt.close()

    return

####################################################################################



####################################################################################

## 这是一个对某一二进制数据的画图函数 | This is a plotting function for a given binary data file
## 对 xz 平面数据进行画图 | Plot the data on the xz plane

def get_data_xz( Rmin, Rmax, n, data0, time, figure_title, figure_outdir ):

    figure_contourplot_outdir = os.path.join(figure_outdir, "contour plot")
    figure_densityplot_outdir = os.path.join(figure_outdir, "density plot")
    figure_surfaceplot_outdir = os.path.join(figure_outdir, "surface plot")
    ## 确保保存图像的子目录已存在 | Make sure the subdirectories exist before saving
    os.makedirs(figure_contourplot_outdir, exist_ok=True)
    os.makedirs(figure_densityplot_outdir, exist_ok=True)
    os.makedirs(figure_surfaceplot_outdir, exist_ok=True)

    ## 根据读到的格点信息还原格点坐标 | Reconstruct the grid coordinates from the read-in grid information
    x = numpy.linspace(Rmin[0], Rmax[0], n[0])
    y = numpy.linspace(Rmin[1], Rmax[1], n[1])
    z = numpy.linspace(Rmin[2], Rmax[2], n[2])

    ## 用 meshgrid 建立二维格点坐标 | Build the 2D grid coordinates with meshgrid                             
    X, Z = numpy.meshgrid(x, z)    
    
    ## 补充 numpy.meshgrid 的相关信息 | Supplementary information on numpy.meshgrid
    ## 假设 x 是长度为 nx 的数组，y 为长度为 ny 的数组 | Suppose x is an array of length nx and y is an array of length ny
    ## 而 X, Y = numpy.meshgrid(x, y) 得到的 X 和 Y 都是 (ny, nx) 数组，并且 X 的每一行都是 x 的副本，Y 的每一列都是 y 的副本 | Then X, Y = numpy.meshgrid(x, y) gives X and Y both as (ny, nx) arrays, where each row of X is a copy of x and each column of Y is a copy of y   

    ## 获取 xz 平面上的数据 | Get the data on the xz plane
    '''
    data_xz = data0[:,0,:]
    '''
    index = 0
    ## 找出最接近 y=0 的数据 | Find the data closest to y=0
    for i in range( n[1] ):
        if i > 1:
            if y[i-1] <= 0.0 < y[i]:
                if ( abs(y[i] - 0.0) <= abs(y[i-1] - 0.0) ):
                    index = i
                else:
                    index = i - 1
    data_xz = data0[:,index,:]

    ## Lap0 是 lapse 的扰动，物理 lapse 是 1 + Lap0
    ## Lap0 is the lapse perturbation; the physical lapse is 1 + Lap0
    if ( figure_title.startswith("Lap") ):
        data_xz = 1.0 + data_xz
        
    ## 由于原始数据是按照列排列的，因此我们转置之后再画图 | Since the raw data are arranged in columns, we transpose them before plotting
    ## 经过测试后发现无需转置 | Tests showed that transposition is not needed
    ## data_xz_new = numpy.transpose(data_xz)
    
    ## 设置新坐标，方便对数据进行插值 | Set up new coordinates to make interpolating the data easier 
    x_new = numpy.linspace(Rmin[0], Rmax[0], int(2.5*n[0]))
    y_new = numpy.linspace(Rmin[1], Rmax[1], int(2.5*n[1]))
    z_new = numpy.linspace(Rmin[2], Rmax[2], int(2.5*n[2]))
    X_new, Z_new = numpy.meshgrid(x_new, z_new)
    
    ## 对数据进行插值 | Interpolate the data
    data_xz_fit = scipy.interpolate.griddata( (X.flatten(), Z.flatten()), data_xz.flatten(), (X_new, Z_new), method="cubic" )

    vmin_lin, vmax_lin = get_linear_limits(data_xz_fit, figure_title)
    levels_linear = get_linear_levels(vmin_lin, vmax_lin)

    ## 如果选择了对数画图，画 log 版本的 contour/density/surface 图 | If Log plotting is selected, draw log contour/density/surface plots
    if ( plot_binary_data_is_log(figure_title) ):
        if ( plot_log_data_2d( X, Z, X_new, Z_new, data_xz, data_xz_fit,
                               time, figure_title, figure_outdir, "XZ", r"$x/M$", r"$z/M$" ) ):
            return

    ## 下面画出二维等高线图 | Below, draw the 2D contour plot
    fig, ax = plt.subplots(figsize=(7.5, 6.5), constrained_layout=True)
    # contourf = ax.contourf( X, Z, data_xz, 8, cmap='coolwarm', norm=LogNorm(vmin=1, vmax=10), levels=numpy.logspace(-2, 2, 8))  # 使用'coolwarm'色板，并设置标准色彩映射 | Use the 'coolwarm' colormap and set the standard color mapping
    # contourf = ax.contourf( X, Z, data_xz_0, cmap="viridis" )
    # contour  = ax.contour(  X, Z, data_xz_0, 8, colors='k', linewidths=0.5 )     # 添加等高线 | Add contour lines
    # 由于原始数据是按照列排列的，因此我们转置之后再画图 | Since the raw data are arranged in columns, we transpose them before plotting
    # contourf = ax.contourf( X, Z, data_xz, cmap="viridis" )
    # contour  = ax.contour(  X, Z, data_xz, 8, colors='k', linewidths=0.5 )       # 添加等高线 | Add contour lines
    # 对插值后的数据进行画图 | Plot the interpolated data
    if ( levels_linear is not None ):
        contourf = ax.contourf( X_new, Z_new, data_xz_fit, levels=levels_linear, cmap=get_linear_colormap(figure_title), vmin=vmin_lin, vmax=vmax_lin, extend="both" )
    else:
        contourf = ax.contourf( X_new, Z_new, data_xz_fit, cmap=get_linear_colormap(figure_title) )
    # 添加等高线 | Add contour lines
    ## 常数场没有有意义的等高线，跳过以避免 warning
    ## Constant fields have no meaningful contour lines; skip to avoid a warning
    finite_xz = data_xz_fit[numpy.isfinite(data_xz_fit)]
    if ( finite_xz.size > 0 and numpy.ptp(finite_xz) > 0.0 ):
        contour  = ax.contour(  X_new, Z_new, data_xz_fit, 8, colors='k', linewidths=0.5 )
    cbar     = plt.colorbar(contourf)
    cbar.set_label(get_variable_display(figure_title))                                                      # 添加色条 | Add a colorbar
    ax.set_title(  format_linear_title(figure_title, time) )                       # 设置标题和轴标签 | Set the title and axis labels
    ax.set_xlabel( r"$x/M$" )
    ax.set_ylabel( r"$z/M$" )
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        plt.savefig( os.path.join(figure_contourplot_outdir, figure_title + " time = " + str(time) + " xz contour_plot.pdf") )   # 保存图像 | Save the figure
    plt.savefig( os.path.join(figure_contourplot_outdir, figure_title + " time = " + str(time) + " xz contour_plot.png") )   # 由于后面需要使用cv2制作动画，再保存一份png图像 | Since cv2 is needed later to make animations, also save a png copy
    plt.close()
    
    # 下面画出二维热图 | Below, draw the 2D heat map    
    # fig1 = plt.figure()
    fig1, ax = plt.subplots(figsize=(7.5, 6.5), constrained_layout=True)
    # 经过测试后发现，似乎不用转置，直接用 imshowfig 画图就可以得到相应的 xz 图 | Tests showed that transposition seems unnecessary: plotting directly with imshowfig gives the correct xz figure
    # imshowfig = plt.imshow( data_xz, interpolation='bicubic', extent=[X.min(), X.max(), Z.min(), Z.max()] )
    # imshowfig = plt.imshow( numpy.transpose(data_xz), interpolation='bicubic', extent=[X.min(), X.max(), Z.min(), Z.max()] )
    # 不知道为什么，z轴坐标是反的，需要人为处理以下才能化成正确的图 | For some reason the z-axis coordinates are reversed, and manual handling is needed to get a correct figure
    imshowfig = plt.imshow( data_xz, interpolation='bicubic', extent=[X.min(), X.max(), Z.max(), Z.min()],
                            cmap=get_linear_colormap(figure_title), vmin=vmin_lin, vmax=vmax_lin )
    cbar      = plt.colorbar(imshowfig)
    cbar.set_label(get_variable_display(figure_title))                                     # 添加色条 | Add a colorbar
    ax.invert_yaxis()                                                       # 将 y 轴的正负翻转（对应 z 的数据） | Flip the sign of the y axis (for the z data)
    ax.set_title(  format_linear_title(figure_title, time)  )       # 设置标题和轴标签 | Set the title and axis labels
    ax.set_xlabel( r"$x/M$" )
    ax.set_ylabel( r"$z/M$" )
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        plt.savefig( os.path.join(figure_densityplot_outdir, figure_title + " time = " + str(time) + " xz density_plot.pdf") )   # 保存图像 | Save the figure
    plt.savefig( os.path.join(figure_densityplot_outdir, figure_title + " time = " + str(time) + " xz density_plot.png") )   # 由于后面需要使用cv2制作动画，再保存一份png图像 | Since cv2 is needed later to make animations, also save a png copy
    plt.close()

    # 下面画出三维图 | Below, draw the 3D figure
    fig2 = plt.figure(figsize=(8.5, 7.0), constrained_layout=True)                                                       # 创建一个新的图像 | Create a new figure
    ax = fig2.add_subplot( 111, projection='3d' )                             # 创建一个 3D 绘图区域 | Create a 3D plotting area
    # 对插值后的数据进行画图 | Plot the interpolated data
    # ax.plot_surface( X, Z, data_xz, cmap='viridis' )                        # 绘制曲面 | Draw the surface
    surface = ax.plot_surface( X_new, Z_new, data_xz_fit, cmap=get_linear_colormap(figure_title), vmin=vmin_lin, vmax=vmax_lin, linewidth=0, antialiased=True )              # 绘制曲面 | Draw the surface
    cbar = fig2.colorbar(surface, ax=ax, shrink=0.65, pad=0.08)
    cbar.set_label(get_variable_display(figure_title))
    ax.view_init(elev=30, azim=45)
    ax.set_title(  format_linear_title(figure_title, time) )          # 设置标题和轴标签 | Set the title and axis labels
    ax.set_xlabel( r"$x/M$" )
    ax.set_ylabel( r"$z/M$" )
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        plt.savefig( os.path.join(figure_surfaceplot_outdir, figure_title + " time = " + str(time) + " xz surface_plot.pdf") )   # 保存图像 | Save the figure
    plt.savefig( os.path.join(figure_surfaceplot_outdir, figure_title + " time = " + str(time) + " xz surface_plot.png") )   # 由于后面需要使用cv2制作动画，再保存一份png图像 | Since cv2 is needed later to make animations, also save a png copy
    plt.close()

    return

####################################################################################



####################################################################################

## 这是一个对某一二进制数据的画图函数 | This is a plotting function for a given binary data file
## 对 yz 平面数据进行画图 | Plot the data on the yz plane

def get_data_yz( Rmin, Rmax, n, data0, time, figure_title, figure_outdir ):

    figure_contourplot_outdir = os.path.join(figure_outdir, "contour plot")
    figure_densityplot_outdir = os.path.join(figure_outdir, "density plot")
    figure_surfaceplot_outdir = os.path.join(figure_outdir, "surface plot")
    ## 确保保存图像的子目录已存在 | Make sure the subdirectories exist before saving
    os.makedirs(figure_contourplot_outdir, exist_ok=True)
    os.makedirs(figure_densityplot_outdir, exist_ok=True)
    os.makedirs(figure_surfaceplot_outdir, exist_ok=True)

    ## 根据读到的格点信息还原格点坐标 | Reconstruct the grid coordinates from the read-in grid information
    x = numpy.linspace(Rmin[0], Rmax[0], n[0])
    y = numpy.linspace(Rmin[1], Rmax[1], n[1])
    z = numpy.linspace(Rmin[2], Rmax[2], n[2])

    ## 用 meshgrid 建立二维格点坐标 | Build the 2D grid coordinates with meshgrid                             
    Y, Z = numpy.meshgrid(y, z)    
    
    ## 补充 numpy.meshgrid 的相关信息 | Supplementary information on numpy.meshgrid
    ## 假设 x 是长度为 nx 的数组，y 为长度为 ny 的数组 | Suppose x is an array of length nx and y is an array of length ny
    ## 而 X, Y = numpy.meshgrid(x, y) 得到的 X 和 Y 都是 (ny, nx) 数组，并且 X 的每一行都是 x 的副本，Y 的每一列都是 y 的副本 | Then X, Y = numpy.meshgrid(x, y) gives X and Y both as (ny, nx) arrays, where each row of X is a copy of x and each column of Y is a copy of y   

    ## 获取 yz 平面上的数据 | Get the data on the yz plane
    '''
    data_yz = data0[:,:,0]
    '''
    index = 0
    ## 找出最接近 x=0 的数据 | Find the data closest to x=0
    for i in range( n[0] ):
        if i > 0:
            if x[i-1] <= 0.0 < x[i]:
                if ( abs(x[i] - 0.0) <= abs(x[i-1] - 0.0) ):
                    index = i
                else:
                    index = i - 1
    data_yz = data0[:,:,index]

    ## Lap0 是 lapse 的扰动，物理 lapse 是 1 + Lap0
    ## Lap0 is the lapse perturbation; the physical lapse is 1 + Lap0
    if ( figure_title.startswith("Lap") ):
        data_yz = 1.0 + data_yz
        
    ## 由于原始数据是按照列排列的，因此我们转置之后再画图 | Since the raw data are arranged in columns, we transpose them before plotting
    ## 经过测试后发现无需转置 | Tests showed that transposition is not needed
    ## data_yz_new = numpy.transpose(data_yz)
    
    ## 设置新坐标，方便对数据进行插值 | Set up new coordinates to make interpolating the data easier 
    x_new = numpy.linspace(Rmin[0], Rmax[0], int(2.5*n[0]))
    y_new = numpy.linspace(Rmin[1], Rmax[1], int(2.5*n[1]))
    z_new = numpy.linspace(Rmin[2], Rmax[2], int(2.5*n[2]))
    Y_new, Z_new = numpy.meshgrid(y_new, z_new)
    
    ## 对数据进行插值 | Interpolate the data
    data_yz_fit = scipy.interpolate.griddata( (Y.flatten(), Z.flatten()), data_yz.flatten(), (Y_new, Z_new), method="cubic" )

    vmin_lin, vmax_lin = get_linear_limits(data_yz_fit, figure_title)
    levels_linear = get_linear_levels(vmin_lin, vmax_lin)

    ## 如果选择了对数画图，画 log 版本的 contour/density/surface 图 | If Log plotting is selected, draw log contour/density/surface plots
    if ( plot_binary_data_is_log(figure_title) ):
        if ( plot_log_data_2d( Y, Z, Y_new, Z_new, data_yz, data_yz_fit,
                               time, figure_title, figure_outdir, "YZ", r"$y/M$", r"$z/M$" ) ):
            return

    # 下面画出二维等高线图 | Below, draw the 2D contour plot
    fig, ax = plt.subplots(figsize=(7.5, 6.5), constrained_layout=True)
    # contourf = ax.contourf( Y, Z, data_yz, 8, cmap='coolwarm', norm=LogNorm(vmin=1, vmax=10), levels=numpy.logspace(-2, 2, 8))  # 使用'coolwarm'色板，并设置标准色彩映射 | Use the 'coolwarm' colormap and set the standard color mapping
    # contourf = ax.contourf( Y, Z, data_yz_0, cmap="viridis" )
    # contour  = ax.contour(  Y, Z, data_yz_0, 8, colors='k', linewidths=0.5 )     # 添加等高线 | Add contour lines
    # 由于原始数据是按照列排列的，因此我们转置之后再画图 | Since the raw data are arranged in columns, we transpose them before plotting
    # contourf = ax.contourf( Y, Z, data_yz, cmap="viridis" )
    # contour  = ax.contour(  Y, Z, data_yz, 8, colors='k', linewidths=0.5 )       # 添加等高线 | Add contour lines
    # 对插值后的数据进行画图 | Plot the interpolated data
    if ( levels_linear is not None ):
        contourf = ax.contourf( Y_new, Z_new, data_yz_fit, levels=levels_linear, cmap=get_linear_colormap(figure_title), vmin=vmin_lin, vmax=vmax_lin, extend="both" )
    else:
        contourf = ax.contourf( Y_new, Z_new, data_yz_fit, cmap=get_linear_colormap(figure_title) )
    # 添加等高线 | Add contour lines
    ## 常数场没有有意义的等高线，跳过以避免 warning
    ## Constant fields have no meaningful contour lines; skip to avoid a warning
    finite_yz = data_yz_fit[numpy.isfinite(data_yz_fit)]
    if ( finite_yz.size > 0 and numpy.ptp(finite_yz) > 0.0 ):
        contour  = ax.contour(  Y_new, Z_new, data_yz_fit, 8, colors='k', linewidths=0.5 )
    cbar     = plt.colorbar(contourf)
    cbar.set_label(get_variable_display(figure_title))                                                      # 添加色条 | Add a colorbar
    ax.set_title(  format_linear_title(figure_title, time) )                       # 设置标题和轴标签 | Set the title and axis labels
    ax.set_xlabel( r"$y/M$" )
    ax.set_ylabel( r"$z/M$" )
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        plt.savefig( os.path.join(figure_contourplot_outdir, figure_title + " time = " + str(time) + " yz contour_plot.pdf") )   # 保存图像 | Save the figure
    plt.savefig( os.path.join(figure_contourplot_outdir, figure_title + " time = " + str(time) + " yz contour_plot.png") )   # 由于后面需要使用cv2制作动画，再保存一份png图像 | Since cv2 is needed later to make animations, also save a png copy
    plt.close()
    
    # 下面画出二维热图 | Below, draw the 2D heat map    
    # fig1 = plt.figure()
    fig1, ax = plt.subplots(figsize=(7.5, 6.5), constrained_layout=True)
    # 经过测试后发现，似乎不用转置，直接用 imshowfig 画图就可以得到相应的 yz 图 | Tests showed that transposition seems unnecessary: plotting directly with imshowfig gives the correct yz figure
    # imshowfig = plt.imshow( data_yz, interpolation='bicubic', extent=[Y.min(), Y.max(), Z.min(), Z.max()] )
    # imshowfig = plt.imshow( numpy.transpose(data_yz), interpolation='bicubic', extent=[Y.min(), Y.max(), Z.min(), Z.max()] )
    # 不知道为什么，z轴坐标是反的，需要人为处理以下才能化成正确的图 | For some reason the z-axis coordinates are reversed, and manual handling is needed to get a correct figure
    imshowfig = plt.imshow( data_yz, interpolation='bicubic', extent=[Y.min(), Y.max(), Z.max(), Z.min()],
                            cmap=get_linear_colormap(figure_title), vmin=vmin_lin, vmax=vmax_lin )
    cbar      = plt.colorbar(imshowfig)
    cbar.set_label(get_variable_display(figure_title))                                     # 添加色条 | Add a colorbar
    ax.invert_yaxis()                                                       # 将 y 轴的正负翻转（对应 z 的数据） | Flip the sign of the y axis (for the z data)
    ax.set_title(  format_linear_title(figure_title, time)  )       # 设置标题和轴标签 | Set the title and axis labels
    ax.set_xlabel( r"$y/M$" )
    ax.set_ylabel( r"$z/M$" )
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        plt.savefig( os.path.join(figure_densityplot_outdir, figure_title + " time = " + str(time) + " yz density_plot.pdf") )   # 保存图像 | Save the figure
    plt.savefig( os.path.join(figure_densityplot_outdir, figure_title + " time = " + str(time) + " yz density_plot.png") )   # 由于后面需要使用cv2制作动画，再保存一份png图像 | Since cv2 is needed later to make animations, also save a png copy
    plt.close()

    # 下面画出三维图 | Below, draw the 3D figure
    fig2 = plt.figure(figsize=(8.5, 7.0), constrained_layout=True)                                                       # 创建一个新的图像 | Create a new figure
    ax = fig2.add_subplot( 111, projection='3d' )                             # 创建一个 3D 绘图区域 | Create a 3D plotting area
    # 对插值后的数据进行画图 | Plot the interpolated data
    # ax.plot_surface( X, Z, data_xz, cmap='viridis' )                        # 绘制曲面 | Draw the surface
    surface = ax.plot_surface( Y_new, Z_new, data_yz_fit, cmap=get_linear_colormap(figure_title), vmin=vmin_lin, vmax=vmax_lin, linewidth=0, antialiased=True )              # 绘制曲面 | Draw the surface
    cbar = fig2.colorbar(surface, ax=ax, shrink=0.65, pad=0.08)
    cbar.set_label(get_variable_display(figure_title))
    ax.view_init(elev=30, azim=45)
    ax.set_title(  format_linear_title(figure_title, time) )          # 设置标题和轴标签 | Set the title and axis labels
    ax.set_xlabel( r"$y/M$" )
    ax.set_ylabel( r"$z/M$" )
    if ( input_data.enable_pdf_for_binary_plot == "yes" ):
        plt.savefig( os.path.join(figure_surfaceplot_outdir, figure_title + " time = " + str(time) + " yz surface_plot.pdf") )   # 保存图像 | Save the figure
    plt.savefig( os.path.join(figure_surfaceplot_outdir, figure_title + " time = " + str(time) + " yz surface_plot.png") )   # 由于后面需要使用cv2制作动画，再保存一份png图像 | Since cv2 is needed later to make animations, also save a png copy
    plt.close()

    return

####################################################################################



####################################################################################

## 该函数生成若干文件夹存放二进制数据对应的图 | This function creates several folders to store the figures of the binary data

def generate_binary_data_plot_directory( figure_outdir ):

    ## 设定文件夹目录 | Set the folder directories
    figure_outdir_xy = os.path.join( figure_outdir, "XY plot" )
    figure_outdir_xz = os.path.join( figure_outdir, "XZ plot" )
    figure_outdir_yz = os.path.join( figure_outdir, "YZ plot" )
    
    surface_plot_outdir_xy = os.path.join( figure_outdir_xy, "surface plot" )
    surface_plot_outdir_xz = os.path.join( figure_outdir_xz, "surface plot" )
    surface_plot_outdir_yz = os.path.join( figure_outdir_yz, "surface plot" )
    
    density_plot_outdir_xy = os.path.join( figure_outdir_xy, "density plot" )
    density_plot_outdir_xz = os.path.join( figure_outdir_xz, "density plot" )
    density_plot_outdir_yz = os.path.join( figure_outdir_yz, "density plot" )

    contour_plot_outdir_xy = os.path.join( figure_outdir_xy, "contour plot" )
    contour_plot_outdir_xz = os.path.join( figure_outdir_xz, "contour plot" )
    contour_plot_outdir_yz = os.path.join( figure_outdir_yz, "contour plot" )
    
    ## 根据输入文件设定生成对应的文件夹 | Generate the corresponding folders according to the input file settings

    if (input_data.plot_binary_data_set == "xy-xz-yz-plot"):
        
        os.mkdir( figure_outdir_xy )
        os.mkdir( figure_outdir_xz )
        os.mkdir( figure_outdir_yz )

        os.mkdir( surface_plot_outdir_xy )
        os.mkdir( surface_plot_outdir_xz )
        os.mkdir( surface_plot_outdir_yz )

        os.mkdir( density_plot_outdir_xy )
        os.mkdir( density_plot_outdir_xz )
        os.mkdir( density_plot_outdir_yz )

        os.mkdir( contour_plot_outdir_xy )
        os.mkdir( contour_plot_outdir_xz )
        os.mkdir( contour_plot_outdir_yz )

    elif (input_data.plot_binary_data_set == "xy-plot"):

        os.mkdir( figure_outdir_xy )

        os.mkdir( surface_plot_outdir_xy )
        os.mkdir( density_plot_outdir_xy )
        os.mkdir( contour_plot_outdir_xy )

    elif (input_data.plot_binary_data_set == "xz-plot"):

        os.mkdir( figure_outdir_xz )

        os.mkdir( surface_plot_outdir_xz )
        os.mkdir( density_plot_outdir_xz )
        os.mkdir( contour_plot_outdir_yz )

    elif (input_data.plot_binary_data_set == "yz-plot"):

        os.mkdir( figure_outdir_yz )

        os.mkdir( surface_plot_outdir_yz )
        os.mkdir( density_plot_outdir_yz )
        os.mkdir( contour_plot_outdir_yz )

    return

####################################################################################

