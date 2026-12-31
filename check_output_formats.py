#################################################
##
## 三种输出格式的一致性自检脚本 | Consistency self-check across the three output formats
##
## 用法 | Usage:  python3 check_output_formats.py <binary_output 目录>
##
## 对目录中的每组 (网格, 变量, 时刻):分别读取 C-bin(.bin)、VTK(.vtk)、
## HDF5(.h5) 中的同一份数据,逐元素比对数组内容、物理时间与坐标范围。
## For every (grid, variable, dump time) triple in the directory, read the
## same data from the C-bin (.bin), VTK (.vtk) and HDF5 (.h5) outputs and
## compare the array contents, the physical time and the coordinate ranges
## element by element.
##
#################################################

import os
import re
import sys
import glob

import numpy
import h5py

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_vtk_xiaoqu import read_vtk_file

#########################################################################################

def read_cbin( filename ):
    with open( filename, 'rb' ) as file:
        physical_time = numpy.fromfile( file, dtype=numpy.float64, count=1 ).item()
        nx, ny, nz    = numpy.fromfile( file, dtype=numpy.int32,   count=3 )
        xmin, xmax    = numpy.fromfile( file, dtype=numpy.float64, count=2 )
        ymin, ymax    = numpy.fromfile( file, dtype=numpy.float64, count=2 )
        zmin, zmax    = numpy.fromfile( file, dtype=numpy.float64, count=2 )
        data          = numpy.fromfile( file, dtype=numpy.float64 )
    return ( physical_time, int(nx), int(ny), int(nz),
             (xmin.item(), xmax.item(), ymin.item(), ymax.item(), zmin.item(), zmax.item()),
             data )

#########################################################################################

def main():

    if ( len(sys.argv) != 2 ):
        print(" 用法 | Usage: python3 check_output_formats.py <binary_output dir>")
        sys.exit(1)

    outdir = sys.argv[1]

    n_check = 0
    n_ok    = 0
    problems = []

    for binfile in sorted( glob.glob( os.path.join(outdir, '*.bin') ) ):

        base = os.path.basename(binfile)
        matched = re.match( r"(Lev\d{2}(?:-\d{2})?)_(\S+)_(\d{5})\.bin", base )
        if ( not matched ):
            continue
        groupname, varname, ncount = matched.group(1), matched.group(2), matched.group(3)

        time_c, nx, ny, nz, bbox_c, data_c = read_cbin(binfile)
        data_c = data_c.reshape( (nz, ny, nx) )

        ##############################################

        vtkfile = os.path.join( outdir, f"{groupname}_{ncount}.vtk" )
        if ( os.path.isfile(vtkfile) ):
            time_v, N_v, Rmin_v, Rmax_v, variables = read_vtk_file(vtkfile)
            if ( varname not in variables ):
                problems.append( f"{base}: 变量 {varname} 不在 {os.path.basename(vtkfile)} 中 | missing in vtk" )
            else:
                data_v = variables[varname].reshape( (N_v[2], N_v[1], N_v[0]) )
                ok_shape = (N_v == [nx, ny, nz])
                ok_time  = (abs(time_v - time_c) <= 1e-12 * max(1.0, abs(time_c)))
                ok_bbox  = (numpy.allclose([Rmin_v[0],Rmax_v[0],Rmin_v[1],Rmax_v[1],Rmin_v[2],Rmax_v[2]], bbox_c, rtol=0, atol=1e-12))
                ok_data  = numpy.array_equal(data_c, data_v)
                if ( ok_shape and ok_time and ok_bbox and ok_data ):
                    n_ok += 1
                else:
                    problems.append( f"{base}: VTK 不一致 shape={ok_shape} time={ok_time} bbox={ok_bbox} data={ok_data}" )
                del data_v
        else:
            problems.append( f"{base}: 未找到对应 VTK 文件 | no matching .vtk" )

        ##############################################

        h5file = os.path.join( outdir, f"dump_{ncount}.h5" )
        if ( os.path.isfile(h5file) ):
            with h5py.File( h5file, 'r' ) as h5:
                if ( groupname not in h5 or varname not in h5[groupname] ):
                    problems.append( f"{base}: 不在 {os.path.basename(h5file)} 中 | missing in h5" )
                else:
                    grp = h5[groupname]
                    data_h = grp[varname][()]
                    time_h = float(grp.attrs["time"])
                    bbox_h = numpy.asarray(grp.attrs["bbox"], dtype=numpy.float64)
                    ok_shape = (list(data_h.shape) == [nz, ny, nx])
                    ok_time  = (abs(time_h - time_c) <= 1e-12 * max(1.0, abs(time_c)))
                    ok_bbox  = numpy.allclose(bbox_h, bbox_c, rtol=0, atol=1e-12)
                    ok_data  = numpy.array_equal(data_c, data_h)
                    if ( ok_shape and ok_time and ok_bbox and ok_data ):
                        n_ok += 1
                    else:
                        problems.append( f"{base}: HDF5 不一致 shape={ok_shape} time={ok_time} bbox={ok_bbox} data={ok_data}" )
        else:
            problems.append( f"{base}: 未找到对应 HDF5 文件 | no matching dump_{ncount}.h5" )

        n_check += 1
        print( f" 检查 | checked: {base}" )

    ##############################################

    print()
    print( " ================ 检查结果 | summary ================" )
    print( f" C-bin 文件数 | .bin files checked : {n_check}" )
    print( f" 通过的交叉比对 | passed cross-checks : {n_ok} / {2*n_check} (VTK 与 HDF5 各一 | one each)" )
    if ( problems ):
        print( " 问题清单 | problems:" )
        for p in problems:
            print( "   -", p )
        sys.exit(1)
    print( " 三种格式的数据完全一致 | all three formats agree exactly " )

#########################################################################################

if ( __name__ == "__main__" ):
    main()
