#ifndef DUMP_3D_H
#define DUMP_3D_H

/* ************************************************************************* //
//                              dump_3d.h                                     //
//                                                                            //
//  AMSS-NCKU 3D 体数据输出的统一入口 | unified entry for 3D volume dumps     //
//                                                                            //
//  按 input.par 中 "ABE::output binary format" 的值把一个矩形网格标量场      //
//  写成用户选择的格式:                                                        //
//    "C-bin-format"(默认)  原有 68 字节头 + 小端 double 裸二进制             //
//                          (与历史输出逐字节一致)                             //
//    "vtk-format"          VTK legacy(.vtk,大端 double,多变量聚合)           //
//    "hdf5-format"         每个输出时刻一个 .h5 + .xmf 侧车                   //
//    "all-format"          三种同时输出                                       //
//  参数缺失或取值未知时按 "C-bin-format" 处理(老输入文件完全兼容)。          //
//                                                                            //
//  Dumps one rectilinear-grid scalar field in the user-selected format       //
//  according to "ABE::output binary format" in input.par.  A missing or      //
//  unrecognized value falls back to "C-bin-format", so old parfiles keep     //
//  working unchanged.                                                        //
//                                                                            //
//  文件命名(与历史 C-bin 命名一致,tag 为空时无前缀):                         //
//    C-bin: <out_dir>/[tag_]LevXX-YY_<var>_<ncount>.bin                      //
//    VTK  : <out_dir>/[tag_]LevXX-YY_<ncount>.vtk     (该网格所有变量共用)   //
//    HDF5 : <out_dir>/[tag_]dump_<ncount>.h5 + .xmf   (该时刻所有网格共用)   //
// ***************************************************************************/

void dump_3d(const char *out_dir, const char *tag, const char *groupname,
             const char *varname, int ncount, double time,
             int nx, int ny, int nz,
             double xmin, double xmax,
             double ymin, double ymax,
             double zmin, double zmax,
             const double *data);

#endif /* DUMP_3D_H */
