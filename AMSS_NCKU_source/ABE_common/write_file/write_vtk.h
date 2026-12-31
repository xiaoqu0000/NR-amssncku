#ifndef WRITE_VTK_H
#define WRITE_VTK_H

/* ************************************************************************* //
//                              write_vtk.h                                   //
//                                                                            //
//  AMSS-NCKU 的 VTK legacy 输出 | VTK legacy output for AMSS-NCKU            //
//                                                                            //
//  将一个矩形网格标量场写入 VTK legacy 文件(VisIt/ParaView 可直接打开)。     //
//  同一网格的多个变量聚合进同一个文件:第一次调用(文件不存在或早于本进程      //
//  启动)创建文件并写出文件头与网格坐标,之后的调用向文件追加新的 SCALARS 段。  //
//  数据为 float64、大端字节序(VTK legacy 二进制格式的要求)。                //
//                                                                            //
//  Write one rectilinear-grid scalar field into a VTK legacy file that       //
//  VisIt/ParaView can open directly.  Multiple variables of the same grid    //
//  are aggregated into one file: the first call (file missing, or older      //
//  than this process) creates the file with the header and the mesh; later   //
//  calls append a new SCALARS section.  Data are float64 in big-endian      //
//  byte order, as required by the legacy VTK binary format.                  //
//                                                                            //
//  格式沿用 LLNL VisIt 官方 visit_writer 库的 legacy VTK 写法。              //
//  The format follows the legacy-VTK layout of the official LLNL VisIt       //
//  visit_writer library.                                                     //
// ***************************************************************************/

void write_vtk_rectilinear(const char *filename, const char *varname,
                           int nx, int ny, int nz,
                           double xmin, double xmax,
                           double ymin, double ymax,
                           double zmin, double zmax,
                           double time, const double *data);

#endif /* WRITE_VTK_H */
