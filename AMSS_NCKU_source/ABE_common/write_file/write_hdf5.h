#ifndef WRITE_HDF5_H
#define WRITE_HDF5_H

/* ************************************************************************* //
//                              write_hdf5.h                                  //
//                                                                            //
//  AMSS-NCKU 的 HDF5 输出 | HDF5 output for AMSS-NCKU                        //
//                                                                            //
//  每个输出时刻一个 .h5 文件:每个网格(如 Lev00-00)一个 group,内含该网格     //
//  的所有变量(double 数据集,维度 (nz,ny,nx))、坐标数组 X/Y/Z 以及 time/     //
//  bbox/shape 属性。同时生成同名 .xmf(XDMF)侧车文件,VisIt/ParaView 打开     //
//  .xmf 即可原生读取。所有写操作仅在单个进程上进行,链接串行 HDF5 即可。      //
//                                                                            //
//  One .h5 file per dump time: one group per grid (e.g. Lev00-00) holding   //
//  all variables of that grid (double datasets with dims (nz,ny,nx)), the   //
//  coordinate arrays X/Y/Z, and time/bbox/shape attributes.  A same-named   //
//  .xmf (XDMF) sidecar is regenerated so VisIt/ParaView can read the data   //
//  natively.  All writes happen on a single process, so serial HDF5 is      //
//  enough.                                                                   //
// ***************************************************************************/

void write_hdf5_dump(const char *h5filename, const char *groupname,
                     const char *varname, double time,
                     int nx, int ny, int nz,
                     double xmin, double xmax,
                     double ymin, double ymax,
                     double zmin, double zmax,
                     const double *data);

#endif /* WRITE_HDF5_H */
