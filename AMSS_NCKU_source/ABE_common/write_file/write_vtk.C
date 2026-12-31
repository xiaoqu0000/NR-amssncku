#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>

#include "write_vtk.h"

/* ************************************************************************* //
//                              write_vtk.C                                   //
// ***************************************************************************/

/* 小端机器上把 8 字节 double 换为大端(VTK legacy 二进制要求大端)
   Swap an 8-byte double to big-endian on little-endian machines (the legacy
   VTK binary format requires big-endian).  与 visit_writer.C 的
   force_big_endian 同样的运行时判定 | runtime endianness test identical to
   force_big_endian in visit_writer.C. */
static void force_big_endian8(unsigned char *bytes)
{
    static int doneTest = 0;
    static int shouldSwap = 0;
    if (!doneTest)
    {
        int tmp1 = 1;
        unsigned char *tmp2 = (unsigned char *)&tmp1;
        if (*tmp2 != 0)
            shouldSwap = 1;
        doneTest = 1;
    }

    if (shouldSwap)
    {
        unsigned char tmp;
        tmp = bytes[0]; bytes[0] = bytes[7]; bytes[7] = tmp;
        tmp = bytes[1]; bytes[1] = bytes[6]; bytes[6] = tmp;
        tmp = bytes[2]; bytes[2] = bytes[5]; bytes[5] = tmp;
        tmp = bytes[3]; bytes[3] = bytes[4]; bytes[4] = tmp;
    }
}

static void write_be_double(FILE *fp, double val)
{
    force_big_endian8((unsigned char *)&val);
    fwrite(&val, sizeof(double), 1, fp);
}

/* 均匀网格坐标轴 | uniform coordinate axis */
static void write_coord_array(FILE *fp, int n, double a, double b)
{
    double d = (n > 1) ? (b - a) / (n - 1) : 0.0;
    int i;
    for (i = 0; i < n; i++)
        write_be_double(fp, a + i * d);
}

/* 本进程的启动时刻,用于识别上次运行留下的同名旧文件
   Start time of this process, used to detect stale files left by a previous
   run: 旧文件必须重建,否则追加变量会损坏数据
   stale files must be recreated, otherwise appending would corrupt them. */
static time_t program_start(void)
{
    static time_t t = (time_t)0;
    if (t == (time_t)0)
        t = time(NULL);
    return t;
}

void write_vtk_rectilinear(const char *filename, const char *varname,
                           int nx, int ny, int nz,
                           double xmin, double xmax,
                           double ymin, double ymax,
                           double zmin, double zmax,
                           double time, const double *data)
{
    struct stat st;
    int fresh = (stat(filename, &st) != 0) || (st.st_mtime < program_start());

    FILE *fp = fopen(filename, fresh ? "wb" : "ab");
    if (fp == NULL)
    {
        fprintf(stderr, "write_vtk: can't open %s for output.\n", filename);
        return;
    }

    if (fresh)
    {
        fprintf(fp, "# vtk DataFile Version 2.0\n");
        fprintf(fp, "AMSS-NCKU dump: t = %.15g (vtk-format)\n", time);
        fprintf(fp, "BINARY\n");
        fprintf(fp, "DATASET RECTILINEAR_GRID\n");
        fprintf(fp, "DIMENSIONS %d %d %d\n", nx, ny, nz);

        fprintf(fp, "X_COORDINATES %d double\n", nx);
        write_coord_array(fp, nx, xmin, xmax);
        fprintf(fp, "\nY_COORDINATES %d double\n", ny);
        write_coord_array(fp, ny, ymin, ymax);
        fprintf(fp, "\nZ_COORDINATES %d double\n", nz);
        write_coord_array(fp, nz, zmin, zmax);
        fprintf(fp, "\nPOINT_DATA %d\n", nx * ny * nz);
    }
    else
    {
        /* 上一个二进制段之后补一个换行,再开始新的文本段
           terminate the previous binary section before the next text header */
        fprintf(fp, "\n");
    }

    fprintf(fp, "SCALARS %s double\n", varname);
    fprintf(fp, "LOOKUP_TABLE default\n");

    /* 数据与 C-bin 输出同样的 C 序(x 最快),VTK legacy 原生就是 x 最快,无需重排
       Same C ordering as the C-bin dump (x fastest), which is already the
       ordering the legacy VTK format expects -- no reshuffling needed. */
    long i, n = (long)nx * (long)ny * (long)nz;
    for (i = 0; i < n; i++)
        write_be_double(fp, data[i]);

    fclose(fp);
}
