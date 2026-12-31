#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <string>
#include <vector>

#include <hdf5.h>

#include "write_hdf5.h"

/* ************************************************************************* //
//                              write_hdf5.C                                  //
//                                                                            //
//  兼容 HDF5 1.10 与 1.12+ API(H5Literate/H5Oget_info_by_name 等)            //
//  Compatible with the HDF5 1.10 and 1.12+ APIs.                             //
// ***************************************************************************/

/* 本进程启动时刻,识别上次运行留下的旧文件(必须重建,防止数据混杂)
   Process start time, used to recreate stale files from previous runs. */
static time_t program_start(void)
{
    static time_t t = (time_t)0;
    if (t == (time_t)0)
        t = time(NULL);
    return t;
}

static void write_1d_dataset(hid_t grp, const char *name, int n, double a, double b)
{
    hsize_t dim = (hsize_t)n;
    double d = (n > 1) ? (b - a) / (n - 1) : 0.0;
    std::vector<double> x(n);
    for (int i = 0; i < n; i++)
        x[i] = a + i * d;

    hid_t space = H5Screate_simple(1, &dim, NULL);
    hid_t dset = H5Dcreate2(grp, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (dset >= 0)
    {
        H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, x.data());
        H5Dclose(dset);
    }
    H5Sclose(space);
}

static void write_scalar_attribute(hid_t obj, const char *name, double value)
{
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate2(obj, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT);
    if (attr >= 0)
    {
        H5Awrite(attr, H5T_NATIVE_DOUBLE, &value);
        H5Aclose(attr);
    }
    H5Sclose(space);
}

/* XDMF 侧车文件的回调上下文 | callback context for the XDMF writer */
struct xmf_ctx
{
    std::string xml;   /* 累积的 XML 文本 | accumulated XML text */
    std::string h5ref; /* .h5 文件的基本名 | basename of the .h5 file */
};

static herr_t xmf_dataset_cb(hid_t grp, const char *name, const H5L_info_t *, void *ctx)
{
    xmf_ctx *c = (xmf_ctx *)ctx;

    if (!strcmp(name, "X") || !strcmp(name, "Y") || !strcmp(name, "Z"))
        return 0;

    hid_t dset;
    H5E_BEGIN_TRY
    {
        dset = H5Dopen2(grp, name, H5P_DEFAULT);
    }
    H5E_END_TRY;
    if (dset < 0)
        return 0;

    hid_t space = H5Dget_space(dset);
    hsize_t dims[3] = {1, 1, 1};
    H5Sget_simple_extent_dims(space, dims, NULL);

    char buf[1024];
    snprintf(buf, sizeof buf,
             "   <Attribute Name=\"%s\" AttributeType=\"Scalar\" Center=\"Node\">\n"
             "    <DataItem Dimensions=\"%llu %llu %llu\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">%s:/%s</DataItem>\n"
             "   </Attribute>\n",
             name, (unsigned long long)dims[0], (unsigned long long)dims[1],
             (unsigned long long)dims[2], c->h5ref.c_str(), name);
    c->xml += buf;

    H5Sclose(space);
    H5Dclose(dset);
    return 0;
}

static herr_t xmf_group_cb(hid_t file, const char *name, const H5L_info_t *, void *ctx)
{
    xmf_ctx *c = (xmf_ctx *)ctx;

#if H5_VERSION_GE(1, 12, 0)
    H5O_info2_t info;
#else
    H5O_info_t info;
#endif
    herr_t st;
    H5E_BEGIN_TRY
    {
#if H5_VERSION_GE(1, 12, 0)
        st = H5Oget_info_by_name3(file, name, &info, H5O_INFO_BASIC, H5P_DEFAULT);
#else
        st = H5Oget_info_by_name(file, name, &info, H5P_DEFAULT);
#endif
    }
    H5E_END_TRY;
    if (st < 0 || info.type != H5O_TYPE_GROUP)
        return 0;

    hid_t grp;
    H5E_BEGIN_TRY
    {
        grp = H5Gopen2(file, name, H5P_DEFAULT);
    }
    H5E_END_TRY;
    if (grp < 0)
        return 0;

    /* 网格维度从 X/Y/Z 坐标数组的长度读出 | grid dimensions read off the X/Y/Z
       coordinate datasets */
    const char axis_names[3] = {'X', 'Y', 'Z'};
    int naxis[3] = {0, 0, 0};
    for (int k = 0; k < 3; k++)
    {
        char an[2] = {axis_names[k], 0};
        H5E_BEGIN_TRY
        {
            hid_t d = H5Dopen2(grp, an, H5P_DEFAULT);
            if (d >= 0)
            {
                hid_t s = H5Dget_space(d);
                hsize_t dd[1] = {1};
                H5Sget_simple_extent_dims(s, dd, NULL);
                naxis[k] = (int)dd[0];
                H5Sclose(s);
                H5Dclose(d);
            }
        }
        H5E_END_TRY;
    }

    /* XDMF 3DRectMesh 的维度顺序是 k j i(即 nz ny nx)
       the 3DRectMesh dimension order is k j i, i.e. nz ny nx */
    char buf[2048];
    snprintf(buf, sizeof buf,
             "  <Grid Name=\"%s\" GridType=\"Uniform\">\n"
             "   <Topology TopologyType=\"3DRectMesh\" NumberOfElements=\"%d %d %d\"/>\n"
             "   <Geometry GeometryType=\"VXOVYVZ\">\n"
             "    <DataItem Dimensions=\"%d\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">%s:/%s/X</DataItem>\n"
             "    <DataItem Dimensions=\"%d\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">%s:/%s/Y</DataItem>\n"
             "    <DataItem Dimensions=\"%d\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">%s:/%s/Z</DataItem>\n"
             "   </Geometry>\n",
             name, naxis[2], naxis[1], naxis[0],
             naxis[0], c->h5ref.c_str(), name,
             naxis[1], c->h5ref.c_str(), name,
             naxis[2], c->h5ref.c_str(), name);
    c->xml += buf;

    hsize_t idx = 0;
    H5Literate(grp, H5_INDEX_NAME, H5_ITER_NATIVE, &idx, xmf_dataset_cb, ctx);

    c->xml += "  </Grid>\n";
    H5Gclose(grp);
    return 0;
}

/* 依据 .h5 文件的当前内容重写 .xmf 侧车 | regenerate the .xmf sidecar from the
   current content of the .h5 file */
static void write_xmf_sidecar(const char *h5filename, double time)
{
    std::string xmf(h5filename);
    if (xmf.length() > 3 && xmf.substr(xmf.length() - 3) == ".h5")
        xmf.replace(xmf.length() - 3, 3, ".xmf");
    else
        xmf += ".xmf";

    /* .h5 的基本名(与 .xmf 同目录,VisIt 按相对路径解析)
       basename of the .h5 (sits next to the .xmf; VisIt resolves it relatively) */
    std::string base = h5filename;
    size_t slash = base.find_last_of('/');
    if (slash != std::string::npos)
        base = base.substr(slash + 1);

    hid_t file = H5Fopen(h5filename, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file < 0)
        return;

    xmf_ctx ctx;
    ctx.h5ref = base;

    char head[512];
    snprintf(head, sizeof head,
             "<?xml version=\"1.0\" ?>\n"
             "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n"
             "<Xdmf Version=\"2.0\">\n"
             " <Domain Name=\"AMSS-NCKU\">\n"
             "  <Grid Name=\"AMSS-NCKU dump\" GridType=\"Collection\" CollectionType=\"Spatial\">\n"
             "   <Time TimeValue=\"%.15g\"/>\n",
             time);
    ctx.xml = head;

    hsize_t idx = 0;
    H5Literate(file, H5_INDEX_NAME, H5_ITER_NATIVE, &idx, xmf_group_cb, &ctx);

    ctx.xml += "  </Grid>\n </Domain>\n</Xdmf>\n";
    H5Fclose(file);

    FILE *fp = fopen(xmf.c_str(), "w");
    if (fp == NULL)
        return;
    fwrite(ctx.xml.c_str(), 1, ctx.xml.size(), fp);
    fclose(fp);
}

void write_hdf5_dump(const char *h5filename, const char *groupname,
                     const char *varname, double time,
                     int nx, int ny, int nz,
                     double xmin, double xmax,
                     double ymin, double ymax,
                     double zmin, double zmax,
                     const double *data)
{
    struct stat st;
    int have = (stat(h5filename, &st) == 0);
    int stale = have && (st.st_mtime < program_start());

    hid_t file;
    if (!have || stale)
        file = H5Fcreate(h5filename, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    else
        file = H5Fopen(h5filename, H5F_ACC_RDWR, H5P_DEFAULT);
    if (file < 0)
    {
        fprintf(stderr, "write_hdf5: can't open %s for output.\n", h5filename);
        return;
    }

    hid_t grp;
    H5E_BEGIN_TRY
    {
        grp = H5Gopen2(file, groupname, H5P_DEFAULT);
    }
    H5E_END_TRY;
    if (grp < 0)
        grp = H5Gcreate2(file, groupname, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (grp < 0)
    {
        fprintf(stderr, "write_hdf5: can't create group /%s in %s.\n", groupname, h5filename);
        H5Fclose(file);
        return;
    }

    /* 坐标数组与属性只需写一次(每个网格组) | coordinates and attributes once per group */
    htri_t hasX;
    H5E_BEGIN_TRY
    {
        hasX = H5Lexists(grp, "X", H5P_DEFAULT);
    }
    H5E_END_TRY;
    if (hasX <= 0)
    {
        write_1d_dataset(grp, "X", nx, xmin, xmax);
        write_1d_dataset(grp, "Y", ny, ymin, ymax);
        write_1d_dataset(grp, "Z", nz, zmin, zmax);

        write_scalar_attribute(grp, "time", time);
        double bbox[6] = {xmin, xmax, ymin, ymax, zmin, zmax};
        hsize_t dim6 = 6;
        hid_t space = H5Screate_simple(1, &dim6, NULL);
        hid_t attr = H5Acreate2(grp, "bbox", H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT);
        if (attr >= 0)
        {
            H5Awrite(attr, H5T_NATIVE_DOUBLE, bbox);
            H5Aclose(attr);
        }
        H5Sclose(space);

        long long shape[3] = {nx, ny, nz};
        hsize_t dim3 = 3;
        space = H5Screate_simple(1, &dim3, NULL);
        attr = H5Acreate2(grp, "shape", H5T_NATIVE_LLONG, space, H5P_DEFAULT, H5P_DEFAULT);
        if (attr >= 0)
        {
            H5Awrite(attr, H5T_NATIVE_LLONG, shape);
            H5Aclose(attr);
        }
        H5Sclose(space);
    }

    /* 变量数据集:维度 (nz,ny,nx) 与 C 序数据(x 最快)天然一致
       variable dataset: dims (nz,ny,nx) match the C-order data (x fastest) */
    htri_t exists;
    H5E_BEGIN_TRY
    {
        exists = H5Lexists(grp, varname, H5P_DEFAULT);
    }
    H5E_END_TRY;
    if (exists > 0)
        H5Ldelete(grp, varname, H5P_DEFAULT);

    hsize_t dims[3] = {(hsize_t)nz, (hsize_t)ny, (hsize_t)nx};
    hid_t space = H5Screate_simple(3, dims, NULL);
    hid_t dset = H5Dcreate2(grp, varname, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (dset >= 0)
    {
        H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
        H5Dclose(dset);
    }
    H5Sclose(space);

    H5Gclose(grp);
    H5Fclose(file);

    /* 每次调用后重写侧车,使其覆盖文件中当前所有网格与变量
       rewrite the sidecar after each call so it covers every grid and
       variable currently present in the file */
    write_xmf_sidecar(h5filename, time);
}
