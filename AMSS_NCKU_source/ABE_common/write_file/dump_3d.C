#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>
#include <map>

#include "parameters.h"
#include "write_vtk.h"
#include "write_hdf5.h"
#include "dump_3d.h"

/* ************************************************************************* //
//                              dump_3d.C                                     //
// ***************************************************************************/

static void trim_string(std::string &s)
{
    size_t b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos)
    {
        s.clear();
        return;
    }
    size_t e = s.find_last_not_of(" \t\r\n");
    s = s.substr(b, e - b + 1);
}

/* 读取用户选择的输出格式 | read the user-selected output format.
   先查 parameters::str_par;没有则从 input 文件惰性解析一次并缓存
   (与 Parallel.C 中 "output dir" 的容错解析模式一致)。
   First look up parameters::str_par; if absent, lazily parse the input file
   once and cache the result (same fallback pattern Parallel.C uses for
   "output dir").  缺省 "C-bin-format" | default "C-bin-format". */
static const std::string &get_output_format(void)
{
    static std::string fmt;
    static bool resolved = false;
    if (resolved)
        return fmt;
    resolved = true;

    fmt = "C-bin-format";
    std::map<std::string, std::string>::const_iterator it = parameters::str_par.find("output binary format");
    if (it != parameters::str_par.end())
    {
        fmt = it->second;
        trim_string(fmt);
        return fmt;
    }

    it = parameters::str_par.find("inputpar");
    if (it != parameters::str_par.end())
    {
        FILE *f = fopen(it->second.c_str(), "r");
        if (f)
        {
            char line[512];
            while (fgets(line, sizeof line, f))
            {
                if (strncmp(line, "ABE::", 5) != 0)
                    continue;
                char *p = strstr(line + 5, "output binary format");
                if (p == NULL)
                    continue;
                char *eq = strchr(p, '=');
                if (eq == NULL)
                    break;
                std::string v(eq + 1);
                trim_string(v);
                if (!v.empty())
                {
                    fmt = v;
                    parameters::str_par["output binary format"] = v;
                }
                break;
            }
            fclose(f);
        }
    }
    return fmt;
}

void dump_3d(const char *out_dir, const char *tag, const char *groupname,
             const char *varname, int ncount, double time,
             int nx, int ny, int nz,
             double xmin, double xmax,
             double ymin, double ymax,
             double zmin, double zmax,
             const double *data)
{
    const std::string &fmt = get_output_format();

    char prefix[64];
    if (tag != NULL && tag[0] != '\0')
        snprintf(prefix, sizeof prefix, "%s_", tag);
    else
        prefix[0] = '\0';

    /* 仅在未识别的取值时也保持历史行为(输出 C-bin)
       unrecognized values keep the historical behavior (C-bin output) */
    int want_bin = (fmt != "vtk-format") && (fmt != "hdf5-format");
    int want_vtk = (fmt == "vtk-format") || (fmt == "all-format");
    int want_h5 = (fmt == "hdf5-format") || (fmt == "all-format");

    if (want_bin)
    {
        char filename[512];
        snprintf(filename, sizeof filename, "%s/%s%s_%s_%05d.bin",
                 out_dir, prefix, groupname, varname, ncount);

        /* 与原 Parallel::writefile 逐字节一致:time、nx/ny/nz、坐标范围、数据
           byte-identical to the original Parallel::writefile */
        FILE *fp = fopen(filename, "wb");
        if (fp == NULL)
        {
            fprintf(stderr, "dump_3d: can't open %s for output.\n", filename);
            return;
        }
        fwrite(&time, sizeof(double), 1, fp);
        fwrite(&nx, sizeof(int), 1, fp);
        fwrite(&ny, sizeof(int), 1, fp);
        fwrite(&nz, sizeof(int), 1, fp);
        fwrite(&xmin, sizeof(double), 1, fp);
        fwrite(&xmax, sizeof(double), 1, fp);
        fwrite(&ymin, sizeof(double), 1, fp);
        fwrite(&ymax, sizeof(double), 1, fp);
        fwrite(&zmin, sizeof(double), 1, fp);
        fwrite(&zmax, sizeof(double), 1, fp);
        fwrite(data, sizeof(double), (size_t)nx * ny * nz, fp);
        fclose(fp);
    }

    if (want_vtk)
    {
        char filename[512];
        snprintf(filename, sizeof filename, "%s/%s%s_%05d.vtk",
                 out_dir, prefix, groupname, ncount);
        write_vtk_rectilinear(filename, varname, nx, ny, nz,
                              xmin, xmax, ymin, ymax, zmin, zmax, time, data);
    }

    if (want_h5)
    {
        char filename[512];
        snprintf(filename, sizeof filename, "%s/%sdump_%05d.h5",
                 out_dir, prefix, ncount);
        write_hdf5_dump(filename, groupname, varname, time,
                        nx, ny, nz,
                        xmin, xmax, ymin, ymax, zmin, zmax, data);
    }
}
