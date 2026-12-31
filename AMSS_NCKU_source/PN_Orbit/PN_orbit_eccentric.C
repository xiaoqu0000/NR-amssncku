//----------------------------------------------------------------------------------------------------
// PN_orbit_eccentric.C —— 偏心轨道的后牛顿演化程序（version 17g，测试用）
//
// 功能：输入偏心轨道初值，用与 PN_orbit.C 相同的方程（BCD 2006: 3PN 保守
//       + 1.5PN SO + 2PN SS + 3.5PN 辐射反作用）做完整后牛顿演化。
//
// setid 三种输入方式（按优先级，构造 12 维初态 y = (q, p, S1, S2)）：
//   模式 2  PN::P_plusx / PN::P_plusy   直接输入每孔物理动量（真实模拟约定：
//          BH1 在 +y，P1 = (-|Pt|, -|Pr|, 0)；旋转到 q 沿 +x 的单体坐标，
//          p = P1/eta，径向内落自动带符号），可配任意 Pr —— 用于检验
//          Python 模块或手工给定的偏心初值
//   模式 3  PN::p_t                     直接输入约化切向动量（Pr = 0 转折点）
//   模式 1  PN::eccentricity + 间距      程序自行构造：远/近心点转折点条件在
//          保守 3PN 动力学中数值求解切向动量（牛顿公式仅作迭代初值）
//
// 演化与诊断（偏心下 r 非单调，故不用原版 "wanted r 穿越终止"）：
//   - 演化前可选做保守复验（辐射关闭），测输入初值实现的 (a, e)
//   - 含辐射演化中按 q·p 变号逐轨道检测远/近心点，输出每个轨道的
//     t, r_ap, r_per, a, e —— 直接显示 Peters 圆化：a 与 e 同时衰减
//   - PN::wanted a（默认关闭）：当某轨道 a = (r_ap+r_per)/2 低于目标值时
//     停止（原版 "从远处演化到目标间距" 的偏心推广）
//   - NaN / r < 1.5 判定直落并停止；轨迹按原格式写 PNorbit_ecc.dat
//
// 自包含（自带参数解析与 RK4，不需要 MPI）。编译与用法：
//   g++ -O2 -o PNOrbitEcc PN_orbit_eccentric.C -lm
//   ./PNOrbitEcc [PN_Orbit_ecc.par]
//
// 参考文献：
//   A. Buonanno, Y. Chen, T. Damour, PRD 74, 104005 (2006)  —— 演化方程
//   B. Walther, B. Bruegmann, D. Mueller, PRD 79, 124040 (2009),
//     arXiv:0901.0993 —— 圆轨道动量数值求解（转折点条件的出发点）
//   P. C. Peters, PRD 136, B1224 (1964) —— 辐射反作用下 a、e 衰减律
//----------------------------------------------------------------------------------------------------
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
using namespace std;

#define PI M_PI

//----------------------------------------------------------------------------------------------------
// compute_rhs —— 与 PN_orbit.C 相同；with_rr = 0 时去掉辐射反作用（保守动力学）
// M = 1，eta 为对称质量比，m1 + m2 = 1；p 为约化动量（每孔物理动量 P = eta*p）
//----------------------------------------------------------------------------------------------------
void compute_rhs(const int N, double *dyn, double *dyn_rhs, double eta, double m1, double m2,
                 const int with_rr)
{
      double qx, qy, qz, px, py, pz;
      double s1x, s1y, s1z, s2x, s2y, s2z;
      qx = dyn[0];
      qy = dyn[1];
      qz = dyn[2];
      px = dyn[3];
      py = dyn[4];
      pz = dyn[5];
      s1x = dyn[6];
      s1y = dyn[7];
      s1z = dyn[8];
      s2x = dyn[9];
      s2y = dyn[10];
      s2z = dyn[11];

      double r2 = qx * qx + qy * qy + qz * qz;
      double r  = sqrt(r2);
      double r3 = r2 * r;
      double r4 = r2 * r2;
      double r5 = r4 * r;
      double pp = px * px + py * py + pz * pz;
      double nx = qx / r, ny = qy / r, nz = qz / r;
      double np = px * nx + py * ny + pz * nz;

      // 1) 无自旋 3PN 保守部分
      double coe_p_1pn = 0.5 * (3.0 * eta - 1.0) * pp - (3.0 + eta) / r;
      double coe_n_1pn = -1.0 * eta * np / r;

      double coe_p_2pn = 0.375 * (1 - 5.0 * eta + 5.0 * eta * eta) * pp * pp + 0.5 / r * (5.0 - 20.0 * eta - 3.0 * eta * eta) * pp - 0.5 * eta * eta * np * np / r + (5.0 + 8.0 * eta) / r2;
      double coe_n_2pn = -0.5 / r * eta * eta * np * pp - 1.5 / r * eta * eta * pow(np, 3) + 3.0 * eta * np / r2;

      double coe_p_3pn = 0.0625 * (-5.0 + 35.0 * eta - 70.0 * eta * eta + 35.0 * pow(eta, 3)) * pow(pp, 3) + 0.375 / r * (-7.0 + 42.0 * eta - 53.0 * pow(eta, 2) - 5.0 * pow(eta, 3)) * pow(pp, 2) + 0.25 / r * (2.0 - 3.0 * eta) * eta * eta * np * np * pp + 0.375 / r * (1.0 - eta) * eta * eta * pow(np, 4) + 0.25 / r2 * (-27.0 + 136.0 * eta + 109.0 * eta * eta) * pp + 0.125 / r2 * (17.0 + 30.0 * eta) * eta * np * np + 2.0 / r3 * (-3.125 + (0.015625 * PI * PI - 335.0 / 48.0) * eta - 2.875 * pow(eta, 2));
      double coe_n_3pn = 0.125 / r * (2.0 - 3.0 * eta) * eta * eta * pp * pp * np + 0.75 / r * (1.0 - eta) * eta * eta * pow(np, 3) * pp - 1.875 / r * pow(eta, 3) * pow(np, 5) + 0.125 / r2 * (17.0 + 30.0 * eta) * eta * np * pp + 1.0 / (3.0 * r2) * (5.0 + 43.0 * eta) * eta * pow(np, 3) + 2.0 * eta / r3 * (-5.3125 - 0.046875 * PI * PI - 1.75 * eta) * np;

      double coe_p = 1.0 + coe_p_1pn + coe_p_2pn + coe_p_3pn;
      double coe_n = 0.0 + coe_n_1pn + coe_n_2pn + coe_n_3pn;

      double rqx = coe_p * px + coe_n * nx;
      double rqy = coe_p * py + coe_n * ny;
      double rqz = coe_p * pz + coe_n * nz;

      double q_crs_px = qy * pz - qz * py;
      double q_crs_py = qz * px - qx * pz;
      double q_crs_pz = qx * py - qy * px;

      double bx = q_crs_py * qz - q_crs_pz * qy;
      double by = q_crs_pz * qx - q_crs_px * qz;
      double bz = q_crs_px * qy - q_crs_py * qx;

      bx = bx / r3;
      by = by / r3;
      bz = bz / r3;

      double coe_nn_1pn = 0.5 / r2 * ((3 + eta) * pp + eta * np * np) - 1.0 / r3;
      double coe_bb_1pn = -1.0 / r * eta * np;

      double coe_nn_2pn = -0.125 / r2 * ((5.0 - 20.0 * eta - 3.0 * eta * eta) * pp * pp - 2.0 * eta * eta * np * np * pp - 3.0 * eta * eta * pow(np, 4)) - 1.0 / r3 * ((5.0 + 8.0 * eta) * pp + 3.0 * eta * np * np) + 0.75 / r4 * (1.0 + 3.0 * eta);
      double coe_bb_2pn = -0.5 / r * (eta * eta * np * pp + 3.0 * eta * eta * pow(np, 3)) + 3.0 / r2 * eta * np;

      double coe_nn_3pn = 0.0625 * ((-7.0 + 42.0 * eta - 53.0 * pow(eta, 2) - 5.0 * pow(eta, 3)) * pow(pp, 3) + (2.0 - 3.0 * eta) * eta * eta * np * np * pp * pp + 3.0 * (1.0 - eta) * eta * eta * pow(np, 4) * pp - 5.0 * pow(eta, 3) * pow(np, 6)) * (-1.0 / r2) + (0.0625 * (-27.0 + 136.0 * eta + 109.0 * eta * eta) * pp * pp + 0.0625 * (17.0 + 30.0 * eta) * eta * np * np * pp + 1.0 / 12.0 * (5.0 + 43.0 * eta) * eta * pow(np, 4)) * (-2.0 / r3) + ((-3.125 + (0.015625 * PI * PI - 335.0 / 48.0) * eta - 2.875 * eta * eta) * pp + (-5.3125 - 0.046875 * PI * PI - 1.75 * eta) * eta * np * np) * (-3.0 / r4) + (0.125 + (109.0 / 12.0 - 0.65625 * PI * PI) * eta) * (-4.0 / r5);
      double coe_bb_3pn = 0.0625 / r * ((2.0 - 3.0 * eta) * eta * eta * pp * pp * 2.0 * np + 12.0 * (1.0 - eta) * eta * eta * pow(np, 3) * pp - 30.0 * pow(eta, 3) * pow(np, 5)) + 1.0 / r2 * (0.125 * (17.0 + 30.0 * eta) * eta * np * pp + 1.0 / 3.0 * (5.0 + 43.0 * eta) * eta * pow(np, 3)) + 2.0 / r3 * (-5.3125 - 0.046875 * PI * PI - 1.75 * eta) * eta * np;

      double coe_nn = 1.0 / r2 + coe_nn_1pn + coe_nn_2pn + coe_nn_3pn;
      double coe_bb = 0.0 + coe_bb_1pn + coe_bb_2pn + coe_bb_3pn;

      double rpx = coe_nn * nx + coe_bb * bx;
      double rpy = coe_nn * ny + coe_bb * by;
      double rpz = coe_nn * nz + coe_bb * bz;

      // 2) 自旋部分（H_SO + H_SS，单次计入）
      double lx = q_crs_px, ly = q_crs_py, lz = q_crs_pz;

      double ce1 = 1.0 + 0.75 * m2 / m1;
      double ce2 = 1.0 + 0.75 * m1 / m2;
      double sfx = ce1 * s1x + ce2 * s2x;
      double sfy = ce1 * s1y + ce2 * s2y;
      double sfz = ce1 * s1z + ce2 * s2z;

      double s1n = s1x * nx + s1y * ny + s1z * nz;
      double s2n = s2x * nx + s2y * ny + s2z * nz;
      double s1s2 = s1x * s2x + s1y * s2y + s1z * s2z;
      double s1sq = s1x * s1x + s1y * s1y + s1z * s1z;
      double s2sq = s2x * s2x + s2y * s2y + s2z * s2z;
      double sfL  = sfx * lx + sfy * ly + sfz * lz;

      double cx1 = qy * sfz - qz * sfy;
      double cy1 = qz * sfx - qx * sfz;
      double cz1 = qx * sfy - qy * sfx;
      rqx += 2.0 / r3 * (-cx1);
      rqy += 2.0 / r3 * (-cy1);
      rqz += 2.0 / r3 * (-cz1);

      double ux = py * sfz - pz * sfy;
      double uy = pz * sfx - px * sfz;
      double uz = px * sfy - py * sfx;
      rpx += 2.0 * (ux / r3 - 3.0 * sfL * qx / r5);
      rpy += 2.0 * (uy / r3 - 3.0 * sfL * qy / r5);
      rpz += 2.0 * (uz / r3 - 3.0 * sfL * qz / r5);

      double w2 = 3.0 * s1n * s2n - s1s2;
      rpx += (-3.0 * w2 * qx / r5 + 3.0 * (s2n * s1x + s1n * s2x - 2.0 * nx * s1n * s2n) / r4) / eta;
      rpy += (-3.0 * w2 * qy / r5 + 3.0 * (s2n * s1y + s1n * s2y - 2.0 * ny * s1n * s2n) / r4) / eta;
      rpz += (-3.0 * w2 * qz / r5 + 3.0 * (s2n * s1z + s1n * s2z - 2.0 * nz * s1n * s2n) / r4) / eta;

      double w3 = 3.0 * s1n * s1n - s1sq;
      rpx += m2 / m1 / eta * (-1.5 * w3 * qx / r5 + 3.0 * s1n * (s1x - nx * s1n) / r4);
      rpy += m2 / m1 / eta * (-1.5 * w3 * qy / r5 + 3.0 * s1n * (s1y - ny * s1n) / r4);
      rpz += m2 / m1 / eta * (-1.5 * w3 * qz / r5 + 3.0 * s1n * (s1z - nz * s1n) / r4);

      double w4 = 3.0 * s2n * s2n - s2sq;
      rpx += m1 / m2 / eta * (-1.5 * w4 * qx / r5 + 3.0 * s2n * (s2x - nx * s2n) / r4);
      rpy += m1 / m2 / eta * (-1.5 * w4 * qy / r5 + 3.0 * s2n * (s2y - ny * s2n) / r4);
      rpz += m1 / m2 / eta * (-1.5 * w4 * qz / r5 + 3.0 * s2n * (s2z - nz * s2n) / r4);

      double o1x = 2.0 * eta * ce1 * lx / r3 + (3.0 * nx * s2n - s2x) / r3 + m2 / m1 * (3.0 * nx * s1n - s1x) / r3;
      double o1y = 2.0 * eta * ce1 * ly / r3 + (3.0 * ny * s2n - s2y) / r3 + m2 / m1 * (3.0 * ny * s1n - s1y) / r3;
      double o1z = 2.0 * eta * ce1 * lz / r3 + (3.0 * nz * s2n - s2z) / r3 + m2 / m1 * (3.0 * nz * s1n - s1z) / r3;
      double rs1x = o1y * s1z - o1z * s1y;
      double rs1y = o1z * s1x - o1x * s1z;
      double rs1z = o1x * s1y - o1y * s1x;

      double o2x = 2.0 * eta * ce2 * lx / r3 + (3.0 * nx * s1n - s1x) / r3 + m1 / m2 * (3.0 * nx * s2n - s2x) / r3;
      double o2y = 2.0 * eta * ce2 * ly / r3 + (3.0 * ny * s1n - s1y) / r3 + m1 / m2 * (3.0 * ny * s2n - s2y) / r3;
      double o2z = 2.0 * eta * ce2 * lz / r3 + (3.0 * nz * s1n - s1z) / r3 + m1 / m2 * (3.0 * nz * s2n - s2z) / r3;
      double rs2x = o2y * s2z - o2z * s2y;
      double rs2y = o2z * s2x - o2x * s2z;
      double rs2z = o2x * s2y - o2y * s2x;

      // 3) 辐射反作用（with_rr = 0 时跳过）
      double rpx_rhs, rpy_rhs, rpz_rhs;
      if (with_rr)
      {
            double vx, vy, vz, ome, vome;
            vx = rqy * qz - rqz * qy;
            vy = rqz * qx - rqx * qz;
            vz = rqx * qy - rqy * qx;
            ome = sqrt(vx * vx + vy * vy + vz * vz) / r2;
            double lq = sqrt(lx * lx + ly * ly + lz * lz);
            double L = eta * lq;

            vome = pow(ome, 1.0 / 3);

            double dedt;
            double f2, f3, f4, f5, f6, fl6, f7;
            const double gammae = 0.5772156649;
            f2 = -1247 / 336.0 - 35 / 12.0 * eta;
            f3 = 4 * PI;
            f4 = -44711 / 9072.0 + 9271 / 504.0 * eta + 65 / 18.0 * eta * eta;
            f5 = -(8191 / 672.0 + 583 / 24.0 * eta) * PI;
            f6 = 6643739519 / 69854400.0 + 16 / 3.0 * PI * PI - 1712 / 105.0 * gammae + (-134543 / 7776.0 + 41 / 48.0 * PI * PI) * eta - 94403 / 3024.0 * eta * eta - 775 / 324.0 * eta * eta * eta;
            fl6 = -1712 / 105.0;
            f7 = (-16285 / 504.0 + 214745 / 1728.0 * eta + 193385 / 3024.0 * eta * eta) * PI;

            double lhx = lx / lq, lhy = ly / lq, lhz = lz / lq;
            double ls1 = lhx * s1x + lhy * s1y + lhz * s1z;
            double ls2 = lhx * s2x + lhy * s2y + lhz * s2z;

            f3 += -(11.0 / 4.0 + 5.0 / 4.0 * m2 / m1) * ls1 - (11.0 / 4.0 + 5.0 / 4.0 * m1 / m2) * ls2;
            f4 += eta / (48.0 * m1 * m1 * m2 * m2) * (289.0 * ls1 * ls2 - 103.0 * s1s2)
                + (3.0 * ls1 * ls1 - s1sq) / (m1 * m1)
                + (3.0 * ls2 * ls2 - s2sq) / (m2 * m2);

            dedt = -32 / 5.0 * eta * eta * pow(vome, 10) * (1 + f2 * vome * vome + f3 * pow(vome, 3) + f4 * pow(vome, 4) + f5 * pow(vome, 5) + f6 * pow(vome, 6) + fl6 * pow(vome, 6) * log(4 * vome) + f7 * pow(vome, 7));

            double ome_B;
            ome_B = dedt / ome / L;

            double ps1 = px * s1x + py * s1y + pz * s1z;
            double ps2 = px * s2x + py * s2y + pz * s2z;
            double lq2 = lq * lq;
            double csp1 = (8.0 / 15.0) * eta * pow(vome, 8) / (lq2 * r) * (61.0 + 48.0 * m2 / m1) * ps1;
            double csp2 = (8.0 / 15.0) * eta * pow(vome, 8) / (lq2 * r) * (61.0 + 48.0 * m1 / m2) * ps2;

            rpx_rhs = -rpx + ome_B * px + (csp1 + csp2) * lx;
            rpy_rhs = -rpy + ome_B * py + (csp1 + csp2) * ly;
            rpz_rhs = -rpz + ome_B * pz + (csp1 + csp2) * lz;
      }
      else
      {
            rpx_rhs = -rpx;
            rpy_rhs = -rpy;
            rpz_rhs = -rpz;
      }

      dyn_rhs[0] = rqx;
      dyn_rhs[1] = rqy;
      dyn_rhs[2] = rqz;
      dyn_rhs[3] = rpx_rhs;
      dyn_rhs[4] = rpy_rhs;
      dyn_rhs[5] = rpz_rhs;
      dyn_rhs[6] = rs1x;
      dyn_rhs[7] = rs1y;
      dyn_rhs[8] = rs1z;
      dyn_rhs[9] = rs2x;
      dyn_rhs[10] = rs2y;
      dyn_rhs[11] = rs2z;
}
//----------------------------------------------------------------------------------------------------

//----------------------------------------------------------------------------------------------------
// 经典 RK4 单步
//----------------------------------------------------------------------------------------------------
void rk4_step(const int N, double dt, double *dyn, double eta, double m1, double m2, const int with_rr)
{
      static double k1[12], k2[12], k3[12], k4[12], tmp[12];
      compute_rhs(N, dyn, tmp, eta, m1, m2, with_rr);
      for (int i = 0; i < N; i++) k1[i] = tmp[i];
      for (int i = 0; i < N; i++) tmp[i] = dyn[i] + 0.5 * dt * k1[i];
      compute_rhs(N, tmp, k2, eta, m1, m2, with_rr);
      for (int i = 0; i < N; i++) tmp[i] = dyn[i] + 0.5 * dt * k2[i];
      compute_rhs(N, tmp, k3, eta, m1, m2, with_rr);
      for (int i = 0; i < N; i++) tmp[i] = dyn[i] + dt * k3[i];
      compute_rhs(N, tmp, k4, eta, m1, m2, with_rr);
      for (int i = 0; i < N; i++) dyn[i] = dyn[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
}
//----------------------------------------------------------------------------------------------------

//----------------------------------------------------------------------------------------------------
// 参数解析：查找 "PN::key = value"，找到返回 1
//----------------------------------------------------------------------------------------------------
int par_lookup(const char *fname, const char *key, double &val)
{
      const int LEN = 512;
      char pline[LEN];
      string str, skey, sval;
      ifstream inf(fname, ifstream::in);
      if (!inf.good())
            return 0;
      while (inf.good())
      {
            inf.getline(pline, LEN);
            str = pline;
            string::size_type p1 = str.find("PN::");
            string::size_type p2 = str.find("=");
            if (p1 == string::npos || p2 == string::npos || p2 < p1)
                  continue;
            skey = str.substr(p1 + 4, p2 - p1 - 4);
            sval = str.substr(p2 + 1);
            string::size_type a = skey.find_first_not_of(" \t");
            string::size_type b = skey.find_last_not_of(" \t");
            if (a == string::npos) continue;
            skey = skey.substr(a, b - a + 1);
            a = sval.find_first_not_of(" \t");
            b = sval.find_last_not_of(" \t");
            if (a == string::npos) continue;
            sval = sval.substr(a, b - a + 1);
            if (skey == key)
            {
                  val = atof(sval.c_str());
                  inf.close();
                  return 1;
            }
      }
      inf.close();
      return 0;
}
//----------------------------------------------------------------------------------------------------

//----------------------------------------------------------------------------------------------------
// 保守动力学下从转折点出发演化 1.3 个牛顿周期，返回另一侧转折点半径
// find_min = 1 取最小半径（初始点为远心点），0 取最大半径
// 分支由目标转折点内外侧决定，不能按 p_t 与圆动量大小比较（PN 圆动量
// 明显高于牛顿值，按牛顿值分支会产生残差跳变）
//----------------------------------------------------------------------------------------------------
double other_turning_radius(double m1, double m2, double *chi1, double *chi2,
                            double r_turn, double p_t, int find_min)
{
      const int N = 12;
      double eta = m1 * m2;
      double dyn[12];
      dyn[0] = r_turn; dyn[1] = 0.0; dyn[2] = 0.0;
      dyn[3] = 0.0;    dyn[4] = p_t; dyn[5] = 0.0;
      for (int i = 0; i < 3; i++)
      {
            dyn[6 + i] = chi1[i] * m1 * m1;
            dyn[9 + i] = chi2[i] * m2 * m2;
      }

      double T_newton = 2.0 * PI * pow(r_turn, 1.5);
      double dt = T_newton / 4000.0;
      int nsteps = int(1.3 * T_newton / dt + 0.5);

      double r_other = r_turn;
      for (int n = 0; n < nsteps; n++)
      {
            rk4_step(N, dt, dyn, eta, m1, m2, 0);
            double r = sqrt(dyn[0] * dyn[0] + dyn[1] * dyn[1] + dyn[2] * dyn[2]);
            if (!isfinite(r))
                  return 0.0;
            if (find_min) { if (r < r_other) r_other = r; }
            else          { if (r > r_other) r_other = r; }
      }
      return r_other;
}
//----------------------------------------------------------------------------------------------------

//----------------------------------------------------------------------------------------------------
// setid —— 偏心初值的构造（本程序核心）
// 返回所用约化切向动量 p_t（模式 2/3 为输入值；模式 1 为求解值），dyn0 为 12 维初态
// 模式 2: P_plusx/P_plusy 给定每孔物理动量（BH1 在 +y 的真实模拟约定，
//         P1 = (-|Pt|, -|Pr|, 0)），旋转到 q 沿 +x：p = (P_plusy, -P_plusx)/eta
// 模式 3: p_t_in >= 0 直接注入（转折点 Pr = 0）
// 模式 1: 按偏心转折点条件求解（牛顿公式作初值，Illinois 求根）
//----------------------------------------------------------------------------------------------------
double setid(double *dyn0, double nu, double m1, double m2,
             double e0, double r_turn, double *chi1, double *chi2,
             const char *phase, double p_t_in, double P_plusx, double P_plusy,
             int &iterations, int &mode)
{
      double p_t;
      iterations = 0;

      double a = 0.0, r_target = 0.0;
      int is_ap = (strcmp(phase, "apastron") == 0);
      if (is_ap) { a = r_turn / (1.0 + e0); r_target = a * (1.0 - e0); }
      else       { a = r_turn / (1.0 - e0); r_target = a * (1.0 + e0); }

      if (P_plusx != 12345.6789)
      {
            // 模式 2：直接输入每孔物理动量（P_plusy < 0 为内落，> 0 为外飞）
            // 真实模拟约定 BH1 在 +y、P1 = (-|Pt|, -|Pr|, 0)；旋转到 q 沿 +x 后
            // p = (P_plusy, -P_plusx) / eta，符号自动正确
            mode = 2;
            p_t = fabs(P_plusx) / nu;
            double p_r = P_plusy / nu;
            dyn0[0] = r_turn; dyn0[1] = 0.0; dyn0[2] = 0.0;
            dyn0[3] = p_r;    dyn0[4] = p_t; dyn0[5] = 0.0;
      }
      else if (p_t_in >= 0.0)
      {
            // 模式 3：注入约化切向动量，Pr = 0
            mode = 3;
            p_t = p_t_in;
            dyn0[0] = r_turn; dyn0[1] = 0.0; dyn0[2] = 0.0;
            dyn0[3] = 0.0;    dyn0[4] = p_t; dyn0[5] = 0.0;
      }
      else
      {
            // 模式 1：转折点条件求解
            mode = 1;
            double p_newton = is_ap ? sqrt((1.0 - e0) / r_turn) : sqrt((1.0 + e0) / r_turn);
            double p_circ = sqrt(1.0 / r_turn);
            int find_min = (r_target < r_turn);

            double p_lo = 0.5 * p_newton;
            double p_hi = 1.5 * max(p_circ, p_newton);
            double f_lo = other_turning_radius(m1, m2, chi1, chi2, r_turn, p_lo, find_min) - r_target;
            int n_expand = 0;
            while (f_lo > 0.0 && n_expand < 60) { p_lo *= 0.5; f_lo = other_turning_radius(m1, m2, chi1, chi2, r_turn, p_lo, find_min) - r_target; n_expand++; }
            double f_hi = other_turning_radius(m1, m2, chi1, chi2, r_turn, p_hi, find_min) - r_target;
            n_expand = 0;
            while (f_hi < 0.0 && n_expand < 60) { p_hi *= 1.5; f_hi = other_turning_radius(m1, m2, chi1, chi2, r_turn, p_hi, find_min) - r_target; n_expand++; }
            if (f_lo > 0.0 || f_hi < 0.0)
            {
                  cout << "ERROR: cannot bracket the eccentric tangential momentum" << endl;
                  exit(1);
            }

            double tol_p = 1.0e-13 * p_circ;
            double tol_r = 1.0e-11 * r_target;
            int side = 0;
            while ((p_hi - p_lo) > tol_p && iterations < 100)
            {
                  double p_mid = p_lo + (p_hi - p_lo) * (-f_lo) / (f_hi - f_lo);
                  double f_mid = other_turning_radius(m1, m2, chi1, chi2, r_turn, p_mid, find_min) - r_target;
                  iterations++;
                  if (fabs(f_mid) < tol_r) { p_lo = p_hi = p_mid; break; }
                  if (f_lo * f_mid <= 0.0)
                  {
                        p_hi = p_mid; f_hi = f_mid;
                        if (side == 1) f_lo *= 0.5;
                        side = 1;
                  }
                  else
                  {
                        p_lo = p_mid; f_lo = f_mid;
                        if (side == -1) f_hi *= 0.5;
                        side = -1;
                  }
            }
            p_t = 0.5 * (p_lo + p_hi);
            dyn0[0] = r_turn; dyn0[1] = 0.0; dyn0[2] = 0.0;
            dyn0[3] = 0.0;    dyn0[4] = p_t; dyn0[5] = 0.0;
      }

      for (int i = 0; i < 3; i++)
      {
            dyn0[6 + i] = chi1[i] * m1 * m1;
            dyn0[9 + i] = chi2[i] * m2 * m2;
      }
      (void)a;
      return p_t;
}
//----------------------------------------------------------------------------------------------------

//----------------------------------------------------------------------------------------------------
void trdecompose(double x, double y, double z, double px, double py, double pz, double &pr, double &pt)
{
      double r = sqrt(x * x + y * y + z * z);
      double vx = y * pz - z * py;
      double vy = z * px - x * pz;
      double vz = x * py - y * px;
      pt = sqrt(vx * vx + vy * vy + vz * vz) / r;
      pr = (px * x + py * y + pz * z) / r;
}
//----------------------------------------------------------------------------------------------------

//----------------------------------------------------------------------------------------------------
int main(int argc, char *argv[])
{
      const char *parfile = "PN_Orbit_ecc.par";
      if (argc > 1) parfile = argv[1];

      double nu = 0.24, m1 = -1.0, e0 = 0.1, r0 = 10.0;
      double chi1[3] = {0.0, 0.0, 0.0}, chi2[3] = {0.0, 0.0, 0.0};
      double p_t_in = -1.0, nperiods = 2.5, dT = -1.0, dumptime = 5.0;
      double P_plusx = 12345.6789, P_plusy = 0.0;
      double totaltime = 1000000.0, wanted_a = -1.0;
      double check = 1.0;
      char phase[32];
      strcpy(phase, "apastron");

      // 把 par_lookup 的文件名参数化：临时切换工作约定——直接在 parfile 上查
      //（setid 内部对模式判断需要知道 P_plusx 是否给出，这里统一在 main 解析）
      {
            double ph;
            struct { const char *key; double *val; } keys[] = {
                  {"symmetric mass ratio", &nu}, {"mp", &m1}, {"eccentricity", &e0},
                  {"initial coordinate separation", &r0},
                  {"S_plusx", &chi1[0]}, {"S_plusy", &chi1[1]}, {"S_plusz", &chi1[2]},
                  {"S_minusx", &chi2[0]}, {"S_minusy", &chi2[1]}, {"S_minusz", &chi2[2]},
                  {"p_t", &p_t_in}, {"nperiods", &nperiods}, {"dT", &dT}, {"dumptime", &dumptime},
                  {"P_plusx", &P_plusx}, {"P_plusy", &P_plusy},
                  {"totaltime", &totaltime}, {"wanted a", &wanted_a}, {"check", &check},
                  {"phase", &ph} };
            int has_phase = 0;
            for (unsigned k = 0; k < sizeof(keys) / sizeof(keys[0]); k++)
            {
                  if (par_lookup(parfile, keys[k].key, *keys[k].val))
                        if (k == 19) has_phase = 1;
            }
            if (has_phase)
                  strcpy(phase, (ph < 0.5) ? "apastron" : "periastron");
      }

      // setid 需要知道 P_plus 是否给出：用哨兵值判断
      int has_P = (P_plusx != 12345.6789);

      if (m1 <= 0.0 || m1 >= 1.0)
      {
            m1 = (1.0 + sqrt(1.0 - 4.0 * nu)) / 2.0;
            cout << "mass1 not given or invalid, use heavier one m1 = " << m1 << endl;
      }
      double m2 = 1.0 - m1;

      cout << "M = 1; nu = " << nu << "; m1 = " << m1 << "; m2 = " << m2 << endl;

      const int N = 12;
      double dyn0[12];
      int iterations = 0, mode = 0;
      double p_t = setid(dyn0, nu, m1, m2, e0, r0, chi1, chi2, phase,
                         p_t_in, has_P ? P_plusx : 12345.6789, P_plusy, iterations, mode);

      if (mode == 2)
            cout << "setid mode 2: input per-hole momenta P_plus = (" << P_plusx << ", " << P_plusy << ") ; reduced p_t = " << setprecision(16) << p_t << endl;
      else if (mode == 3)
            cout << "setid mode 3: injected p_t = " << setprecision(16) << p_t << endl;
      else
            cout << "setid mode 1: p_t solved (Illinois, " << iterations << " iterations) = " << setprecision(16) << p_t << endl;
      cout << "initial data: x y z px py pz S1x S1y S1z S2x S2y S2z" << endl;
      for (int i = 0; i < N; i++)
            cout << " " << dyn0[i] << endl;
      cout << "per-hole momenta: Pt = nu*p_t = " << nu * p_t << endl;

      double L0 = dyn0[0] * dyn0[4] - dyn0[1] * dyn0[3];

      // ---- 保守复验：测输入初值实现的 (a, e)（辐射关闭，定义干净）----
      if (check > 0.5)
      {
            double *dyn = new double[N];
            for (int i = 0; i < N; i++) dyn[i] = dyn0[i];
            double T_chk = 2.0 * PI * pow(r0, 1.5);
            double dt_chk = (dT > 0.0) ? dT : T_chk / 4000.0;
            int n_chk = int(nperiods * T_chk / dt_chk + 0.5);
            double r_min = r0, r_max = r0, L_drift = 0.0;
            for (int n = 1; n <= n_chk; n++)
            {
                  rk4_step(N, dt_chk, dyn, nu, m1, m2, 0);
                  double r = sqrt(dyn[0] * dyn[0] + dyn[1] * dyn[1] + dyn[2] * dyn[2]);
                  if (r < r_min) r_min = r;
                  if (r > r_max) r_max = r;
                  double L = dyn[0] * dyn[4] - dyn[1] * dyn[3];
                  if (fabs(L - L0) / fabs(L0) > L_drift) L_drift = fabs(L - L0) / fabs(L0);
                  if (!isfinite(dyn[0])) break;
            }
            cout << endl;
            cout << "==== conservative check (radiation OFF) over " << nperiods << " periods ====" << endl;
            cout << "r_max = " << setprecision(10) << r_max << " ; r_min = " << r_min << endl;
            cout << "realized a = " << 0.5 * (r_max + r_min) << " ; realized e = "
                 << (r_max - r_min) / (r_max + r_min) << endl;
            cout << "L drift (conservative) = " << L_drift << endl;
            delete[] dyn;
      }

      // ---- 含辐射的演化：逐轨道检测远/近心点，输出 a(t), e(t) ----
      if (dT <= 0.0) dT = 2.0 * PI * pow(r0, 1.5) / 4000.0;
      int nsteps = int(totaltime / dT + 0.5);
      int dump_every = int(dumptime / dT);
      if (dump_every < 1) dump_every = 1;

      double *dyn = new double[N];
      for (int i = 0; i < N; i++) dyn[i] = dyn0[i];

      ofstream outfile("PNorbit_ecc.dat");
      outfile.setf(ios::scientific, ios::floatfield);
      outfile.precision(16);
      outfile << "# time  x y z px py pz S1x S1y S1z S2x S2y S2z r" << endl;

      {
            double pt0, pr0;
            trdecompose(dyn[0], dyn[1], dyn[2], dyn[3], dyn[4], dyn[5], pr0, pt0);
            outfile << 0.0;
            for (int i = 0; i < N; i++) outfile << " " << dyn[i];
            outfile << " " << sqrt(dyn[0] * dyn[0] + dyn[1] * dyn[1] + dyn[2] * dyn[2]);
            outfile << " " << nu * pr0 << " " << nu * pt0 << endl;
      }

      cout << endl;
      cout << "==== PN evolution (radiation ON): orbit-by-orbit diagnostics ====" << endl;
      cout << "orbit      t        r_ap        r_per         a           e" << endl;

      int prev_sign = 0;          // q·p 的符号（0 表示初始/转折）
      double seg_min = r0, seg_max = r0;   // 当前径向段的极值
      double last_ap = -1.0;      // 最近一次远心点半径
      double last_per = -1.0;     // 最近一次近心点半径
      int orbit_count = 0;
      int reached_wanted = 0, plunged = 0;
      double t_end = 0.0;

      for (int ncount = 1; ncount <= nsteps; ncount++)
      {
            rk4_step(N, dT, dyn, nu, m1, m2, 1);
            double t = ncount * dT;
            double r = sqrt(dyn[0] * dyn[0] + dyn[1] * dyn[1] + dyn[2] * dyn[2]);
            double qp = dyn[0] * dyn[3] + dyn[1] * dyn[4] + dyn[2] * dyn[5];

            if (!isfinite(dyn[0]) || r < 1.5)
            {
                  cout << "plunge/NaN detected at t = " << t << " , r = " << r << endl;
                  plunged = 1;
                  t_end = t;
                  break;
            }

            if (r < seg_min) seg_min = r;
            if (r > seg_max) seg_max = r;

            int sign = (qp >= 0.0) ? 1 : -1;
            if (prev_sign == 0) prev_sign = sign;

            // q·p 由负变正：近心点 | 由正变负：远心点
            if (prev_sign < 0 && sign > 0)
            {
                  double r_per = seg_min;
                  last_per = r_per;
                  if (last_ap > 0.0)
                  {
                        orbit_count++;
                        double a_orb = 0.5 * (last_ap + r_per);
                        double e_orb = (last_ap - r_per) / (last_ap + r_per);
                        cout << setw(5) << orbit_count << "  " << setprecision(8)
                             << t << "  " << last_ap << "  " << r_per << "  "
                             << a_orb << "  " << e_orb << endl;
                        // 目标半长轴判定放在近心点事件：与同周期远心点配对（e 可靠），
                        // 且近心点是转折点（Pr = 0），由 (r_per, p_t) 构造终态初值
                        if (wanted_a > 0.0 && a_orb < wanted_a)
                        {
                              double lx = dyn[1] * dyn[5] - dyn[2] * dyn[4];
                              double ly = dyn[2] * dyn[3] - dyn[0] * dyn[5];
                              double lz = dyn[0] * dyn[4] - dyn[1] * dyn[3];
                              double p_t_final = sqrt(lx * lx + ly * ly + lz * lz) / r_per;
                              reached_wanted = 1;
                              t_end = t;
                              cout << "FINAL_PERIASTRON: r_per = " << setprecision(16) << r_per
                                   << " ; p_t = " << p_t_final
                                   << " ; a = " << a_orb
                                   << " ; e = " << e_orb
                                   << " ; t = " << t << endl;
                              ofstream fout("PNorbitEcc_final.output");
                              fout << setprecision(16);
                              fout << "# PNOrbitEcc final turning point (first orbit with a < wanted a)" << endl;
                              fout << "phase = periastron" << endl;
                              fout << "r_per = " << r_per << endl;
                              fout << "p_t = " << p_t_final << endl;
                              fout << "a = " << a_orb << endl;
                              fout << "e = " << e_orb << endl;
                              fout << "t = " << t << endl;
                              fout.close();
                              break;
                        }
                  }
                  seg_min = r; seg_max = r;
                  last_ap = -1.0;
            }
            else if (prev_sign > 0 && sign < 0)
            {
                  // 远心点事件（后备判定）：若当前远心点与前一近心点的半周期
                  // 配对已低于目标 a，在此远心点停止（近心点判定若先触发则用近心点；
                  // 直落过渡区最后一个近心点可能不出现，故需要此后备）
                  double r_ap_now = seg_max;
                  if (last_per > 0.0 && wanted_a > 0.0)
                  {
                        double a_orb = 0.5 * (r_ap_now + last_per);
                        double e_orb = (r_ap_now - last_per) / (r_ap_now + last_per);
                        if (a_orb < wanted_a)
                        {
                              double lx = dyn[1] * dyn[5] - dyn[2] * dyn[4];
                              double ly = dyn[2] * dyn[3] - dyn[0] * dyn[5];
                              double lz = dyn[0] * dyn[4] - dyn[1] * dyn[3];
                              double p_t_final = sqrt(lx * lx + ly * ly + lz * lz) / r_ap_now;
                              reached_wanted = 1;
                              t_end = t;
                              cout << "FINAL_APASTRON: r_ap = " << setprecision(16) << r_ap_now
                                   << " ; p_t = " << p_t_final
                                   << " ; a = " << a_orb
                                   << " ; e = " << e_orb
                                   << " ; t = " << t << endl;
                              ofstream fout("PNorbitEcc_final.output");
                              fout << setprecision(16);
                              fout << "# PNOrbitEcc final turning point (orbit-averaged a < wanted a)" << endl;
                              fout << "phase = apastron" << endl;
                              fout << "r_ap = " << r_ap_now << endl;
                              fout << "p_t = " << p_t_final << endl;
                              fout << "a = " << a_orb << endl;
                              fout << "e = " << e_orb << endl;
                              fout << "t = " << t << endl;
                              fout.close();
                              break;
                        }
                  }
                  last_ap = r_ap_now;
                  seg_min = r; seg_max = r;
            }
            prev_sign = sign;

            if (ncount / dump_every * dump_every == ncount)
            {
                  double pt, pr;
                  trdecompose(dyn[0], dyn[1], dyn[2], dyn[3], dyn[4], dyn[5], pr, pt);
                  outfile << t;
                  for (int i = 0; i < N; i++) outfile << " " << dyn[i];
                  outfile << " " << r << " " << nu * pr << " " << nu * pt << endl;
            }
      }
      outfile.close();

      double L_end = dyn[0] * dyn[4] - dyn[1] * dyn[3];
      double r_end = sqrt(dyn[0] * dyn[0] + dyn[1] * dyn[1] + dyn[2] * dyn[2]);

      cout << endl;
      cout << "==== summary ====" << endl;
      cout << "orbits completed = " << orbit_count << endl;
      if (reached_wanted) cout << "stopped: orbit-averaged a < wanted a = " << wanted_a << " at t = " << t_end << endl;
      if (plunged)        cout << "stopped: plunge at t = " << t_end << endl;
      cout << "final r = " << r_end << " ; L loss = " << fabs(L_end - L0) / fabs(L0) << endl;
      cout << "trajectory in PNorbit_ecc.dat" << endl;

      delete[] dyn;
      return 0;
}
//----------------------------------------------------------------------------------------------------
