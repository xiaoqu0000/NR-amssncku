# Olliptic 输入说明

Olliptic 支持两种给参数的方式：

1. **纯文本参数文件（推荐）**：`pars/` 下的 `.par` 文件，每行一个 `选项 值`，
   `#` 后为注释。运行：`./Olliptic -i 文件名.par`（或 `--input-file`）。
   命令行上追加的参数会覆盖文件里的同名值，
   例如 `./Olliptic -i SingleBH.par -s 1e-6 -o SingleBH_quick`。
2. **直接命令行**：所有参数写成 `./Olliptic -eq ... -N ...` 一行。
   原作者的 `.run` 文件（如 `Punctures/TestBH.run`）就是这种命令的 bash 脚本。

输出写入 `-o` 指定的目录（默认 Output）；再次运行时旧结果自动挪到
`<目录名>_prev/`。程序每次运行会把实际使用的全部参数记录到
输出目录下的 `<目录名>.run` 文件里，可复现。

## 现有算例

| 文件 | 方程 | 说明 |
|------|------|------|
| `Poisson/TestPoisson.par` | 线性泊松 | 高斯源+解析解，1 分钟内出结果，装好环境先跑它。**必须用 `-m Gauss-Seidel`**（默认 Vcycle 对此方程在 cycle 1 发散，见文件内注释） |
| `Punctures/SingleBH.par` | 单黑洞 | 质量 1 的 puncture，ADM 质量应 ≈1.0 |
| `Punctures/ThreeBH.par` | 三黑洞 | 等边三角形等质量、零动量；原作者从未用过 >2 孔配置，此文件验证了多孔路径（三孔 ADM 输出对称到 8 位有效数字） |
| `Punctures/TestBH.run` | 双黑洞 | 原作者论文用的准圆轨道双黑洞构型（-l 9 完整版耗时较长） |
| `Punctures_scalar_field/TestSF.par` | 双黑洞+标量场 | 作者论文算例的快速版（-l 3），ADM 质量每洞 ≈0.4999 |
| `Punctures_scalar_field/*.run` | 黑洞+标量场 | 原作者自带 9 个算例 |

## 参数速查（来自 src/interface.cc 的注册表）

网格与域：
- `-N n`        各方向点数（-nx/-ny/-nz 可分开指定）；**必须取合法值**：
  3..15 全部整数，及 17,19,21,23,25,27,29,33,37,41,45,49,53,57,65,73,81,89,97,
  105,113,129,145,161,177,193,209,225,257,289,321,353,385,417,449,513,577,641,
  705,769,833,897,1153,1281,1409,1665,1793,2305,2817,3329
- `-L len`      域长（-Lx/-Ly/-Lz 分开）；或用 `-d dx`（-dx/-dy/-dz）直接给间距
- `-l n`        网格细化层数（box-in-box，围绕 puncture 加密）
- `-O n`        差分阶数 {2,4,6,8}（默认 4）

求解器：
- `-eq name`    方程：Poisson, Boundary-test, Brill-waves, Punctures,
  Punctures_scalar_field, Multibox-test, Generic, System-test, Trumpet-1+log,
  NSO-ID, Metric-Test, Bowen-York
- `-m name`     方法：Gauss-Seidel, Full-Multigrid, Vcycle（默认）, Wcycle, AppPuncture
- `-s tol`      残差 L∞ 容差（默认 1e-8）
- `-nu1/-nu2 n` V-cycle 前/后光滑次数（默认 3）

边界与对称：
- `-B name`     边界：Dirichlet（取解析解）, Robin（默认渐近平直）, Asymptotic
- `-ds name`    域对称：full（默认）, octant, quadrant-xy/xz/yz, bitant-x,
  bitant-z, rotate-x/y/z。注意：bitant-y 因原代码笔误，实际要写 `-ds bitant-`

黑洞参数（i = 1..NumBH，不给则默认 0）：
- `-NumBH n`    puncture 个数
- `-bhmp{i}`   质量参数（必须 > 0）
- `-bhx{i} -bhy{i} -bhz{i}`     位置
- `-bhpx{i} -bhpy{i} -bhpz{i}`  线动量
- `-bhsx{i} -bhsy{i} -bhsz{i}`  角动量（自旋）

标量场（仅 Punctures_scalar_field）：
- `-ps_case n`  算例编号 {1,2,3,4}；`-phi0` 振幅；`-r0` 半径；`-sigma` 宽度；`-a2`

输出：
- `-o name`     输出目录名（默认 Output）
- `-pc yes/no`  打印系数；`-p1d/-p2d/-p3d` 一/二/三维输出开关
- `-Dp h`       插值输出的统一网格间距（默认 L/1000）
- `-iob/-ioZ`   输出 BAM / Zcode 演化码格式（-iof 指定文件）
- `-tovf file`  NSO-ID 算例的外部 TOV 平衡解文件

其它：
- `-i file`    从纯文本参数文件读入（见开头说明）；`-h` 查看程序自带帮助
- TestBH.run 里的 `-BA`、`-Bn` 是旧版本遗留参数，当前源码已不识别，可删
- **Brill-waves 算例勿用**：此代码快照中该方程是线性齐次的（brill_OP = Δu + q·u），
  解恒为 0；原作者日志里只跑过 Punctures 和 Punctures_scalar_field
