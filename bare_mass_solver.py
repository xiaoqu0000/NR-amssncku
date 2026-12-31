##################################################################
##
## 由目标逐孔 ADM 质量反解 Olliptic 的 puncture 裸质量
## Invert target ADM masses into the puncture (bare) masses of Olliptic
##
##     M_i = m_i * ( 1 + sum_{j != i} m_j / (2 r_ij) + u_i )
##
## 与 elliptic.cc 的 Compute_ADM_Mass() 一致 | identical to Compute_ADM_Mass() in elliptic.cc
##
## 算法：先令 u = 0 牛顿解出初值，再运行 Olliptic 读取 ADM 质量并按
## m <- m * M_target / M_measured 迭代（ADM 质量对质量是一次齐次的）
## algorithm: Newton with u = 0 for a first guess, then run Olliptic and correct
## multiplicatively (the ADM masses are homogeneous of degree one in the bare masses)
##
##################################################################

import copy
import os
import re
import shutil
import subprocess

import numpy

import AMSS_NCKU_Input as input_data
import generate_Olliptic_Input

##################################################################

## 反解使用的求解设置 | solver settings of the inversion
## 加密层数沿用生产设置（None 表示不覆盖 .par 中的 -l，即 grid_level）：ADM 质量对加密层数
## 敏感，必须与生产运行一致才能命中目标；残差容差可略松，ADM 质量对残差不敏感
## （实测 1e-6 与 1e-9 相差约 1e-8，但快约 30%）
## The refinement levels follow the production setting (None: do not override -l from the
## .par, i.e. grid_level): the ADM masses depend on it, so it must match the production
## run; the residual tolerance may be relaxed, since the ADM masses are insensitive to it
## (1e-6 vs 1e-9 differ by ~1e-8, while the run is ~30% faster)
Inversion_Refinement_Levels = None
Inversion_Solver_Tolerance  = 1.0e-6

## 迭代反解的收敛判据与最大轮数（每轮运行一次 Olliptic）
## convergence criterion and maximum number of rounds of the iterative inversion
## (one Olliptic run per round)
Inversion_Tolerance  = 1.0e-3
Inversion_Max_Rounds = 6

##################################################################


def _separation_matrix( position ):

    diff = position[:, None, :] - position[None, :, :]
    r = numpy.sqrt( (diff**2).sum(axis=2) )
    numpy.fill_diagonal(r, numpy.inf)
    return r


def _predict_adm( mass, r ):

    s = ( mass[None, :] / (2.0 * r) ).sum(axis=1)
    return mass * (1.0 + s)


def _solve_algebraic( adm_target, r, tol=1.0e-14, max_iter=60 ):
    """令 u = 0 时的牛顿反解 | Newton inversion with u = 0."""

    mass = 0.9 * adm_target          # 初值：ADM 质量不小于裸质量 | ADM >= bare
    for iteration in range( max_iter ):
        s = ( mass[None, :] / (2.0 * r) ).sum(axis=1)
        f = mass * (1.0 + s) - adm_target
        jac = numpy.diag(1.0 + s) + mass[:, None] / (2.0 * r)
        delta = numpy.linalg.solve(jac, -f)
        mass = mass + delta
        if ( numpy.max(numpy.abs(delta)) < tol * max(1.0, numpy.max(numpy.abs(mass))) ):
            break
    return mass


def _read_adm_from_log( log_path, n ):

    with open(log_path, "r", encoding="utf-8", errors="replace") as f:
        text = f.read()

    values = re.findall(r"ADM mass\[(\d+)\]\s*=\s*([0-9eE+\-.]+)", text)
    if ( len(values) == 0 ):
        raise SystemExit( " 错误：Olliptic 日志中没有 ADM mass[i]，请确认 -eq Punctures "
                          "| error: no 'ADM mass[i]' in the Olliptic log" )

    ## Olliptic 在每个多重网格 cycle 之后都会打印一次（随收敛更新），每个孔取最后一次
    ## Olliptic prints the masses after every multigrid cycle (converging), keep the last
    last = {}
    for index, value in values:
        last[int(index)] = float(value)

    if ( len(last) != n ):
        raise SystemExit( " 错误：日志中 ADM mass 的个数（%d）与黑洞数（%d）不一致 "
                          "| error: %d ADM masses found for %d black holes"
                          % (len(last), n, len(last), n) )

    return numpy.array( [ last[i] for i in range(n) ] )


def _run_olliptic( exe, par_path, out_dir, log_path ):

    cmd = [ exe, "-i", par_path, "-o", out_dir,
            "-p1d", "no", "-pint", "no", "-ioZ", "no" ]

    ## 加密层数：None 表示沿用 .par 中的设置（与生产一致）| None keeps the .par setting
    if ( Inversion_Refinement_Levels is not None ):
        cmd += [ "-l", str(Inversion_Refinement_Levels) ]

    ## 残差容差：可略松以加快迭代 | a slightly relaxed residual tolerance speeds up the rounds
    if ( Inversion_Solver_Tolerance is not None ):
        cmd += [ "-s", str(Inversion_Solver_Tolerance) ]

    ## 边运行边把关键进度打印到终端（完整输出同时写入日志文件）
    ## stream the key progress to the terminal while the full output goes to the log file
    ## 只挑出 cycle 编号、收敛残差与 ADM 质量这几类行，避免刷屏
    ## only the cycle number, the converged residual and the ADM masses are echoed,
    ## so that the terminal is not flooded
    ## 线程数沿用 generate_Olliptic_Input 的判定（OMP 版用 OMP_processes）
    ## thread count from generate_Olliptic_Input (OMP build uses OMP_processes)
    try:
        _olliptic_threads = generate_Olliptic_Input.get_olliptic_threads()
    except AttributeError:
        _olliptic_threads = input_data.OMP_processes
    run_environment = os.environ.copy()
    run_environment["OMP_NUM_THREADS"] = str( _olliptic_threads )
    run_environment["OMP_SCHEDULE"]    = "static"
    run_environment["OMP_PROC_BIND"]   = "close"
    run_environment["OMP_PLACES"]      = "cores"

    process = subprocess.Popen( cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, bufsize=1, env=run_environment )

    with open(log_path, "w", encoding="utf-8", errors="replace") as log:
        for line in process.stdout:
            log.write(line)
            log.flush()

            stripped = line.strip()

            if ( stripped.startswith("Cycle:") ):
                print( "       " + stripped )
            elif ( stripped.startswith("ADM mass[") ):
                print( "       " + stripped )
            elif ( "-->" in stripped and stripped[:1].isdigit() ):
                print( "       residual -> tolerance: " + stripped )

    return process.wait()

##################################################################


def solve_bare_masses( input_language, puncture_data, setup_data, olliptic_exe ):

    ## 反解的输出目录 | working directory of the inversion
    work_directory = os.path.join( input_data.File_directory, "AMSS_NCKU_bare_mass" )
    shutil.rmtree( work_directory, ignore_errors=True )
    os.makedirs( work_directory )

    par_path = os.path.join( work_directory, "bare_mass_iter.par" )
    out_path = os.path.join( work_directory, "out" )
    log_path = os.path.join( work_directory, "Olliptic_iter.log" )

    n = input_data.puncture_number

    ## 输入中的质量此时就是目标逐孔 ADM 质量 | the masses currently hold the ADM targets
    adm_target = numpy.asarray( puncture_data.dimensionless_mass_BH, dtype=float )
    position   = numpy.asarray( puncture_data.position_BH, dtype=float )

    r = _separation_matrix( position )
    mass = _solve_algebraic( adm_target, r )
    predicted = _predict_adm( mass, r )

    if ( input_language == "Chinese" ):
        print(                                                                    )
        print( " 质量参数按目标逐孔 ADM 质量处理，正在用 Olliptic 反解裸质量 "          )
        print( " 关系式 M_i = m_i (1 + sum_j m_j/(2 r_ij) + u_i) "                    )
        print(                                                                    )
    elif ( input_language == "English" ):
        print(                                                                                          )
        print( " The mass parameters are treated as target per-puncture ADM masses; "                    )
        print( " the bare masses are being solved for with Olliptic "                                     )
        print( " M_i = m_i (1 + sum_j m_j/(2 r_ij) + u_i) "                                               )
        print(                                                                                          )

    print( " %-4s %14s %14s %14s" % ("#", "M_ADM target", "m_bare guess", "M_pred(u=0)") )
    for i in range( n ):
        print( " %-4d %14.8f %14.8f %14.8f" % (i + 1, adm_target[i], mass[i], predicted[i]) )
    print()

    ## 迭代：每轮生成 .par、运行 Olliptic、按乘性关系修正
    ## iterate: write the .par, run Olliptic, correct multiplicatively
    converged = False
    measured  = None

    for round_index in range( 1, Inversion_Max_Rounds + 1 ):

        generate_Olliptic_Input.generate_AMSSNCKU_Olliptic_input(
            input_language, puncture_data, setup_data,
            file_path = par_path, mass_override = mass,
            io_zcode = False, output_name = "bare_mass_iter" )

        ## 求解前先给出提示：终端随后实时显示 cycle 与 ADM 质量
        ## announce the round before solving; the cycles and ADM masses are then streamed
        if ( input_language == "Chinese" ):
            print( " 第 %d 轮：正在用 Olliptic 求解（实时进度如下，完整日志 %s）"
                   % (round_index, log_path) )
        elif ( input_language == "English" ):
            print( " round %d: running Olliptic (live progress below, full log %s)"
                   % (round_index, log_path) )

        return_code = _run_olliptic( olliptic_exe, par_path, out_path, log_path )
        if ( return_code != 0 ):
            raise SystemExit( " 错误：Olliptic 反解运行失败（返回码 %d），详见 %s "
                              "| error: the Olliptic inversion run failed (exit %d), see %s"
                              % (return_code, log_path, return_code, log_path) )

        measured = _read_adm_from_log( log_path, n )
        relative_error = measured / adm_target - 1.0

        if ( input_language == "Chinese" ):
            print( " 第 %d 轮：M_measured = %s，最大相对偏差 = %.2e"
                   % (round_index, numpy.array2string(measured, precision=8), numpy.max(numpy.abs(relative_error))) )
        elif ( input_language == "English" ):
            print( " round %d: M_measured = %s, max relative error = %.2e"
                   % (round_index, numpy.array2string(measured, precision=8), numpy.max(numpy.abs(relative_error))) )

        if ( numpy.max(numpy.abs(relative_error)) < Inversion_Tolerance ):
            converged = True
            break

        mass = mass * adm_target / measured

    if ( not converged ):
        raise SystemExit( " 错误：反解未收敛（%d 轮后最大相对偏差 %.2e），可增大 bare_mass_solver.py 中 "
                          "Inversion_Max_Rounds 或检查 -N/-l 设置；中间文件保留在 %s "
                          "| error: the inversion did not converge; increase Inversion_Max_Rounds in "
                          "bare_mass_solver.py or check -N/-l; the intermediate files are kept in %s "
                          % (Inversion_Max_Rounds,
                             numpy.max(numpy.abs(relative_error)), work_directory) )

    ## 成功：写回裸质量 | success: store the bare masses
    ## 迭代数据目录 AMSS_NCKU_bare_mass 保留，供检查反解过程（每轮的 .par 与日志使用固定文件名，保留的是最后一轮的内容）
    ## the iteration data directory AMSS_NCKU_bare_mass is kept for inspection (each round reuses fixed file names, so the last round's .par and log survive)
    result = copy.copy( puncture_data )
    result.dimensionless_mass_BH = mass.copy()

    if ( input_language == "Chinese" ):
        print()
        print( " 反解完成：裸质量 = %s" % numpy.array2string(mass, precision=10) )
        print( " 总裸质量（= sum m_i）= %.10f" % float(numpy.sum(mass)) )
        print( " 该裸质量将同时用于 Olliptic 的 -bhmp 与 ABE 的 BSSN::Mass " )
        print( " 反解迭代数据保留在 %s " % work_directory )
        print()
    elif ( input_language == "English" ):
        print()
        print( " Inversion finished: bare masses = %s" % numpy.array2string(mass, precision=10) )
        print( " Total bare mass (= sum m_i) = %.10f" % float(numpy.sum(mass)) )
        print( " These bare masses are used for both -bhmp of Olliptic and BSSN::Mass of ABE " )
        print()

    return result

##################################################################
