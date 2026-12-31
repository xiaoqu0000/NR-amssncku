##################################################################
##
## 由目标逐孔 ADM 质量反解裸质量：Lousto / Cao 解析初值分支
## Invert target ADM masses into bare masses for the Lousto/Cao analytic initial data
##
##     M_i = m_i * ( 1 + sum_{j != i} m_j / (2 r_ij) + u_i(m_i) )
##
## u_i 取自解析公式在 puncture 处的值（initial_puncture.f90）：
##   Cao    : get_initial_nbhs（1333 行起）  |  Lousto: get_lousto_nbhs（1992 行起）
## 两式在 r -> 0 时的极限（u1->1/8, u2->0, u4,u5->0）：
##   Cao   : u -> P^2/(8M^2) + (3/10) S^2/M^4 (1 + mus^2)
##   Lousto: u -> P^2/(8M^2) + (2/5) S^2/M^4
## Cao 的 (1 + mus^2) 在 r = 0 处方向无定义，取球面平均（<mus^2> = 1/3）后与 Lousto 相同：
## the Cao spin term has no unique limit at r = 0; its sphere average equals the Lousto value:
##
##     u_i = P_i^2 / (8 m_i^2) + (2/5) S_i^2 / m_i^4
##
##################################################################

import copy

import numpy

import AMSS_NCKU_Input as input_data

##################################################################

## 牛顿迭代设置 | Newton iteration settings
Inversion_Tolerance  = 1.0e-13
Inversion_Max_Iter   = 100

##################################################################


def _puncture_u( mass, momentum, spin ):
    """解析初值公式在 puncture 处的 u | analytic u at the puncture.

    u_i = P^2/(8 m^2) + (2/5) S^2 / m^4
    """
    p2 = numpy.sum( momentum**2, axis=1 )
    s2 = numpy.sum( spin**2,     axis=1 )
    return p2 / (8.0 * mass**2) + 0.4 * s2 / mass**4


def _puncture_du_dm( mass, momentum, spin ):
    """u 对裸质量的导数 du_i/dm_i | derivative of u_i with respect to m_i."""
    p2 = numpy.sum( momentum**2, axis=1 )
    s2 = numpy.sum( spin**2,     axis=1 )
    return -p2 / (4.0 * mass**3) - 1.6 * s2 / mass**5


def _separation_matrix( position ):

    diff = position[:, None, :] - position[None, :, :]
    r = numpy.sqrt( (diff**2).sum(axis=2) )
    numpy.fill_diagonal(r, numpy.inf)
    return r


def _solve_analytical( adm_target, position, momentum, spin,
                       tol=Inversion_Tolerance, max_iter=Inversion_Max_Iter ):
    """牛顿迭代反解裸质量 | Newton inversion of the bare masses."""

    n = len( adm_target )
    r = _separation_matrix( position )

    mass = 0.9 * adm_target          # 初值：ADM 质量不小于裸质量 | ADM >= bare
    mass = numpy.maximum( mass, 1.0e-8 )

    for iteration in range( max_iter ):

        u  = _puncture_u( mass, momentum, spin )
        du = _puncture_du_dm( mass, momentum, spin )

        others = ( mass[None, :] / (2.0 * r) ).sum(axis=1)
        f = mass * (1.0 + others + u) - adm_target

        jac = numpy.diag( 1.0 + others + u + mass * du ) + mass[:, None] / (2.0 * r)
        delta = numpy.linalg.solve( jac, -f )

        ## 限制单步幅度并要求质量为正 | limit the step and keep the masses positive
        cap = 0.2 * mass + 1.0e-10
        delta = numpy.clip( delta, -cap, cap )
        mass = numpy.maximum( mass + delta, 1.0e-8 )

        if ( numpy.max(numpy.abs(delta)) < tol * max(1.0, numpy.max(numpy.abs(mass))) ):
            break

    return mass, iteration + 1

##################################################################


def solve_bare_masses_analytical( input_language, puncture_data ):
    """由目标逐孔 ADM 质量反解 Lousto/Cao 解析初值的裸质量
    Invert the target ADM masses into the bare masses for the Lousto/Cao analytic data."""

    n = input_data.puncture_number

    ## 输入中的质量此时就是目标逐孔 ADM 质量 | the masses currently hold the ADM targets
    adm_target = numpy.asarray( puncture_data.dimensionless_mass_BH, dtype=float )
    position   = numpy.asarray( puncture_data.position_BH,           dtype=float )
    momentum   = numpy.asarray( puncture_data.momentum_BH,           dtype=float )
    spin       = numpy.asarray( puncture_data.angular_momentum_BH,   dtype=float )

    mass, n_iter = _solve_analytical( adm_target, position, momentum, spin )

    u     = _puncture_u( mass, momentum, spin )
    r     = _separation_matrix( position )
    others = ( mass[None, :] / (2.0 * r) ).sum(axis=1)
    predicted = mass * (1.0 + others + u)

    ## 收敛检查：解析 u 的自旋项为 (2/5) S^2/m^4，当自旋较大时 ADM 质量存在最小值，
    ## 目标质量低于该最小值时方程无解，此时必须明确报错而不是返回未收敛的结果
    ## convergence check: the spin term (2/5) S^2/m^4 makes the ADM mass bounded from below,
    ## so a target below that minimum has no solution; report it instead of returning silently
    relative_error = predicted / adm_target - 1.0
    if ( numpy.max(numpy.abs(relative_error)) > 1.0e-6 ):

        worst = int( numpy.argmax(numpy.abs(relative_error)) )
        worst_error = numpy.max(numpy.abs(relative_error))
        raise SystemExit(
            " 错误：无法用给定的目标 ADM 质量反解裸质量（最大相对偏差 %.2e）。\n"
            " 解析初值的 u 含自旋项 (2/5) S^2/m^4，故 ADM 质量对裸质量存在最小值；\n"
            " 目标质量低于该最小值时无解（第 %d 个洞：目标 %.8f，当前可达 %.8f）。\n"
            " 可增大目标质量、减小自旋，或改用 Olliptic-NPuncture 初值。\n"
            " | error: the inversion cannot reach the target ADM masses (max relative error %.2e).\n"
            " The analytic u contains the spin term (2/5) S^2/m^4, so the ADM mass is bounded\n"
            " from below; a target below that minimum has no solution (hole %d: target %.8f,\n"
            " reached %.8f). Increase the target, reduce the spin, or use Olliptic-NPuncture."
            % ( worst_error, worst + 1, adm_target[worst], predicted[worst],
                worst_error, worst + 1, adm_target[worst], predicted[worst] ) )

    if ( input_language == "Chinese" ):
        print()
        print( " 质量参数按目标逐孔 ADM 质量处理，正在用解析初值公式反解裸质量 " )
        print( " 方法：", input_data.Initial_Data_Method,
               "（Cao/Lousto 公式在 puncture 处的 u，无需 Olliptic）" )
        print( " u_i = P_i^2/(8 m_i^2) + (2/5) S_i^2/m_i^4 " )
        print()
    elif ( input_language == "English" ):
        print()
        print( " The mass parameters are treated as target per-puncture ADM masses; the bare masses" )
        print( " are being solved for with the analytic initial-data formulas" )
        print( " method:", input_data.Initial_Data_Method,
               "(u of the Cao/Lousto formula at the puncture; no Olliptic needed)" )
        print( " u_i = P_i^2/(8 m_i^2) + (2/5) S_i^2/m_i^4 " )
        print()

    print( " %-4s %14s %14s %14s" % ("#", "M_ADM target", "u_i", "m_bare") )
    for i in range( n ):
        print( " %-4d %14.8f %14.8e %14.8f" % (i + 1, adm_target[i], u[i], mass[i]) )
    print()

    print( " %-4s %14s %14s %14s" % ("#", "M_pred", "M_target", "rel. error") )
    for i in range( n ):
        print( " %-4d %14.8f %14.8f %14.2e"
               % (i + 1, predicted[i], adm_target[i], predicted[i] / adm_target[i] - 1.0) )
    print()

    if ( input_language == "Chinese" ):
        print( " 反解完成（牛顿迭代 %d 次）：裸质量 = %s" % (n_iter, numpy.array2string(mass, precision=10)) )
        print( " 总裸质量（= sum m_i）= %.10f" % float(numpy.sum(mass)) )
        print( " 该裸质量将同时用于初值求解与 ABE 的 BSSN::Mass " )
        print()
    elif ( input_language == "English" ):
        print( " Inversion finished (%d Newton steps): bare masses = %s"
               % (n_iter, numpy.array2string(mass, precision=10)) )
        print( " Total bare mass (= sum m_i) = %.10f" % float(numpy.sum(mass)) )
        print( " These bare masses are used both by the initial-data solver and by BSSN::Mass " )
        print()

    result = copy.copy( puncture_data )
    result.dimensionless_mass_BH = mass.copy()
    return result

##################################################################
