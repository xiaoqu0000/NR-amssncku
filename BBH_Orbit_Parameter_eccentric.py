
##################################################################
##
## 偏心双黑洞轨道初值（偏心版本）| eccentric BBH orbital initial momenta
##
## e0 = 0  : 直接返回准圆版本 BBH_orbit_parameter.py 的结果（逐位一致）
## e0 != 0 : 初始时刻取轨道转折点（默认远心点 Distance = a(1+e0)，可选
##           近心点 a(1-e0)），径向动量 Pr = 0；切向动量在保守 3PN（含
##           自旋）动力学中按转折点条件数值求解（牛顿偏心公式作初值），
##           实现偏心率与 e0 一致
## 偏心初值建议配合 Allow_PN_Evaluation = "no"（PN 演化会圆化轨道）
##
## References:
## [1] A. Buonanno, Y. Chen, T. Damour, PRD 74, 104005 (2006)
##     —— 演化方程，同 AMSS_NCKU_source/PN_Orbit/PN_orbit.C 的 compute_rhs
## [2] B. Walther, B. Bruegmann, D. Mueller, PRD 79, 124040 (2009),
##     arXiv:0901.0993 —— 圆轨道按哈密顿量条件数值求动量，此处推广到
##     偏心转折点条件
## [3] J. Healy, C. O. Lousto, H. Nakano, Y. Zlochower, arXiv:1702.00872
##     —— 准圆 3PN + 自旋动量公式（e0 = 0 时由准圆版本提供）
## [4] G. Junker, G. Schafer, MNRAS 254, 146 (1992);
##     R.-M. Memmesheimer, A. Gopakumar, G. Schafer, PRD 70, 104011 (2004)
##     —— 2PN / 3PN 偏心轨道 E, J 解析公式（本版用数值求解替代，
##     与程序自身动力学规范自洽）
## [5] P. C. Peters, PRD 136, B1224 (1964) —— 辐射反作用使偏心率衰减
##
##################################################################


import os
import math
import numpy

import AMSS_NCKU_Input as input_data

##################################################################


def pn_rhs_conservative( dyn, eta, m1, m2 ):
    """PN_orbit.C compute_rhs 的保守部分（BCD 2006，M = 1 单位，去掉辐射反作用）"""
    qx, qy, qz = dyn[0], dyn[1], dyn[2]
    px, py, pz = dyn[3], dyn[4], dyn[5]
    s1x, s1y, s1z = dyn[6], dyn[7], dyn[8]
    s2x, s2y, s2z = dyn[9], dyn[10], dyn[11]

    r2 = qx*qx + qy*qy + qz*qz
    r  = math.sqrt(r2)
    r3 = r2*r
    r4 = r2*r2
    r5 = r4*r
    pp = px*px + py*py + pz*pz
    nx, ny, nz = qx/r, qy/r, qz/r
    np = px*nx + py*ny + pz*nz

    coe_p_1pn = 0.5*(3.0*eta - 1.0)*pp - (3.0 + eta)/r
    coe_n_1pn = -1.0*eta*np/r

    coe_p_2pn = 0.375*(1 - 5.0*eta + 5.0*eta*eta)*pp*pp \
              + 0.5/r*(5.0 - 20.0*eta - 3.0*eta*eta)*pp \
              - 0.5*eta*eta*np*np/r + (5.0 + 8.0*eta)/r2
    coe_n_2pn = -0.5/r*eta*eta*np*pp - 1.5/r*eta*eta*np**3 + 3.0*eta*np/r2

    coe_p_3pn = 0.0625*(-5.0 + 35.0*eta - 70.0*eta*eta + 35.0*eta**3)*pp**3 \
              + 0.375/r*(-7.0 + 42.0*eta - 53.0*eta**2 - 5.0*eta**3)*pp**2 \
              + 0.25/r*(2.0 - 3.0*eta)*eta*eta*np*np*pp \
              + 0.375/r*(1.0 - eta)*eta*eta*np**4 \
              + 0.25/r2*(-27.0 + 136.0*eta + 109.0*eta*eta)*pp \
              + 0.125/r2*(17.0 + 30.0*eta)*eta*np*np \
              + 2.0/r3*(-3.125 + (0.015625*math.pi*math.pi - 335.0/48.0)*eta - 2.875*eta**2)
    coe_n_3pn = 0.125/r*(2.0 - 3.0*eta)*eta*eta*pp*pp*np \
              + 0.75/r*(1.0 - eta)*eta*eta*np**3*pp \
              - 1.875/r*eta**3*np**5 \
              + 0.125/r2*(17.0 + 30.0*eta)*eta*np*pp \
              + 1.0/(3.0*r2)*(5.0 + 43.0*eta)*eta*np**3 \
              + 2.0*eta/r3*(-5.3125 - 0.046875*math.pi*math.pi - 1.75*eta)*np

    coe_p = 1.0 + coe_p_1pn + coe_p_2pn + coe_p_3pn
    coe_n = 0.0 + coe_n_1pn + coe_n_2pn + coe_n_3pn

    rqx = coe_p*px + coe_n*nx
    rqy = coe_p*py + coe_n*ny
    rqz = coe_p*pz + coe_n*nz

    q_crs_px = qy*pz - qz*py
    q_crs_py = qz*px - qx*pz
    q_crs_pz = qx*py - qy*px

    bx = (q_crs_py*qz - q_crs_pz*qy)/r3
    by = (q_crs_pz*qx - q_crs_px*qz)/r3
    bz = (q_crs_px*qy - q_crs_py*qx)/r3

    coe_nn_1pn = 0.5/r2*((3 + eta)*pp + eta*np*np) - 1.0/r3
    coe_bb_1pn = -1.0/r*eta*np

    coe_nn_2pn = -0.125/r2*((5.0 - 20.0*eta - 3.0*eta*eta)*pp*pp
                             - 2.0*eta*eta*np*np*pp - 3.0*eta*eta*np**4) \
               - 1.0/r3*((5.0 + 8.0*eta)*pp + 3.0*eta*np*np) \
               + 0.75/r4*(1.0 + 3.0*eta)
    coe_bb_2pn = -0.5/r*(eta*eta*np*pp + 3.0*eta*eta*np**3) + 3.0/r2*eta*np

    coe_nn_3pn = 0.0625*((-7.0 + 42.0*eta - 53.0*eta**2 - 5.0*eta**3)*pp**3
                       + (2.0 - 3.0*eta)*eta*eta*np*np*pp*pp
                       + 3.0*(1.0 - eta)*eta*eta*np**4*pp
                       - 5.0*eta**3*np**6)*(-1.0/r2) \
               + (0.0625*(-27.0 + 136.0*eta + 109.0*eta*eta)*pp*pp
                  + 0.0625*(17.0 + 30.0*eta)*eta*np*np*pp
                  + 1.0/12.0*(5.0 + 43.0*eta)*eta*np**4)*(-2.0/r3) \
               + ((-3.125 + (0.015625*math.pi*math.pi - 335.0/48.0)*eta - 2.875*eta*eta)*pp
                  + (-5.3125 - 0.046875*math.pi*math.pi - 1.75*eta)*eta*np*np)*(-3.0/r4) \
               + (0.125 + (109.0/12.0 - 0.65625*math.pi*math.pi)*eta)*(-4.0/r5)
    coe_bb_3pn = 0.0625/r*((2.0 - 3.0*eta)*eta*eta*pp*pp*2.0*np
                          + 12.0*(1.0 - eta)*eta*eta*np**3*pp
                          - 30.0*eta**3*np**5) \
               + 1.0/r2*(0.125*(17.0 + 30.0*eta)*eta*np*pp
                          + 1.0/3.0*(5.0 + 43.0*eta)*eta*np**3) \
               + 2.0/r3*(-5.3125 - 0.046875*math.pi*math.pi - 1.75*eta)*eta*np

    coe_nn = 1.0/r2 + coe_nn_1pn + coe_nn_2pn + coe_nn_3pn
    coe_bb = 0.0 + coe_bb_1pn + coe_bb_2pn + coe_bb_3pn

    rpx = coe_nn*nx + coe_bb*bx
    rpy = coe_nn*ny + coe_bb*by
    rpz = coe_nn*nz + coe_bb*bz

    lx, ly, lz = q_crs_px, q_crs_py, q_crs_pz

    ce1 = 1.0 + 0.75*m2/m1
    ce2 = 1.0 + 0.75*m1/m2
    sfx = ce1*s1x + ce2*s2x
    sfy = ce1*s1y + ce2*s2y
    sfz = ce1*s1z + ce2*s2z

    s1n = s1x*nx + s1y*ny + s1z*nz
    s2n = s2x*nx + s2y*ny + s2z*nz
    s1s2 = s1x*s2x + s1y*s2y + s1z*s2z
    s1sq = s1x*s1x + s1y*s1y + s1z*s1z
    s2sq = s2x*s2x + s2y*s2y + s2z*s2z
    sfL  = sfx*lx + sfy*ly + sfz*lz

    cx1 = qy*sfz - qz*sfy
    cy1 = qz*sfx - qx*sfz
    cz1 = qx*sfy - qy*sfx
    rqx += 2.0/r3*(-cx1)
    rqy += 2.0/r3*(-cy1)
    rqz += 2.0/r3*(-cz1)

    ux = py*sfz - pz*sfy
    uy = pz*sfx - px*sfz
    uz = px*sfy - py*sfx
    rpx += 2.0*(ux/r3 - 3.0*sfL*qx/r5)
    rpy += 2.0*(uy/r3 - 3.0*sfL*qy/r5)
    rpz += 2.0*(uz/r3 - 3.0*sfL*qz/r5)

    w2 = 3.0*s1n*s2n - s1s2
    rpx += (-3.0*w2*qx/r5 + 3.0*(s2n*s1x + s1n*s2x - 2.0*nx*s1n*s2n)/r4)/eta
    rpy += (-3.0*w2*qy/r5 + 3.0*(s2n*s1y + s1n*s2y - 2.0*ny*s1n*s2n)/r4)/eta
    rpz += (-3.0*w2*qz/r5 + 3.0*(s2n*s1z + s1n*s2z - 2.0*nz*s1n*s2n)/r4)/eta

    w3 = 3.0*s1n*s1n - s1sq
    rpx += m2/m1/eta*(-1.5*w3*qx/r5 + 3.0*s1n*(s1x - nx*s1n)/r4)
    rpy += m2/m1/eta*(-1.5*w3*qy/r5 + 3.0*s1n*(s1y - ny*s1n)/r4)
    rpz += m2/m1/eta*(-1.5*w3*qz/r5 + 3.0*s1n*(s1z - nz*s1n)/r4)

    w4 = 3.0*s2n*s2n - s2sq
    rpx += m1/m2/eta*(-1.5*w4*qx/r5 + 3.0*s2n*(s2x - nx*s2n)/r4)
    rpy += m1/m2/eta*(-1.5*w4*qy/r5 + 3.0*s2n*(s2y - ny*s2n)/r4)
    rpz += m1/m2/eta*(-1.5*w4*qz/r5 + 3.0*s2n*(s2z - nz*s2n)/r4)

    o1x = 2.0*eta*ce1*lx/r3 + (3.0*nx*s2n - s2x)/r3 + m2/m1*(3.0*nx*s1n - s1x)/r3
    o1y = 2.0*eta*ce1*ly/r3 + (3.0*ny*s2n - s2y)/r3 + m2/m1*(3.0*ny*s1n - s1y)/r3
    o1z = 2.0*eta*ce1*lz/r3 + (3.0*nz*s2n - s2z)/r3 + m2/m1*(3.0*nz*s1n - s1z)/r3
    rs1x = o1y*s1z - o1z*s1y
    rs1y = o1z*s1x - o1x*s1z
    rs1z = o1x*s1y - o1y*s1x

    o2x = 2.0*eta*ce2*lx/r3 + (3.0*nx*s1n - s1x)/r3 + m1/m2*(3.0*nx*s2n - s2x)/r3
    o2y = 2.0*eta*ce2*ly/r3 + (3.0*ny*s1n - s1y)/r3 + m1/m2*(3.0*ny*s2n - s2y)/r3
    o2z = 2.0*eta*ce2*lz/r3 + (3.0*nz*s1n - s1z)/r3 + m1/m2*(3.0*nz*s2n - s2z)/r3
    rs2x = o2y*s2z - o2z*s2y
    rs2y = o2z*s2x - o2x*s2z
    rs2z = o2x*s2y - o2y*s2x

    return [ rqx, rqy, rqz, -rpx, -rpy, -rpz, rs1x, rs1y, rs1z, rs2x, rs2y, rs2z ]


##################################################################


def rk4_step( dyn, dt, eta, m1, m2 ):
    k1 = pn_rhs_conservative( dyn,                    eta, m1, m2 )
    d2 = [ dyn[i] + 0.5*dt*k1[i] for i in range(12) ]
    k2 = pn_rhs_conservative( d2,                     eta, m1, m2 )
    d3 = [ dyn[i] + 0.5*dt*k2[i] for i in range(12) ]
    k3 = pn_rhs_conservative( d3,                     eta, m1, m2 )
    d4 = [ dyn[i] + dt*k3[i]      for i in range(12) ]
    k4 = pn_rhs_conservative( d4,                     eta, m1, m2 )
    return [ dyn[i] + dt/6.0*( k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i] ) for i in range(12) ]


##################################################################


def other_turning_radius( m1, m2, S1, S2, r_turn, p_t, find_min ):
    """
    从转折点 (q = (r_turn,0,0), p = (0,p_t,0)) 出发保守演化约 1.3 个牛顿
    周期，返回另一侧转折点半径；find_min = True 取最小半径（初始点为远
    心点），False 取最大半径（初始点为近心点）。

    注意：分支只能由目标转折点在初始点的内外侧决定，不能按 p_t 与圆
    动量的大小比较来分——PN 圆动量明显高于牛顿值，按牛顿值分支会产生
    残差跳变，使求根收敛到错误位置。
    """
    eta = m1*m2

    dyn = [ r_turn, 0.0, 0.0,
            0.0,    p_t, 0.0,
            S1[0]*m1*m1, S1[1]*m1*m1, S1[2]*m1*m1,
            S2[0]*m2*m2, S2[1]*m2*m2, S2[2]*m2*m2 ]

    T_newton = 2.0 * math.pi * r_turn**1.5

    dt     = T_newton / 4000.0
    nsteps = int( 1.3 * T_newton / dt )

    r_other = r_turn
    for n in range( nsteps ):
        dyn = rk4_step( dyn, dt, eta, m1, m2 )
        r = math.sqrt( dyn[0]*dyn[0] + dyn[1]*dyn[1] + dyn[2]*dyn[2] )
        if ( math.isnan(r) ):      ## 近径向直落穿过奇点，按 r -> 0 处理
            return 0.0
        if ( find_min ):
            if ( r < r_other ):
                r_other = r
        else:
            if ( r > r_other ):
                r_other = r

    return r_other


##################################################################


def solve_eccentric_tangential_momentum( m1, m2, S1, S2, r_turn, e0, phase ):
    """
    在保守 3PN 动力学中求约化切向动量 p_t，使从 r_turn 出发的轨道的
    另一转折点恰为 a(1 -+ e0)。返回 ( p_t, 迭代次数 )。
    """
    if ( phase == "apastron" ):
        a        = r_turn / ( 1.0 + e0 )
        r_target = a * ( 1.0 - e0 )
        p_newton = math.sqrt( (1.0 - e0) / r_turn )
    else:
        a        = r_turn / ( 1.0 - e0 )
        r_target = a * ( 1.0 + e0 )
        p_newton = math.sqrt( (1.0 + e0) / r_turn )

    p_circ = math.sqrt( 1.0/r_turn )

    def residual( p ):
        return other_turning_radius( m1, m2, S1, S2, r_turn, p,
                                      find_min = ( r_target < r_turn ) ) - r_target

    ## 括号上界须明显高于牛顿圆动量（PN 修正使圆动量约高 20% @ D~10M）
    p_lo = 0.5 * p_newton
    p_hi = 1.5 * max( p_circ, p_newton )

    f_lo = residual( p_lo )
    n_expand = 0
    while ( f_lo > 0.0 and n_expand < 60 ):
        p_lo *= 0.5
        f_lo  = residual( p_lo )
        n_expand += 1

    f_hi = residual( p_hi )
    n_expand = 0
    while ( f_hi < 0.0 and n_expand < 60 ):
        p_hi *= 1.5
        f_hi  = residual( p_hi )
        n_expand += 1

    if ( f_lo > 0.0 or f_hi < 0.0 ):
        raise RuntimeError( "cannot bracket the eccentric tangential momentum" )

    ## Illinois 法求根（带防停滞）
    tol_p = 1.0e-13 * p_circ
    tol_r = 1.0e-11 * r_target
    iterations = 0
    side = 0
    while ( ( p_hi - p_lo ) > tol_p and iterations < 100 ):
        p_mid = p_lo + ( p_hi - p_lo ) * ( -f_lo ) / ( f_hi - f_lo )
        f_mid = residual( p_mid )
        iterations += 1
        if ( abs( f_mid ) < tol_r ):
            return p_mid, iterations
        if ( f_lo * f_mid <= 0.0 ):
            p_hi, f_hi = p_mid, f_mid
            if ( side == 1 ):
                f_lo *= 0.5
            side = 1
        else:
            p_lo, f_lo = p_mid, f_mid
            if ( side == -1 ):
                f_hi *= 0.5
            side = -1

    return 0.5 * ( p_lo + p_hi ), iterations


##################################################################


def generate_BBH_orbit_parameters_eccentric( input_language, M1, M2, S1, S2, D0, e0,
                                             phase = "apastron", Pr_option = "zero" ):
    """
    生成偏心双黑洞轨道的初始动量，返回约定与准圆版本一致：
    ( momentum1, momentum2 )，BH1 = [ -|Pt|, -|Pr|, 0 ]，BH2 镜像。

    M1, M2    : 质量（M1 + M2 = 1）       S1, S2 : 无量纲自旋
    D0        : 转折点间距（远心点或近心点）
    e0        : 偏心率（0 <= e0 < 1）
    phase     : "apastron"（默认）或 "periastron"
    Pr_option : "zero"（默认，转折点 Pr = 0）或 "inspiral"（准圆绝热内落
                小量；会使实现偏心率偏移 ~1e-3 量级）
    """
    S1 = numpy.asarray( S1, dtype = float )
    S2 = numpy.asarray( S2, dtype = float )

    if ( e0 < 0.0 or e0 >= 1.0 ):
        raise ValueError("eccentricity must satisfy 0 <= e0 < 1")
    if ( phase not in ( "apastron", "periastron" ) ):
        raise ValueError('phase must be "apastron" or "periastron"')
    if ( Pr_option not in ( "inspiral", "zero" ) ):
        raise ValueError('Pr_option must be "inspiral" or "zero"')

    ## e0 = 0 时直接返回准圆版本结果（逐位一致）
    if ( e0 == 0.0 ):
        import BBH_orbit_parameter
        return BBH_orbit_parameter.generate_BBH_orbit_parameters(
                   input_language, M1, M2, S1, S2, D0, 0.0 )

    M_total = M1 + M2
    m1 = M1 / M_total
    m2 = M2 / M_total
    eta = m1 * m2

    r_turn = D0
    if ( phase == "apastron" ):
        a        = r_turn / ( 1.0 + e0 )
        r_target = a * ( 1.0 - e0 )
    else:
        a        = r_turn / ( 1.0 - e0 )
        r_target = a * ( 1.0 + e0 )

    p_t_reduced, iterations = solve_eccentric_tangential_momentum(
                                  m1, m2, S1, S2, r_turn, e0, phase )

    Pt_ecc = eta * p_t_reduced          ## 每孔物理动量 P = eta * p

    ## 径向动量：默认严格零；"inspiral" 沿用准圆版本在 r_turn 处的值
    if ( Pr_option == "inspiral" ):
        import BBH_orbit_parameter
        momentum1_cir, momentum2_cir = BBH_orbit_parameter.generate_BBH_orbit_parameters(
                                           input_language, M1, M2, S1, S2, r_turn, 0.0 )
        Pr_ecc = -momentum1_cir[1]
        Pt_cir = -momentum1_cir[0]
    else:
        Pr_ecc = 0.0
        Pt_cir = None

    momentum1 = [ -abs(Pt_ecc), -abs(Pr_ecc), 0.0 ]
    momentum2 = [  abs(Pt_ecc),  abs(Pr_ecc), 0.0 ]

    ## 复验：由求得的动量出发重新测另一转折点
    r_check = other_turning_radius( m1, m2, S1, S2, r_turn, p_t_reduced,
                                     find_min = ( r_target < r_turn ) )
    if ( phase == "apastron" ):
        e_check = ( r_turn - r_check ) / ( r_turn + r_check )
    else:
        e_check = ( r_check - r_turn ) / ( r_check + r_turn )

    if ( input_language == "Chinese" ):
        print(                                                             )
        print( " 计算出偏心双星轨道的物理量（偏心版本） "                       )
        print(                                                             )
        print( f" 已输入双星的质量为：       M1 = {M1}  M2 = {M2} "           )
        print( f" 已输入双星的无量纲自旋为： S1 = {S1}  S2 = {S2} "           )
        print( f" 初始轨道偏心率为：         e0 = {e0} "                      )
        print( f" 初始相位取为： {phase}（转折点，径向速度为零） "              )
        print( f" 初始（{phase}）坐标间距 r = {r_turn} "                      )
        print( f" 轨道半长轴 a = {a} "                                     )
        print( f" 另一转折点目标间距 r = {r_target} "                        )
        print( f" 切向动量求解（保守 3PN 转折点条件，迭代 {iterations} 次） "    )
        print( f" 约化切向动量 p_t = {p_t_reduced} "                         )
        print( f" 每孔切向动量 Pt = eta * p_t = {abs(Pt_ecc)} "              )
        if ( Pt_cir is not None ):
            print( f" （参考：同间距准圆每孔切向动量 Pt_circ = {Pt_cir}） "     )
        print( f" 每孔径向动量 Pr = {abs(Pr_ecc)} （Pr_option = {Pr_option}） " )
        print( f" 复验：演化测得另一转折点 r = {r_check}，实现偏心率 e = {e_check} " )
        print(                                                             )
        print( " 双星在 t=0 时刻的动量为："                                   )
        print( f" P1 = {momentum1}  P2 = {momentum2}"                       )
        print(                                                             )
    elif ( input_language == "English" ):
        print(                                                                        )
        print( " Calculating the physical quantities of the eccentric binary orbit "    )
        print(                                                                        )
        print( f" The masses of the binary stars are:               M1 = {M1}  M2 = {M2} " )
        print( f" The dimensionless spin of the binary stars are:   S1 = {S1}  S2 = {S2} " )
        print( f" The initial orbital eccentricity is:              e0 = {e0} "          )
        print( f" The initial phase is: {phase} (a turning point, zero radial velocity) " )
        print( f" The coordinate separation at the {phase} is:      r  = {r_turn} "      )
        print( f" The semi-major axis of the orbit is:              a  = {a} "           )
        print( f" The target separation at the other turning point: r  = {r_target} "    )
        print( f" Tangential-momentum solve (conservative 3PN turning-point conditions, {iterations} iterations) " )
        print( f" reduced tangential momentum p_t = {p_t_reduced} "                      )
        print( f" per-hole tangential momentum Pt = eta * p_t = {abs(Pt_ecc)} "          )
        if ( Pt_cir is not None ):
            print( f" (reference: quasi-circular per-hole Pt at the same separation = {Pt_cir}) " )
        print( f" per-hole radial momentum Pr = {abs(Pr_ecc)} (Pr_option = {Pr_option}) " )
        print( f" verification: evolved other turning point r = {r_check}, realized e = {e_check} " )
        print(                                                                        )
        print( " momentum of the binary star system at t=0: "                            )
        print( f" P1 = {momentum1}  P2 = {momentum2}"                                   )
        print(                                                                        )

    ## 与 PN 演化路径的冲突警告
    if ( getattr(input_data, "puncture_data_set", "") == "Automatically-BBH"
         and getattr(input_data, "Allow_PN_Evaluation", "no") == "yes" ):
        if ( input_language == "Chinese" ):
            print( " 提示：Allow_PN_Evaluation = yes 时将改用 PNOrbitEcc 从 Distance_PN_initial 演化到目标半长轴， " )
            print( "       此处生成的动量会被演化结果覆盖（偏心率按 Peters 规律衰减）。直接设定 e0 请用 no " )
        elif ( input_language == "English" ):
            print( " Note: with Allow_PN_Evaluation = yes, PNOrbitEcc evolves from Distance_PN_initial to the " )
            print( "       target semi-major axis and overrides these momenta (e decays per Peters). Use no to set e0 directly " )

    file1 = open( os.path.join( input_data.File_directory, "BBH_parameter_eccentric.output"), "w")

    if ( input_language == "Chinese" ):
        print( " 偏心双星系统轨道参数（偏心版本） ",             file=file1 )
        print(                                                   file=file1 )
        print( f" 双星质量：     M1 = {M1}  M2 = {M2} ",         file=file1 )
        print( f" 双星无量纲自旋：S1 = {S1}  S2 = {S2} ",         file=file1 )
        print( f" 轨道偏心率：   e0 = {e0} ",                    file=file1 )
        print( f" 初始相位：     {phase} ",                      file=file1 )
        print( f" 轨道半长轴：   a  = {a} ",                     file=file1 )
        print( f" 远心点间距：   r_ap  = {a*(1.0+e0)} ",          file=file1 )
        print( f" 近心点间距：   r_per = {a*(1.0-e0)} ",          file=file1 )
        print(                                                   file=file1 )
        print( " 保守 3PN 转折点条件求解的约化切向动量 p_t = ", p_t_reduced, file=file1 )
        print( " 每孔切向动量 Pt = eta * p_t = ", abs(Pt_ecc),   file=file1 )
        print( " 每孔径向动量 Pr = ", abs(Pr_ecc),               file=file1 )
        print( " 求根迭代次数 = ", iterations,                   file=file1 )
        print( " 复验实现偏心率 e = ", e_check,                  file=file1 )
        print(                                                   file=file1 )
        print( " 双星在 t=0 时刻的动量为：",                      file=file1 )
        print( " PX1 = - |Pt| = ", momentum1[0],                file=file1 )
        print( " PY1 = - |Pr| = ", momentum1[1],                file=file1 )
        print( " PX2 = + |Pt| = ", momentum2[0],                file=file1 )
        print( " PY2 = + |Pr| = ", momentum2[1],                file=file1 )
        print(                                                   file=file1 )
    elif ( input_language == "English" ):
        print( " orbital parameters of the eccentric binary star system ",  file=file1 )
        print(                                                              file=file1 )
        print( f" individual masses:     M1 = {M1}  M2 = {M2} ",            file=file1 )
        print( f" dimensionless spins:   S1 = {S1}  S2 = {S2} ",            file=file1 )
        print( f" orbital eccentricity:  e0 = {e0} ",                       file=file1 )
        print( f" initial phase:         {phase} ",                         file=file1 )
        print( f" semi-major axis:       a  = {a} ",                        file=file1 )
        print( f" apastron separation:   r_ap  = {a*(1.0+e0)} ",             file=file1 )
        print( f" periastron separation: r_per = {a*(1.0-e0)} ",             file=file1 )
        print(                                                              file=file1 )
        print( " reduced tangential momentum from the conservative-3PN turning-point solve, p_t = ", p_t_reduced, file=file1 )
        print( " per-hole tangential momentum Pt = eta * p_t = ", abs(Pt_ecc), file=file1 )
        print( " per-hole radial momentum Pr = ", abs(Pr_ecc),              file=file1 )
        print( " root-finding iterations = ", iterations,                  file=file1 )
        print( " verified realized eccentricity e = ", e_check,             file=file1 )
        print(                                                              file=file1 )
        print( " momenta of the binary star system at t=0: ",                file=file1 )
        print( " PX1 = - |Pt| = ", momentum1[0],                            file=file1 )
        print( " PY1 = - |Pr| = ", momentum1[1],                            file=file1 )
        print( " PX2 = + |Pt| = ", momentum2[0],                            file=file1 )
        print( " PY2 = + |Pr| = ", momentum2[1],                            file=file1 )
        print(                                                              file=file1 )

    file1.close()

    return momentum1, momentum2

##################################################################

## 单独调用示例 | standalone call:
##   在 AMSS_NCKU_Input.py 中设置 orbit_type = "eccentric" 且
##   puncture_data_set = "Automatically-BBH" 时由 puncture_initialize.py 自动调用
##
##   import BBH_Orbit_Parameter_eccentric
##   P1, P2 = BBH_Orbit_Parameter_eccentric.generate_BBH_orbit_parameters_eccentric(
##                 "Chinese", 0.6, 0.4, [0,0,0], [0,0,0], 10.0, 0.1 )
## 验证脚本 | validation script: test_eccentric_initial_data.py
