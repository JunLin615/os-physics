# A skew spreader with a known slope / 斜棱柱的解析斜率

```sh
python benchmarks/skew_conduction.py
python benchmarks/skew_conduction.py --emit 2 | os-physics - --fields balance_W,structure/displacement_m/18,structure/displacement_m/20
```

The synthetic block maps the unit cube to (x,y,z) = L(X,Y+Z/2,Z)
with L = 10 mm. Let F be this shear without L. Conductivity in W/(m K)
is (1+0.02d) F diag(2,3,4) Fᵀ for rise d = T−300 K. Choose the potential
U = d+0.01d² = Z(20+30X) K. Fourier flux is
−(60Z, 2(20+30X), 4(20+30X))/L W/m². Its divergence vanishes.
The inclined faces are insulated. The top supplies 1.4 W, the two x faces
supply +0.3 and −0.3 W respectively at X = 1 and 0. The base stays at 300 K.

Only z expands, with tangent coefficient α(1+0.02d), α = 10⁻⁵/K.
Integration gives free strain εzz = αU. The exact displacement

    u/(αL) = (−30 Z³/6, 0, (20+30X) Z²/2)

vanishes at the fixed base. Its shear strain cancels, so all stresses
and tractions vanish. Compare the z difference between X = 1 and 0
on the top Y = 0 edge divided by L. The exact slope is +150 ppm.

## Signed errors / 有符号误差

| subdivisions per edge | displacement order | slope ppm | conduction ppm | interpolation ppm | solid ppm |
| --- | --- | --- | --- | --- | --- |
| 1 | 1 | −43.395 | −19.620 | −3.191 | −170.584 |
| 1 | 2 | 92.232 | −49.830 | −13.590 | +5.652 |
| 2 | 2 | 131.322 | −15.725 | −4.139 | +1.186 |
| 4 | 2 | 144.855 | −4.186 | −1.134 | +0.176 |
| 6 | 2 | 147.639 | −1.896 | −0.517 | +0.052 |

Subtract successively the solution with analytic vertex temperatures,
the solution with exact eigenstrain load, and the continuum displacement.
The middle control uses the same stiffness with an independent five-point
degree-three rule for U times shape gradients. The continuum solution
is independent of both implementations. Max stress is the largest absolute
centroid component. The first-order peak grows from 2.05 to 6.03 MPa
at the first refinement despite improved slope. These errors apply to
this manufactured load and geometry only. No experimental data are used.

合成斜棱柱将单位立方体映射到 L(X,Y+Z/2,Z)，L = 10 mm。温升 d 使
导热矩阵与 z 向瞬时膨胀系数均乘 (1+0.02d)。由上式势函数 U 得无散度
热流，斜面绝热，顶面输入 1.4 W，左右面分别抽出和输入 0.3 W，底面
恒温 300 K 并固支。仅 z 向膨胀，应变 αU，上式位移剪应变抵消，解析
应力为零。取 Y=0 的顶边，两端 z 位移按 X 增大方向相减后除以 L。

依次用解析节点温度替代数值温度，再直接对连续体热应变与形函数梯度的
乘积作五点三次精确积分（仍用同一刚度），最后对照独立解析位移。相邻结果
相减得表中导热、温度插值、弹性离散三项。最粗一阶解虽功率平衡却反号。
一阶单元形心最大绝对应力分量首次加密从 2.05 增至 6.03 MPa，即使斜率
改善也须另核应力。仅为特定几何与非均匀载荷的合成误差，未实测。

## Rail reactions / 侧轨反力

```sh
python benchmarks/skew_conduction.py --restrained
python benchmarks/skew_conduction.py --restrained --emit 2 | os-physics - --fields structure/stress_Pa/0,structure/residual_N
```

Keep the same temperature and displacement target. Restrain global y on
the two inclined Y faces, and only x,z on the base. Use at least two
subdivisions so no quadratic edge spans both rails. Replace the expansion
vector by (−νβ, β, α−νβ)(1+0.02d), β = 2×10⁻⁵/K. The elastic strain
is (ν,−1,ν)βU. Hence only σyy = −EβU is nonzero, with zero divergence.
Integrate over the x,z projection of Y = 1 to obtain −2450 N along y,
acting through (x,z) = (4L/7, 2L/3). Count vertex and edge reactions
for quadratic displacement. At n = 2 the first-order force is closer
(−2442.51 vs −2466.09 N) despite worse maximum centroid stress component
error (6.11 vs 1.88 MPa). Quadratic n = 6 gives −2452.64 N and 0.414 MPa.
Here supports prescribe a global component, with no unilateral contact.

保留原温度和位移解析场。两斜面固定全局 y，底面仅固定 x,z。至少二等分，
避免二次元一条边横跨双轨。按上式同时改变三轴膨胀，只有 σyy = −EβU
非零且无散度。在 Y=1 面向 x,z 投影积分，y 向反力 −2450 N，作用线过
(4L/7, 2L/3)。二次元须计入边中点反力。n=2 时一阶总力更准，但形心最大
应力分量误差较大（6.11 对 1.88 MPa）。二阶 n=6 时 −2452.64 N、
0.414 MPa。此约束指定全局分量，未含单侧接触。
