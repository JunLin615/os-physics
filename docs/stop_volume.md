# Thermal loads inside the bar / 杆内热载荷

From the installed checkout, run the synthetic [end ramp](parts.md#same-ramp-independent-temperatures--同步升温的独立温场).
安装后在仓库根目录复算合成端温同步升高的算例。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_volume --axial 1 --steps 8 > one.json
python -m benchmarks.stop_volume --axial 3 --steps 8 --order 16 > three.json
PYTHONPATH=.:tests python -Werror -m unittest test_stop_volume test_stop_gradient test_stop_ramp
```

Hold the 0.5 N traction, contact samples and displacement mesh fixed within
each run. Compare cases.nodes with volume and refined (Gauss order q and 2q).
For a tetrahedron with r vertices on the higher x plane the normalized
axial coordinate has a Beta(r,4−r) volume distribution. Integrate the first
and second moments of temperature rise separately because the free strain
is quadratic. Constant P1 strain gradients then give equivalent nodal forces.
At 5 s the two ends imply 37.5 microstrain everywhere with one axial cell.
Interior integration gives about 27.448 microstrain for r=2.

Within each case compare saved with bisected. Both interpolate rises linearly
between their own knots. The signed largest absolute midpoint defect in K
uses fresh series evaluations. Inspect detached_maxima, impulse_range_N_s
and intervals including unresolved portions. The interval covers the contact
partition for that interpolant under the existing numerical assumptions.
Mode doubling, time bisection and order changes are diagnostics only.
Contact redistributes mechanical load. There is no heat feedback or
continuum certification.

单次运行固定 0.5 N 面力、接触样点和位移网格。nodes 使用节点温升，
volume 和 refined 以 q 和 2q 阶高斯求积独立计算元热载荷。四面体在
较大 x 平面上有 r 个顶点时，归一化轴坐标的体积分布为 Beta(r,4−r)。
自由热应变为二次式，分别积分温升及其平方，再用常应变矩阵转成节点力。
一格时两端温度在 5 秒给出全杆 37.5 微应变，r=2 的体积分约 27.448 微应变。

对照 saved 和 bisected，二者都在各自时刻之间线性插温。用级数重新
求中点温升，保留偏差绝对值最大处的符号、位置及时刻。查看自由峰值、
冲量范围和逐段未决记录。范围仅按现有接触划分假设覆盖该插值历程。
加倍模态数、时间段数或积分阶次只用于诊断。接触会重新分配载荷，
未反馈到热方程，未认证连续域。
