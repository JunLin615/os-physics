# How much can saved temperatures miss? / 插温漏差有多大？

Use the same [volume study](stop_volume.md) and fixed spatial quadrature.
安装本仓后，固定[体积分](stop_volume.md)与位移网格复算。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m benchmarks.stop_chord --steps 8 --order 8 > chord8.json
python -m benchmarks.stop_chord --steps 32 --order 8 > chord32.json
PYTHONPATH=.:tests python -Werror -m unittest test_stop_chord test_stop_volume test_stop_gradient test_stop_ramp
```

For this 1 K/s ramp the time derivative solves the heat equation with
unit boundary data and zero initial interior data. Comparison with zero
and then with a time translate makes the derivative nondecreasing.
The exact chord minus the temperature is therefore concave, zero at both
ends and bounded by twice its midpoint value (join the maximum to either
endpoint). For M retained odd modes the neglected absolute temperature
is at most 80 exp(−π²(2M+1)²t/40)/(π³(2M)²) K by integrating n⁻³
from 2M. The initial value is supplied exactly. Add the largest endpoint
tail and the midpoint tail before doubling, then the endpoint tail once
more for the stored chord.

Weight the pointwise bounds by the positive volume rule, multiply by
the maximum absolute expansion coefficient over the material range and
apply absolute cell sensitivities. For free projection errors d and
spring constants k, the total force error is bounded by
sqrt(sum k) sqrt(sum k d²). This follows by subtracting the two scaled
contact variational inequalities. The identity plus scaled positive
semidefinite compliance has minimum eigenvalue at least one, including
across active set changes. Integrate each interval bound and expand both
ends of the chord impulse range.

合成同步端温斜坡的时间导数满足热方程，边界为 1，内部初值为零。
用比较原理先与零、再与时间平移解比较，可知导数非减。弦减真实温升
是两端为零的凹函数，最大值不超过中点值的两倍。对奇模尾项取绝对值，
用上式估计。先给中点差加端点最大尾差和中点尾差，翻倍后再补一次
端点尾差。按正体积分权重、全材料范围最大膨胀系数绝对值、各元位移
灵敏度绝对值向前传播。弹簧刚度平方根缩放后，柔度半正定，接触变分
不等式相减得到上述合力差界，允许换支。逐段积分再扩大原冲量区间。

Inspect chord.intervals for unresolved signs and continuous_critical_gap_m
and continuous_impulse_N_s for the expanded ranges. Exact arithmetic
assumed. These bounds exclude spatial integration, mesh, roundoff and
thermal feedback errors. No measured data or continuum claim.
保留 chord.intervals 内未决符号。扩大后的间隙和冲量范围假设精确算术，
不含空间积分、网格、浮点和热反馈误差。无实测或连续域认证。
