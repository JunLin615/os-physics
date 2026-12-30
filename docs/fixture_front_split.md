# Separate contact-front and layer changes · 分离接触前沿和厚度层变化

In the synthetic #67 pulse, `coupled_layers` increases the active-front
bisection depth and doubles both thermal and mechanical layer counts.
Repeat `front_depth` at the same damping. At each time resolution let A
be the original perturbed-minus-baseline tilt, B its deeper-front version
and C the jointly refined version. Compare B−A, C−B and C−A directly
under the same trigger and exposure duration. C−B includes any interaction
with the deeper front. This order gives one conditional decomposition.

#67 合成热脉冲的联合细化同时增加接触前沿二分深度，并把热、力学厚度层数加倍。
同一阻尼下另算仅增加前沿深度的一组。每档时间分辨率下，A 表示原始脉冲扰动减去
未扰动的倾角，B 表示仅加深前沿，C 表示联合细化。逐一对 B−A、C−B、C−A
作同触发同宽度积分。第二项包含与前沿细化的交互，分解依赖操作顺序。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_fixture_front_split test_fixture_damping_scan test_fixture_pulse_exposure test_fixture_gate_width
d=$(mktemp -d)
for a in 0 635.18; do
  b=0
  if [ "$a" = 635.18 ]; then b=1.02558e-6; fi
  for axis in front_depth coupled_layers; do
    python -Werror -m benchmarks.fixture_pulse_exposure "$axis" --substeps 2 --window 5e-7 1.5e-6 --alpha-per-s "$a" --beta-s "$b" > "$d/$axis.$a.json"
  done
  python -Werror -m benchmarks.fixture_front_split "$d/front_depth.$a.json" "$d/coupled_layers.$a.json" 4.9e-7 5.1e-7 9.9e-7 1.01e-6 20 --error-nrad 1e-10
done
```

The last positional argument is the absolute contrast threshold in nrad.
The illustrative 10⁻¹⁰ nrad error radius applies to each difference.
Only strict inequalities over the whole box determine sign or threshold
status. The envelopes apply to saved linear-velocity interpolation.
The assumed radius has no independent trajectory error proof.

末位参数给出差值绝对值阈值（nrad）。示例为每个差值假设 10⁻¹⁰ nrad 误差半径。
符号及阈值仅按整个时钟盒上的严格不等式判断。包络适用于所存线性速度插值。
该假设半径尚无独立轨迹误差证明。即使差值低于 20 nrad，真实倾角、物理换支
和连续体误差仍未决。

## Synthetic results · 合成结果

Enclosures for C−B before adding the assumed error, rounded outward.
C−B 插值包络向外取整，尚未加假设误差。单位为 10⁻⁶ nrad。

| Rayleigh α (1/s), β (s) | 4 steps 总四步 | 8 steps 总八步 |
| --- | --- | --- |
| 0, 0 | [15.639, 16.581] | [22.466, 24.109] |
| 635.18, 1.02558e−6 | [−2.781, −2.622] | [7.297, 7.606] |

B−A remains below 5.13×10⁻¹³ nrad in magnitude, leaving its sign unresolved
under the assumed error. The damping endpoints have opposite C−B signs
only at four steps. No physical branch switch or continuum 20 nrad
decision follows from these sampled contrast bounds.

B−A 的绝对值小于 5.13×10⁻¹³ nrad，计入假设误差后符号未决。
两阻尼端点的 C−B 仅在四步下异号。这里未独立改变面内网格、热层和力学层。
