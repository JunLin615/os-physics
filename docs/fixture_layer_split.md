# Thickness contributions at fixed front depth · 固定前沿深度分解厚度影响

Follow [front refinement](fixture_front_split.md) at the deeper front
(depth 3). Keep the P1 pulse, stations and in-plane meshes fixed. At
each damping and time resolution let A, B, C and D denote perturbed
minus baseline tilt for the original, thermal-only doubled, mechanical-only
doubled and jointly doubled layer counts. All four histories solve the
coupled problem. The thermal contrast B−A includes the mechanical response
to the changed heat mesh. Neither field is frozen.

接[前沿加密](fixture_front_split.md)，固定较深的前沿二分深度 3，
沿用 P1 脉冲、测站和面内网格。在每组阻尼和时间分辨率下，A、B、
C、D 表示原层数、仅热层加倍、仅力学层加倍和两者加倍的扰动减基线
倾角。四组都重新耦合求解，热层差 B−A 包含力学对热网格变化的响应，
未冻结任一场。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_fixture_layer_split test_fixture_front_split test_fixture_gate_width test_fixture_pulse_exposure test_fixture_damping_scan
d=$(mktemp -d)
for a in 0 635.18; do
  b=0
  if [ "$a" = 635.18 ]; then b=1.02558e-6; fi
  for s in 2 4; do
    for m in 1 2; do
      python -Werror -m benchmarks.fixture_pulse_exposure thermal_layers --counts 1 1 1 "$m" --depth 3 --substeps "$s" --window 5e-7 1.5e-6 --alpha-per-s "$a" --beta-s "$b" > "$d/$a-$s-$m.json"
    done
    python -Werror -m benchmarks.fixture_layer_split "$d/$a-$s-1.json" "$d/$a-$s-2.json" 4.9e-7 5.1e-7 9.9e-7 1.01e-6 --error-nrad 1e-10
  done
done
```

The same trigger (0.49–0.51 µs) and width (0.99–1.01 µs) apply to every
term in each contrast. Integrate the interaction D−B−C+A directly on the
saved linear-velocity interpolants. The table gives outward rounded
enclosures in 10⁻⁶ nrad before the assumed 10⁻¹⁰ nrad per-contrast radius.
The damped rows use α=635.18/s and β=1.02558 µs.

每个差值的各项共用触发 0.49–0.51 µs 和宽度 0.99–1.01 µs。
直接对存档线性速度插值的交互项 D−B−C+A 积分。下表为向外取整包络，
单位 10⁻⁶ nrad，尚未加入每项假设半径 10⁻¹⁰ nrad。阻尼组
α=635.18/s，β=1.02558 µs。

| Damping / 阻尼 | Steps / 步 | B−A | C−A | D−B−C+A | D−A |
|---|---:|---:|---:|---:|---:|
| Off / 无 | 4 | [9.09,9.64] | [−3.42,−3.22] | [9.77,10.36] | [15.63,16.59] |
| On / 有 | 4 | [−8.70,−8.19] | [−2.50,−2.35] | [7.92,8.41] | [−2.79,−2.62] |
| Off / 无 | 8 | [22.61,24.24] | [−2.17,−1.95] | [1.81,2.04] | [22.46,24.11] |
| On / 有 | 8 | [2.15,2.27] | [−1.95,−1.80] | [6.84,7.40] | [7.29,7.61] |
| Off / 无 | 16 | [33.48,36.83] | [−0.04,0.30] | [−11.82,−10.78] | [22.99,24.97] |
| On / 有 | 16 | [5.59,5.67] | [−1.92,−1.77] | [6.66,7.31] | [10.51,11.03] |

At four steps the thermal contrast alone reverses sign between damping
settings. At eight and sixteen steps it stays positive. At sixteen steps
the undamped mechanical contrast spans zero and the interaction reverses
sign between damping settings. In that undamped case changing mechanical
layers after thermal refinement gives [−11.86,−10.49] in the same units.
The assumed radius has no independent error proof. These synthetic contrasts
leave physical switching, absolute tilt at 20 nrad and continuum accuracy open.

四步时仅加密热层已能复现阻尼端点换号，八、十六步下两端均正。
十六步无阻尼时力学层差跨零，交互项则在两阻尼端点换号。此时若先加密
热层，再加密力学层，后者的变化为 [−11.86,−10.49]（同单位）。
假设半径无独立误差保证。合成差值未解决真实换支、20 nrad 绝对倾角
和连续体精度问题。
