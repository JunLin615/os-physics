# Pad location through a heat cycle · 支承位置与热循环

After installation, compare two synthetic underside pads on a 40 × 20 × 5 mm
plate with the x=0 end clamped at 300 K. The pad spans the width and covers
x=10–20 mm (inner) or 30–40 mm (outer). Both have 50 kPa nominal preload,
friction 0.25 and a 300 K bath with pressure-dependent conductance. See
[case generator](../benchmarks/mounted.py) for all SI parameters and
[contact law](surface_contact.md) for limits.

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/mounted.py --pad inner --n 2 --increments 4
python benchmarks/mounted.py --pad outer --n 2 --increments 4
python benchmarks/mounted.py --emit | os-physics - --fields history/1/input_W,history/1/balance_W
```

Use --emit to save a complete surface_contact input for inspection or edits.
Start with a cold preload. Ramp absorbed power linearly to --watts (default
0.5 W) and back to zero in --increments steady steps per leg. The top
irradiance is proportional to x. A degree-two triangle rule integrates its
product with linear shape functions. The resulting centroid is at 2/3 length.
At 15 fixed top locations spaced 10 mm apart, fit the rigid transformation
from the preloaded cold geometry to each state. Report the rotated +z axis
tilt atan2(nx,nz) and peak-to-valley z residual after removing rigid motion.
The clamp defines the bench. Use these residuals only once with the pose.

| Pad | n | Peak K | Hot tilt µrad | Hot residual nm | Cooled tilt µrad |
| --- | ---: | ---: | ---: | ---: | ---: |
| inner | 2 | 309.808 | 0.822 | 122.1 | −0.315 |
| outer | 2 | 306.762 | −4.975 | 84.0 | −0.155 |
| inner | 4 | 310.525 | 0.207 | 139.6 | −0.703 |
| outer | 4 | 308.738 | −7.147 | 101.7 | −0.142 |

One increment each way, 48 n³ linear tetrahedra. At n=2, increasing to
four increments changes inner hot tilt by 0.0042 µrad. Spatial changes
are larger. The outer pad runs cooler but has larger absolute hot tilt
in these runs. Cooling restores 300 K while sliding can leave an offset.
Repeat with calibrated stiffness, friction, thermal paths and a finer
aperture sample before using this comparison. Neither local pressure nor
tilt has established mesh convergence. No transient storage or measurements.

左端固支恒温，底部内侧或外侧支承宽 10 mm，横跨板宽。先冷态预紧，再按
--increments 指定的每程步数将吸收功率增至 --watts 后降至零。上表面热流
正比于 x，二次积分规则保证线性形函数加权功率正确。以预紧后的冷态为基准，
在固定的 15 个顶面位置拟合刚体运动，记录法向绕 y 的倾角和扣除刚体运动的
z 残差峰谷值。使用 --emit 导出完整输入。表内每程一步，外侧方案峰温较低，
热态倾角绝对值较大。冷却至 300 K 后摩擦滑移仍可能留下偏移。网格影响明显，
倾角和局部压强尚未证实收敛。需加密采样、标定支承和热路径。全为合成稳态序列，
未考虑瞬态储热，无实测。

## Exposure · 曝光

Use the same plate, pressure-dependent joint and x-weighted footprint.
Add synthetic volumetric heat capacity 2 MJ/(m³ K) and lumped storage.
Start at 300 K. Preload in the dark for 1 s and reference the same 15
points to that state. Apply 0.5 W for 40 s, then cool for 40 s.
The solver clock includes preload. Report the trapezoidal mean of signed
tilt from 31 to 41 s, instantaneous value at 41 s and offset at 81 s.
The 10 s exposure assumes uniform time weight. These are mechanical
angles. Detector response and optical propagation require separate models.

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/pad_exposure.py
python benchmarks/pad_exposure.py --emit inner | os-physics - --fields history/8/time_s,history/8/input_W,history/8/imbalance_J,history/16/time_s
python -m unittest discover -s tests -p test_pad_exposure.py
```

At each n use 48 n³ tetrahedra. m is the number of steps per 40 s leg.
On a fine history, `alternate_samples_rad` drops every other sample
inside the exposure while retaining both endpoints. Subtract the coarse
exposure from that value to compare two integrators on the same sample
times. Subtract that value from the full fine exposure to isolate the
quadrature change. The sum is the observed refinement change.

For n=2 outer, changing m=16 to 32 shifts the mean by −0.01884 µrad,
of which −0.01846 comes from solving with finer steps and −0.00038
from sampling. Newton factorizations increase from 236 to 405. The
measurement window matters more here. At m=32, reporting only the last
hot instant shifts the mean by −0.25408 µrad.

采用同一受热板与压强相关热接触，体积热容 2 MJ/(m³ K)，初温 300 K。
暗态预紧 1 s 后取 15 点为基准，0.5 W 照射 40 s，断光冷却 40 s。
报告 31–41 s 的梯形积分平均倾角、41 s 和 81 s 瞬时倾角。每程 m 步，
每网格 48 n³ 个单元。细网格时程隔点采样并保留两端，与粗时间步结果相减
得到步长影响，再用全部细时间样本与隔点结果相减得到积分采样影响。
n=2 外侧支承从 16 到 32 步分别贡献 −0.01846 和 −0.00038 µrad，
牛顿分解次数从 236 增至 405。改用末瞬时值会偏离平均值 −0.25408 µrad。
此处只计算机械倾角，未加探测器响应与光学传播。

| n, m=16 | inner mean µrad | outer mean µrad | inner 41 s µrad | outer 41 s µrad | inner 81 s µrad | outer 81 s µrad |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.667 | −1.360 | 0.622 | −1.495 | −0.313 | −0.884 |
| 2 | 1.623 | −1.917 | 1.578 | −2.171 | −0.290 | −1.661 |
| 3 | 1.969 | −2.068 | 1.891 | −2.366 | −0.499 | −2.034 |
| 4 | 2.049 | −2.014 | 1.944 | −2.337 | −0.737 | −2.195 |

**Leave the exposure ranking unresolved.** Outer minus inner absolute
mean changes from +0.099 to −0.034 µrad on the last refinement while
the instantaneous hot comparison still favors inner. All cases absorb
20 J with step imbalance below 4e−12 J. At n=4 even the cooler outer
pad still reaches 302.15 K at 81 s. The offset includes incomplete
cooling. Do not attribute it all to slip.

For instrument selection, specify the actual exposure timing, readout
weights and allowable drift first. Compare [front and bulk refinement](surface_contact.md)
and [event timing](contact_pointing.md) separately. Check [support
compliance](spatial_budget.md) and [vary a bath independently](identify.md)
before fitting the same power cycle. Reserve a separate cycle with
synchronized pad temperatures and a bench-referenced angle for validation.
Verify relative motion at both sensors before attributing the signal to
the mount. Without those observations these runs cannot select hardware.

**曝光排序未定。** 表中 inner、outer 为内外支承。末次空间加密使平均倾角
绝对值的外减内从 +0.099 变到 −0.034 µrad，但照射结束瞬时仍以内侧较小。
每例吸收 20 J，单步不平衡小于 4e−12 J。n=4 时较冷的外侧方案在 81 s 仍有
302.15 K 峰温，偏移包含未冷透的影响，不能全归于滑移。

选型前应给出真实曝光时间、读数权重和容许漂移，分别核对接触分界、实体加密
与开离时刻。独立改变热浴并核对支承柔度，再标定功率循环。另留一次循环同步
观测支承温度与独立基准倾角，核对两感光面相对运动。当前无实测，不能据此定型。
