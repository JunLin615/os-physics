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
