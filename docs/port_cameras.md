# Two finite cameras on a heated film / 热膜双端有限探测

Use OS Optics b13db29eb43cc641a0f6746c14c2733fd69b2b44 with Pydantic 2.
The optional example also reads OS Photonics
77600b9422bd424d27fc1cf8911e711563675eac. From an installed Physics environment

```sh
export PYTHONPATH="$OPTICS/src:$PHOTONICS:benchmarks"
python -B benchmarks/port_cameras.py
python -B -c 'import json,port_cameras;print(json.dumps(port_cameras.build()))' > job.json
python -B -m os_physics.port_cameras job.json > images.json
```

Pass a hot_etalon case without a return cavity and two arms, reflected
and transmitted. Each specifies distance_m from the nominal port,
integer padding and an OS Optics detector (mm, s). Fields use local
outgoing axes. Reflection already flips y and z. The last thermal
iterate is frozen over each exposure. Final power_factor scales intensity
once. The returned thermal record includes complex amplitudes at unit
drive. An internal cavity reflection is unavailable as a free output.

Each transverse component propagates with the OS Optics band-limited
angular spectrum in the surrounding medium. Sum squared magnitudes
over twice the wave impedance. Integrate as constant rectangular bins
on the padded grid. Read band_removed_W separately from outside_active_W
(pixel gaps and finite area). Inspect the detector response for missing
parameters, clipping, shot and read noise. These numbers concern the
represented field only. No vector high-angle correction, unknown light
outside the source aperture or additional collection optics are inferred.

合成例从 Photonics 有限孔径出发，吸收膜热迭代末态冻结，反射和透射
分别沿各自出射轴传播 1、3 µm。反射已翻转 y、z，勿再次翻转。光强只乘
一次末步功率倍率。对两个横向分量分别做限带角谱传播，按阻抗合成光强，
再由 Optics 对有限像素敏感区积分。输出区分限带损失、像素间隙和探测器
范围外功率。查看完整响应中的饱和、噪声及不可用量。未模拟额外收集镜组、
高角度矢量修正或腔内反射向外提取。

补零 4、8、16 倍时反射阵列收集约 5.21065、5.21346、5.21392 µW，
透射阵列约 68.3060、68.2373、68.2252 µW。1 ns 曝光、量子效率
0.6 和 0.7 均为合成输入。电子数另按光子能量核对。差异保留在
[#2619](https://github.com/JunLin615/os-physics/issues/2619)，未作实测。

## Count through shutter gaps / 跨热步曝光

```sh
python benchmarks/port_history.py > history.json
python -m os_physics.port_history history.json > readout.json
```

Python port_history.solve accepts the same case and arms plus ordered,
disjoint windows_s and a full rank calibration_rad_m mapping reflected
u,v then transmitted u,v to two angles. Include parity and magnification
in this user calibration. Accepted implicit fields are held over each
step. Optional arm poses start at time_s zero, holding center_uv_mm and
optional distance_m up to the next change, with parallel planes.
Shutters replace exposure_s. Pixel counts follow independent Poisson
arrivals with exponential collection delay tau_s (zero by default),
starting empty and running even between gates. Read noise enters once
per gate. Known mean dark charge is subtracted. Centroid covariance is
linearized in electrons before ADC. Dark or mean full-well frames
invalidate drift. shared_reference_rad2 is common to every pair of
later drift estimates. No inference of absolute pointing or calibration
accuracy. Refine both motion and thermal steps.

按接受步末场分段保持，两臂可分别平移及变距，局部轴的反射翻转由标定
矩阵处理。延迟收集模型在关光和快门间隙也推进，时间常数对应带宽
1/(2πτ)。每窗只读一次，独立散粒、暗电流和读噪声按质心一阶传播，
不含量化与低计数比值偏差。首窗作零位，后窗共用其协方差。合成例
特意降低量子效率避免饱和，第二窗关光仍有余响应，第三窗读数约
(−0.777, 0.378) µrad。须另核标定、步长和 #2619 补零差异。

### Tilt, counting trials and resuming / 倾斜、计数与续算

In port_history specify rotation_rad on an arm or a held pose, a right-hand
rotation vector about the array centre in its emitted port coordinates.
Distances refer to that centre. The full sampling grid must remain forward.
The retained OS Optics spectrum at the centre distance is evaluated at the
rotated samples using separable Fourier sums. parallel_W is measured before
tilt. plane_W includes the projected area cosine for near-axial light.
This scalar approximation neglects polarization mixing and angle-dependent
detector response. The spectrum is periodic across padded edges, with a
fixed band for all depths. Check padding, angular spread, grid pitch and
tilt convergence. Finite grids can gain or lose collected power (#2619).

Set finite_axes to true when the two calibration rows yield tangent slopes.
Each angle is atan(slope) before subtraction, with a first-order covariance.
Optional trials={"count":200,"seed":13,"bias_adu":30} draws Poisson signal
plus dark charge and independent Gaussian read noise, then rounds ADC codes.
Both arms use that pedestal. A full well or out-of-range rounded code
invalidates the frame. Net pixels retain signs after dark and bias subtraction.
A nonpositive total invalidates the centroid. Each draw reuses its own first
frame. Trial quantiles are marginal 2.5%, 50%, 97.5% conditional on usable
pairs. Inspect usable and per-arm clipped and nonpositive counts even
when the mean model reports ok. Memory scales with trials times pixels.

~~~sh
python benchmarks/port_history.py > job.json
python -m os_physics.port_history job.json --budget 1 > first.json
python -m os_physics.port_history job.json --budget 100 --previous first.json > next.json
~~~

预算按热外迭代计，未接受的热步不累计电子。每页 thermal 只含新增热步，
最后一页返回全窗计数与漂移。保留两臂各窗像素、延迟速率和光源轨迹，
内存随像素、窗数及轨迹长度增长。摘要用于检查误改。计数抽样在最后
一页执行，未建模坏点、相关读噪声和满阱溢出串扰。倾斜角按出射端
局部旋转矢量给出，按姿态节点保持。有限轴选项将双轴斜率分别取反正切，
仅限近轴传播。热步不收敛 #2752 及补零差异 #2619 保留。

### Continuous exposure and pixel output / 运动积分与像素输出

On either arm set motion_step_s to split at shutters, thermal and pose
knots, then use equal midpoint intervals no longer than this step.
Centres and distances interpolate linearly, rotation follows the shortest
arc. The final pose holds. With no step, poses remain left held.
The optional angular table below multiplies photoelectron rates after
geometric projection. Each ordinate can instead be a pixel matrix
(row, column). Use increasing angles from zero covering the incidence
of the nominal port axis. Values from zero to one attenuate QE.
Check step convergence especially when the propagation band changes.
No polarization or distribution of incidence angles is modeled.

~~~sh
python benchmarks/port_history.py > camera.json
python - <<'PY'
import json
j=json.load(open("camera.json"))
a=j["transmitted"]
a["poses"][1]["rotation_rad"]=[0,.02,0]
a.update(motion_step_s=.002,angular=dict(angle_rad=[0,.04],relative_qe=[1,.6]))
json.dump(j,open("moving.json","w"))
PY
python -m os_physics.port_history moving.json --pixels frames.jsonl > summary.json
~~~

Use a new JSONL path or pass pixel_sink(record) to solve. Each closed
window emits one record per arm keyed by index, in processing order.
Check for successful completion before using the prefix. Random
trials and restart can be combined. The summary omits traces and per-window
pixel arrays. Thermal steps, scalar gate summaries and final rates remain.
collected_e caps **mean** signal plus dark at full well and lost_e gives
the total excess. These diagnostics differ from mean clipped random
counts. Saturation still invalidates the centroid.

每臂可指定运动最大步长，按姿态、快门和热步切段后取中点，平移和距离
线性插值，旋转走短弧。角响应沿标称轴按弧度线性插值，可逐像素给定，
仅衰减量子效率。合成例末窗约 (−0.756,0.367) µrad。满阱按含暗电荷
的期望值削顶，超出量单列，饱和仍不取质心。新文件逐窗逐臂写出，
中断时仅为前缀。流式模式不保留轨迹及每窗像素阵列，支持试验抽样和
断点。可对热步与读数摘要分页。另核步长与补零误差。

With --pixels and --budget, use a fresh pixel path on **each** call.
Pass --previous the last successful summary. Concatenate thermal steps,
drift and each arm's exposures in page order. first_window indexes the
first returned shutter, possibly with zero shutters this page. The
checkpoint preserves lag, partial charge, random generator, reference
samples and covariance. Its size is independent of completed shutters.
Only commit the paired files after success. A failed page may have written
pixels. Discard that page before retrying. Keep the same inputs and runtime.

每页新建文件，成功后才接受该页像素与摘要。失败时丢弃当页，从上次成功
的摘要重试。按页拼接热步、各臂读数与漂移，first_window 从零计，可为空页。
断点保存延迟、未闭窗电荷、随机状态与参考样本。工况、模式和运行环境保持一致。

~~~sh
python -m os_physics.port_history moving.json --pixels a.jsonl --budget 1 > a.json
python -m os_physics.port_history moving.json --pixels b.jsonl --budget 100 --previous a.json > b.json
~~~

### Drive from disk / 外置热驱动

From the same port history example, use fresh page names.

~~~sh
python benchmarks/port_history.py > history.json
jq -c '.case.steps[]' history.json > heat.jsonl
jq 'del(.case.steps)' history.json > external.json
python -m os_physics.port_history external.json --heat-steps heat.jsonl --budget 100 --window-budget 1 --page h1.db > h1.out
python -m os_physics.port_history external.json --heat-steps heat.jsonl --budget 100 --window-budget 2 --previous-page h1.db --page h2.db > h2.out
~~~

Each line gives dt_s and optionally power_factor (default 1). Omit case.steps.
Each CLI invocation validates the entire schedule and builds a temporary
binary index. Camera and thermal restarts check the decoded double pairs.
Reuse one index in Python with `with shutters.heat_schedule(lines) as steps:`
and pass steps in the case. Keep positive durations resolvable on the
accumulated clock. The output and checkpoint still need space for a page
and current optical state.

每行一个热步，时长 dt_s 为正，非负功率倍率 power_factor 默认 1。
移除内嵌 steps。每次调用全扫并暂存双精度数对，热场和相机断点均核对
整份驱动。可与外置快门和姿态合用。合成三热步三曝光，第一页一窗，
第二页两窗后完成。仅搬出热驱动序列，仍需保留当前光场和输出页。
