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
