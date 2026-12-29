# Beam to heat / 光束到热源

With OS Physics installed, run from its checkout. The optional first
command uses a separate read-only OS Photonics checkout and Node.
The verified [Photonics revision](https://github.com/JunLin615/os-photonics/tree/5e0d0d3a733a1bc69dbb1a4739cb42f4144f4efa)
ran with Node 24.22.3. No optical engine is needed to rerun saved output.

```sh
node ../os-photonics/os_photonics/cli.cjs < studies/beam.json > beam-result.json
os-physics --beam beam-result.json examples/assembly.json --fields temperature_K,balance_W,projection
```

Use `--beam -` for a pipeline. Python callers use
`os_physics.solve(os_physics.photonics.with_beam(case, calculation))`
after importing the submodule. This replaces absorption, retains beam
inputs in metadata, checks band coverage and watt ledgers (default 1e-10 W),
and checks centroid agreement (1 nm). Python callers can change tolerance_W
and tolerance_m. Assembly checks projection separately. Use identical bench
axes and origins, here +z into the material, +x along the point separation,
right-handed axes. Absorption in the finite film is collapsed to z = 0.

This synthetic 532 nm beam has 1 W incident. Reflection, transmission and
finite-film absorption are 0.130179, 0.484981 and 0.384840 W. Both points
are covered with zero projection distance. The absorption centroid is
x = 0.797678 mm. The one-cell balance check gives 341.509 K at node 1.
Do not use point-source temperatures to size hardware. See [assembly](assembly.md).

本仓目录下先用独立 Photonics 检出目录生成结果，也可直接读保存的结果。
--beam 替换装配输入中的吸收功率，核对各波段覆盖、功率收支与质心。右手
bench 坐标共同原点，+z 指向材料内部，+x 沿两点连线。薄膜吸收压缩到表面。
合成输入 1 W 中约 0.384840 W 被膜层吸收，两点均完全覆盖。此单元只检验
接口和功率守恒，点热源温度不能用于设备选型。

## Steady optical feedback / 稳态光热反馈

The optional `os_physics.feedback.iterate` accepts a batch optical callback.
With [Photonics 5f10640](https://github.com/JunLin615/os-photonics/tree/5f106407b2d78f96c9f4c89e22535d6ca9d3f9a0)
available on PYTHONPATH and Physics installed, run

```sh
python -m os_physics.feedback examples/assembly.json studies/beam.json studies/feedback.json
python benchmarks/feedback.py
```

Each ray uses one local film temperature. The complex index [n,k] changes
linearly from reference_K with user-supplied dn_per_K and dk_per_K within
range_K. Each step checks optical power, solves steady thermal and static
fields, samples the surface and relaxes temperatures. trace reports the
unrelaxed maximum temperature difference and thermal watt balance.
Lack of convergence, missing coverage and out-of-range temperatures fail.
The default stopping tolerance is 1e-7 K. Test other initial conditions and
refinement before extrapolating. No guarantee of uniqueness. The patch
locations, normals, layer thicknesses and beam directions remain fixed.
There is no lateral optical coupling between patches.

The second command fixes the z datum at the sink and the two off-axis face
vertices. It uses quadratic mechanics and a separate normal-incidence 600 nm
probe. Synthetic absorption changes from 0.384840 to 0.420602 W. The first
sample moves −0.351716 µm along z, giving an unwrapped −7.36632 rad reflection
phase contribution checked against 4π dz/λ. These point-load numbers are
for interface verification only. The single-cell restraint choice matters.

可选模块按每个采样点的温度更新复折射率 [n,k]，系数限给定温区内使用。
每步先核对光功率，再求稳态导热、热弹性位移和表面温度。松弛迭代默认
要求更新前最大温差不超过 1e-7 K。未收敛或超出温区时终止。固定照明位置、
法线、入射方向和膜厚，未考虑横向光学耦合或多解。第二条命令改变位移约束并
用二次单元计算另一束 600 nm 探针的反射相移。首点 z 位移约 −0.352 µm，
对应未折叠相移约 −7.37 rad。单元点载仅用于接口测试，全部为合成输入。
