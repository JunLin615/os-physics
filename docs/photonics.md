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
