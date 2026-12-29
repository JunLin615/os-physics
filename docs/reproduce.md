# Reproduce from a fresh checkout / 从新检出目录复算

In a Python 3.10+ virtual environment run the following from the repository
root. The optional meshio install enables VTK round-trip tests. Physics
requires NumPy and SciPy. After installation the examples run offline.

```sh
python -m pip install .
python -m pip install meshio
python -m unittest discover -s tests
python benchmarks/reproduce.py
python benchmarks/gradient.py
python benchmarks/settling.py
```

The installed check executes in a temporary directory without PYTHONPATH.
It compares every example through the console command and the Python API,
checks malformed input in a mixed batch, runs a four-case sensitivity study
and writes a temporary quadratic VTK file. It uses single-thread OpenBLAS
to check identical JSON in the same installation. Numerical values can vary
between platforms. Use the analytic tolerances in the tests across systems.

For the optional [cross-engine study](photonics.md), supply a compatible
Photonics checkout separately. Keep the revision, original input, dependency
versions, output and notes on assumptions together. Do not commit restricted
observations. All examples here are synthetic.

| Question | Independent check | Limits to revisit |
| --- | --- | --- |
| [Mount drift](monitor.md) | First-order exponential and symmetric heat cancellation | Effective conductance, time sampling and elastic supports |
| [Conduction](thermal.md) | Slab solution, conductivity integral and pulse energy | Material interval and spatial resolution |
| [Stress](refinement.md) | Zero-stress gradient and prescribed stress patch | Interpolation order and constraints |
| [Frame](frame.md) | Cantilever, gravity, restrained thermal strain | Shear, local stress concentrations |
| [Vibration](dynamic.md) | Oscillator transfer and transient step | Modal coverage and damping identification |
| [Contacts](joint.md) | Closed-form force and temperature balance | Unknown force law and possible multiple branches |
| [Field transfer](transfer.md) | Power and moment, rigid fit and signed sag | Sampling, reference frame and misses |
| [Film](../tests/test_film.py) | Equal-modulus bilayer and layer reversal | Independent residual process stress |

新建 Python 虚拟环境后在仓库根目录执行上方命令。meshio 仅用于 VTK 回读。
安装入口检查在临时目录中清除 PYTHONPATH，逐个比较命令行与 Python API
的完整结果，另测批处理错误、参数扫描与二次单元导出。跨平台复算应以
解析对照和容差为准。独立光学引擎仅在跨仓联算时需要。保留输入、代码提交、
依赖版本、结果及适用假设。材料与接触参数均为合成示例，不代表实测精度。
