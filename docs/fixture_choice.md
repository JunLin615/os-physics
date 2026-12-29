# Screening a detector fixture · 探测器夹具筛选

After local installation use the [same finite plate](fixture_sign.md)
with 14 mm pad edge, 300.1 K top and the synthetic common underside
bath. The following commands run in the repository root.

```sh
export OPENBLAS_NUM_THREADS=1
python benchmarks/fixture_choice.py --tilt-limit-rad 2e-8 --force-limit-N .023
python benchmarks/fixture_patch.py --gap-nm 17.21 --bath-K 298.98 --uniform --emit |
    os-physics --analysis stop_bath - --fields compression_N,heat_W
python benchmarks/fixture_patch.py --plane 2 --layers 2 --scan-K .02
```

The first command checks 298.98, 299 and 299.02 K against each law
(uniform over the shoe or local pressure), on both one and two layers
with the original 10 × 2 footprint and integration depth one. Each
candidate retains all 12 observations. Zero-based indices identify
the smallest margins to the two independent limits. Tilt uses the
absolute value of (left − right) vertical displacement divided by
8 mm in the bench frame. Compression is the integral of pressure on
the 16 mm² stop. Equality meets a limit. A failed solve aborts the
screen. Change the gaps with `--gaps-nm`, bath offset in K with
`--error-K`, and resolution with `--plane`, `--layers` or `--depth`.

| Gap / 间隙 (nm) | Peak absolute tilt / 最大绝对倾角 (nrad) | Peak compression / 最大压力 (mN) | Meets samples / 样本满足 |
|---|---|---|---|
| 16.5 | 42.369 | 24.2521 | No / 否 |
| 17.23 | 18.017 | 22.9759 | Yes / 是 |
| 18.0 | 47.602 | 21.6565 | No / 否 |

Only 17.23 nm meets both illustrative limits on the initial grid set.
Its limiting tilt comes from warm local cooling on two layers and its
limiting force from cold uniform cooling on one. The force margin is
just 24.1 µN. Decreasing the model gap to 17.21 nm in that cold case
gives 23.0106 mN, exceeding the limit. Such a perturbation probes
sensitivity of the effective contact model. It has no demonstrated
manufacturing interpretation. In the third command, doubling in-plane
resolution at 17.23 nm on two layers increases the warm local tilt
from 18.017 to 19.151 nrad. The 1.134 nrad shift exceeds the remaining
0.849 nrad margin. It is not an error bound. The sampled tilt sign remains
unresolved. Withhold selection pending model calibration, tolerance
data and refinement. No interval guarantees, probabilities or tests
on real equipment.

安装后在仓库根目录复算。采用[有限夹具](fixture_sign.md)，右支座
边界 14 mm，顶温 300.1 K。第一条命令对每种间隙保留 12 组读数，
包含底面共用热浴 298.98、299、299.02 K，均匀与局部换热，面内
10 × 2、厚度一层与两层，积分细分一级。分别取台架坐标下左右探针
竖向位移差除以 8 mm 的绝对值及 16 mm² 限位面压力积分。两项最小
裕量的样本序号从零开始，等于门槛算满足，求解失败则中止。可调
间隙列表、热浴偏移、面内倍数、厚度层数和积分细分。

初始网格组仅 17.23 nm 同时满足假设的 20 nrad、23 mN 上限。倾角
由高浴温、局部换热、两层控制，限位力由低浴温、均匀换热、一层
控制。力裕量仅 24.1 µN，后一工况将等效间隙减至 17.21 nm 就达到
23.0106 mN，已经越限。该扰动仅用于检查模型敏感性，不能当作可实现的
制造公差。第三条命令在 17.23 nm、两层时将面内网格加密一倍，
高浴温局部倾角从 18.017 增至 19.151 nrad，变化量 1.134 nrad 已超过
剩余裕量 0.849 nrad，变化量不能作为误差上界。倾角方向仍未定，
需标定接触模型、补充公差数据和继续细化
再选型。均为合成样本，未给出区间保证、概率或实测结论。
