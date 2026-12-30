# Three clocks on a rocking shoe · 摇摆垫块的三种步长

Use the [two-body problem](shoe_strip_transfer.md), with the platen
initially 10 K warmer. Subdivide only the last 1 ms. Hold force level 1,
heat level 0, one division per shoe axis and four per platen edge.
Both shift and rotation vary linearly. The counts below are totals for
the 1 ms, whereas the Python arguments are nested counts.

沿用[双体问题](shoe_strip_transfer.md)，平板初温高 10 K。仅细分最后
1 ms，力积分一级、热积分零级、垫块各方向一格、板每边四格。平移和转动
均线性变化。下表列 1 ms 内总数，Python 参数则逐层给出。

* M = steps. Rebalance every mechanical endpoint with its own thermal
  strain and the full preceding friction history. Reconstruct the prefix
  from the two cold states at each iteration.
* B = M × bins. Pass both nodal temperature vectors between segments.
  Solve storage and conduction once per thermal bin.
* C = B × chords. Within each bin split the plastic path into chords.
  Transfer each chord's friction loss at uniform active power. Interpolate
  both temperature fields from bin endpoints for exchange.

每轮从两个冷态重建历史，在 M 个力学末端分别用当地温升与完整摩擦历史
求平衡。每力学段含 bins 个热格，两体节点温度均跨段传递，共 B 格。
每热格再分 chords 条塑性路径弦段，共 C 条。各弦段按正压时长均匀
分配本段耗散，换热使用热格两端温场插值。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_shoe_strip_path test_shoe_strip_feedback test_shoe_strip_balance test_shoe_strip_transfer test_strip_pulse test_strip_ramp test_shoe_strip_track test_track_exchange test_contact_track
python -Werror -m benchmarks.shoe_strip_path
```

| M | B | C | Shoe out 垫块流出 (µJ) | Work 摩擦功 (nJ) | ΔFx (mN) | ΔWork (pJ) |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 2 | 4 | −226.482561 | 12.265585 | −2.132568 | −13.035950 |
| 2 | 2 | 4 | −233.929229 | 13.413805 | −2.202224 | −15.777166 |
| 2 | 4 | 4 | −233.930107 | 13.413804 | −2.202263 | −15.778345 |
| 2 | 4 | 8 | −233.930107 | 13.413804 | −2.202263 | −15.778345 |
| 4 | 4 | 4 | −235.726621 | 13.785903 | −2.219061 | −16.949234 |

Δ subtracts the first iteration without thermal strain on that same
schedule. Inspect trace for the maximum shoe temperature update over
all endpoints and segments for the final iterate's histories. The five
synthetic runs reached 1e−12 K in four evaluations and all exceeded the
original pairing limit. With four thermal bins and four chords, two extra
mechanical equilibria change work by 0.3721 nJ. This also changes the
spatial integration pieces split by the pressure history. Agreement at
printed precision under chord subdivision does not settle that error.
No uniqueness, continuous convergence or measured accuracy is implied.

Δ 为同一时程末轮减不计热应变的首轮。trace 记录所有垫块末端中最大的
温度更新，segments 保留末轮分段历程。五组合成计算均四轮达到 1e−12 K，
均超原配对限制。固定四热格四弦段，增加两次力学平衡使功改变 0.3721 nJ。
压力历史改变也会改变空间积分分块。弦段加密在表内精度下吻合仍不能消除
此项误差。未确认唯一性、连续收敛或实测精度。

## Do the effects cancel? · 两种影响是否抵消？

Keep B=C=2 and take the union of the pressure zero lines from the
initial mechanical solves for M=1 and 2. Use its fixed quadrature
throughout the **thermal** iterations and the following diagnostic.
The mechanical traction rule still clips to each current front.
A warm front may move inside a fixed piece.

固定 B=C=2。取 M=1、2 初次力学解所有零压线的并集，固定分块及积分点用于
整个**热**迭代和下述诊断。力学牵引仍按当下前沿切分，热态前沿可能穿过
固定分块内部。

Cross the first (cold) and last (live) pressure and tangential trial
histories, rebuilding shear memory, friction and both thermal fields.
Pressure alone uses live pressure and cold motion. Motion alone uses
the other mixed pair. Subtract cold/cold for both. Interaction is the
remaining difference to live/live. Mixed cases are replays outside
mechanical equilibrium. Normal impulse integrates positive pressure on
the thermal rule. Slip is the sum of active plastic chord lengths
averaged over the whole 100 mm² face.

交叉首轮冷态与末轮反馈的压力及切向试算历程，重新计算剪切记忆、摩擦和
双体温场。仅换压力、仅换运动都相对首轮做差，交互项为解释末轮变化的余项。
混合回放不满足力学平衡。法向冲量按热积分点累加正压，滑移为正压段塑性
弦长之和在整个 100 mm² 面上的平均值。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_shoe_strip_cross
python -Werror -m benchmarks.shoe_strip_cross
python -Werror - <<'PY'
import json
from benchmarks.shoe_strip_cross import compare
for kw in (dict(level=1), dict(share=0.), dict(share=1.)):
    print(json.dumps(compare(**kw), allow_nan=False))
PY
```

Equal split, first four changes in pJ / 平分摩擦热，四项功差单位 pJ。

| M | Heat level 热级 | Pressure 压力 | Motion 运动 | Interaction 交互 | Total 总差 | Live work 末轮功 (nJ) |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 0 | +6.291 | −7.099 | −0.006 | −0.814 | 13.721 |
| 2 | 0 | +6.603 | −7.480 | −0.006 | −0.884 | 14.350 |
| 1 | 1 | +4.700 | −8.012 | −0.006 | −3.319 | 13.516 |
| 2 | 1 | +4.927 | −8.531 | −0.007 | −3.611 | 14.305 |

At M=2 and level 0, feedback adds 1.159 µN s of normal impulse and
reduces mean slip by 1.696 pm. Moving the shoe fraction of friction heat
from zero to one changes final shoe storage from 233.98454 to 233.99889 µJ.
Thermal quadrature alone shifts the work difference more than this split
change shifts the work difference. The original pairing limit is still
exceeded. These synthetic controls leave the spatial error unresolved.

M=2、热零级，反馈使法向冲量增加 1.159 µN s，平均滑移减少 1.696 pm。
垫块摩擦热份额从零到一，垫块末储能从 233.98454 增至 233.99889 µJ。
单改热积分对功差的影响大于上述份额变化对功差的影响。原配对仍超限，
合成对照未解决空间误差。

## Does moving force quadrature change the decision? · 移动力学积分点会改变判断吗？

Keep M=B=C=2, 50% friction heat per body and the above cold thermal
partition generated at force level 1. Use that partition also for shear
only, then for both shear and pressure. Each material point commits
shear memory only after equilibrium. Open points reset their traction
and re-entry uses only the post-entry increment. The dynamic control
reconstructs memory on the current clipped triangles. All three share
the continuous Coulomb return law. Where the normal rule is fixed,
compare its positive resultant to exact clipping at the same displacement.

固定 M=B=C=2、摩擦热各半、上述由力一级生成的冷态热积分分块。
先只将切向力积分固定于同一分块，再固定法向力积分。材料点达到平衡后
才更新剪切历史，开离清零，重入仅计接触后的增量。动态组在当前裁切三角形
上重建历史。三者共用连续库仑返回律。固定法向积分后，用相同位移下的
精确裁切对照正压合力。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:tests
python -Werror -m unittest test_shoe_strip_traction
python -Werror -m benchmarks.shoe_strip_traction
python -Werror -c 'import json; from benchmarks.shoe_strip_traction import audit; print(json.dumps(audit(force_level=1, level=1), allow_nan=False))'
```

Changes from thermal feedback / 温度反馈造成的变化

| Force 力级 | Heat 热级 | Dynamic 动态 ΔW (pJ) | Fixed shear 固定切向 ΔW (pJ) | Fixed both 双固定 ΔW (pJ) | Fixed both 双固定 Δslip (pm) |
| --- | --- | --- | --- | --- | --- |
| 0 | 0 | −1.1502 | −0.6972 | −0.6971 | −1.651 |
| 1 | 0 | −0.8835 | −0.7404 | −0.7403 | −1.666 |
| 1 | 1 | −3.6110 | −3.4297 | −3.4296 | −1.792 |

Use work_limit_J to compare absolute changes with a study input. At
the illustrative 1 pJ limit the coarse decision depends on the shear
rule. All three fall below it after force refinement and exceed it after
additional thermal refinement. The fully fixed normal force error at
the last endpoint is −0.44, −0.18 and −0.18 µN respectively, with 168,
672 and 672 fixed points. These are sampled differences on a synthetic
model with the original pairing violation. Slip chords change even at
fixed points. The ranges exclude unresolved iterations and provide no
continuum error bound or support choice.

work_limit_J 可调整功差绝对值门槛。示例 1 pJ 下，粗档判定依赖切向积分法，
加密力学后三者均低于门槛，再加密热学均高于门槛。双固定三组末态正压合力
误差分别约 −0.44、−0.18、−0.18 µN，固定点数 168、672、672。
合成模型仍有原配对超限，固定积分点后滑移弦长也有变化。范围仅含迭代
收敛的采样结果，不能界定连续域误差或据此选型。

[Elastic platen and a soft support retry · 弹性平板与软支承重试](shoe_strip_compliance.md)
