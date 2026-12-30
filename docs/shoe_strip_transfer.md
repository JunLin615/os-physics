# Two thermal bodies on a rocking path · 摇摆路径上的双体换热

Replay the last 1 ms of the #78 three-position elastic shoe calculation.
Start both temperature rises at zero. The 20 × 10 × 10 mm shoe uses one
subdivision per axis and linear tetrahedra. The 10 × 10 × 1 mm platen
uses linear triangles and a uniform through-thickness temperature. Both
use lumped storage, 1 MJ/(m³ K), 10 W/(m K) and insulated outer boundaries.

回放 #78 弹性垫块三个位置中最后 1 ms。两侧温升从零开始。20 × 10 × 10 mm
垫块各方向一格，线性四面体。10 × 10 × 1 mm 平板用线性三角形，厚度方向等温。
两侧均用集中热容，体热容 1 MJ/(m³ K)，导热率 10 W/(m K)，外边界绝热。

Each shoe quadrature point follows its interpolated relative displacement
in platen material coordinates, including the elastic component. Positive
pressure times area times 0.01 W/(K N) sets the conductance, including
during stick. Split at opening, entry and triangle crossings. Map both
temperature endpoints of each active segment to the enclosing time bin.
Exchange enters the two balances with opposite signs. Internal conduction
uses the end temperature. Split computed friction work equally and spread
each bin's platen share uniformly in active time. The frozen control fixes
only the platen sampling and deposition coordinates at ramp start.

每个垫块积分点按含弹性分量的相对位移在平板材料坐标中移动。正压力乘面积及
0.01 W/(K N) 得热导，黏着时也换热。按开离、进入和跨三角形切分。
接触子段端温用所属时间格的两端温度插值。两侧交换热量反号，体内导热用末温。
摩擦功各分一半，每格平板份额沿正压时段均匀沉积。冻结对照只锁定平板侧的
换热和沉积位置。未覆盖的热量与热导时间积分别保留。

```sh
export PYTHONPATH=.:tests OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Werror -m unittest test_shoe_strip_transfer test_shoe_strip_track test_track_exchange test_contact_track test_strip_pulse
python -Werror -m benchmarks.shoe_strip_transfer
```

| Time bins 时间格 | Shoe quadrature level 积分级 | Plate divisions 每边格数 | Moving shoe out 垫块净流出 (pJ) | Final plate nodal peak, moving minus frozen 末态板节点峰温差 (pK) |
| --- | --- | --- | --- | --- |
| 2 | 0 | 4 | −1.44235 | +18.171 |
| 4 | 0 | 4 | −1.15683 | +17.324 |
| 4 | 1 | 4 | −1.87272 | +4.368 |
| 4 | 0 | 8 | −1.50090 | −4.233 |

The peak difference changes sign with the platen mesh. Quadrature also
changes the friction work from 12.279 to 13.116 nJ. All eight paths
retain the original pairing violation. No missing exchange or deposition
was recorded at sampled points. The field does not feed back into the
motion, and power within each bin is approximate. These synthetic replay
results leave joint convergence and physical slip history unresolved.

峰温差随平板网格换号。积分加密也使摩擦功从 12.279 变为 13.116 nJ。
八组均保留原配对超限，采样点未报未覆盖换热或沉积。温度尚未反馈至运动，
格内热功率仍为近似。合成回放不能确认联合收敛或真实滑移历程。
