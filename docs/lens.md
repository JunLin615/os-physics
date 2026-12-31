# Lens temperature and retention / 镜片温度与限位

```sh
os-physics --run-example lens_heat --fields thermal/peak_K,thermal/balance_W,fields/stop_resultants,surfaces/front/sag_rms_m
```

Use thermal instead of delta_K. Source powers are distributed over actual
faceted area. A patch may be front or back, with optional suffix _clear,
_band or a zero-based sector like _0 on the band. Baths use the same labels.
Other assembly heat options include times_s, initial_K, capacity_J_m3K and
per-source power_scale by interval. The end state drives stress optics and
surface fits. The seat remains bonded. Optional pad_stops on front sectors
react only to +z displacement above gap_m, independently of dead loads
pad_forces_N. No thermal feedback from opening. Check active_area_range_m2
and refine subdivisions before interpreting partial contact.

thermal 和 delta_K 二选一。按实际三角面面积均布总功率，热源和热浴用
front、back 全面，或加 _clear 通光区、_band 外环、_0 等从零编号的外环扇区。
瞬态可传 assembly 的时间、初温、体积热容和各源逐区间倍率。末态用于应力
光学和面形拟合。背面座仍粘结，前面 pad_stops 只在 +z 位移超过间隙时
施压，与恒力独立。开离不影响传热。部分接触需检查面积上下界并细分。
合成例 0.23 W 输入，峰温约 305.85 K，零间隙挡块受力约 14.34 mN，
另一处 1 µm 间隙开离。平板稳态的独立基准为温升 q(1/h+z/k)。
