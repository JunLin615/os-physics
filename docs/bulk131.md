# Matched parallel ports / 匹配平板双面传播

Use the [archived relay setup](relay131.md) and dual.json outside the
checkout. Leave a positive unfolded gap from the rear to the next pupil.
仓外沿用归档算例的 dual.json。给背面与下一光面保留正的展开间距。

~~~sh
python - <<'PY'
import json
j=json.load(open("dual.json"))
a,b=j["sheets"]
a.update(reflectance=0,matched_bulk=dict(index=1.5,reference_K=300,dn_dK=1e-5))
b["grid"]["frame"]["origin_nm"][2]+=20000000
j.update(iterations=5)
json.dump(j,open("bulk.json","w"))
PY
python -m os_physics.thermal_relay bulk.json --field-cache glass --revision v1 --source-rows 1 --block-rows 1 --receiver-rows 1 --solution-rows 64 > hot.json
python - <<'PY'
import json
r=json.load(open('hot.json'))
print(r['completed'],r['converged'],r['sheets'][0]['matched_bulk'])
print(r['detector']['samples'][0]['reading_rad'])
print([(s['absorbed_W'],s['thermal_mapping_error_W'],s['forward_W'],s['reverse_W']) for s in r['sheets']])
PY
~~~

Set matched_bulk only on a zero-reflectance sheet with rear_depth_m and
receiver_rows enabled. Surface loss and masks apply to incident waves on
their entrance skin. The ideal matched interior uses vacuum impedance
with wavelength divided by the effective index. The linear dn_dK in 1/K
multiplies the difference between the whole solid volume mean in K and
the law's reference_K. The mesh reference is added to the thermal cell
increments before applying this law. Use the model for homogeneous plates
only. Both directions use vector finite-aperture propagation, restoring
the external vacuum wavelength at exit. In the unfolded frame the rear
origin moves along positive u cross v by rear_depth_m, following the front
rigid pose. The material back skin follows the opposite sign convention
in [the CAD chart](relay130.md).

匹配片需零反射、给出厚度并启用接收分块。只在各自入射面计遮挡与表面吸收。
均匀匹配介质保持真空阻抗，用真空波长除以有效折射率计算双向有限孔径
矢量传播，出射时恢复真空波长。单元温升按体积加权再加热学参考温度，
与材料参考温度相减后乘以线性温度系数，修正 index。限均质整片。
展开光学坐标沿正法向延伸，与 CAD 材料面约定相反。背面随前面刚体运动。

In this synthetic run the two tolerances passed after four sweeps.
At 301.256916 K, n was 1.500012569. The forward port collected 16.0898 nW
from 89.4406 mW behind a **2 µm wide** aperture across 20 mm. The return
port collected 4.3975e-17 W. This severe truncation is intentional. Check
matched_bulk.forward_difference_W and reverse_difference_W for input
minus output including numerical and aperture errors. Neither enters
the heat load. Thermal mapping differences were below 5e-17 W. The fixed
probe read (0.0950593, 1.666555) µrad. No validation of real transmission,
Fresnel reflection, internal echoes, volume absorption, index gradients,
thermal thickness changes or exit-surface residual phase.

合成例四轮满足容差。20 mm 间距仅用 2 µm 宽窗口，刻意强截断。双向功率差
包含截断和数值误差，均不作热源。均温、折射率、功率与固定束读数见上。
未验证真实透射。未计菲涅耳反射、内部回波、体吸收、折射率梯度、热致
厚度变化或出射面残余相位。
