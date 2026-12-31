"""Synthetic split-path cameras, finite aperture and a heated absorbing film."""
import json
import numpy as np
from os_photonics.finite_aperture import solve
from os_physics import examples, port_cameras


def build(padding=8):
    packet = solve(source="synthetic circular",plane=dict(ex=[[[1,0]]],ey=[[[0,1]]],
        field_unit_v_m=1e7,wavelength_nm=500,dx_nm=1000,dy_nm=1000),
        origin_nm=[0,0],target_origin_nm=[-700,-700],shape=[8,8],
        dx_nm=200,dy_nm=200,gap_nm=100000,subcells=10)
    case = examples.load("analysis/hot_backing")
    case["optics"].update(packet=packet,impedance_ohm=376.730313,
                          layers=[dict(n=1.5,k=.001,thickness_m=5e-6)])
    case["steps"][0]["power_factor"] = .5
    case["coupling"] = [dict(nodes=np.zeros((8,8),int).tolist(),dn_per_K=1e-4)]
    case["spatial"] = dict(lateral=dict(padding=4,tolerance=1e-13,max_rounds=150,slices=2))
    def arm(distance,fill,qe):
        source = dict(kind="CUSTOMER_STATEMENT",reference="Synthetic input only")
        return dict(distance_m=distance,padding=padding,detector=dict(
            pixel_pitch_mm=[.0004]*2,pixel_count=[8,8],fill_factor=fill,exposure_s=1e-9,
            quantum_efficiency=dict(source=source,rows=[dict(wavelength_nm=w,qe=qe) for w in (480,520)]),
            characterization=source,full_well_e=30000,read_noise_e=2,dark_current_e_per_s=10,
            gain_e_per_adu=1,bit_depth=14))
    return dict(case=case,reflected=arm(1e-6,.8,.6),transmitted=arm(3e-6,.95,.7))


if __name__=="__main__":
    for padding in (4,8,16):
        job = build(padding)
        result = port_cameras.solve(**job)
        json.dumps(result,allow_nan=False)
        for key,row in result["cameras"].items():
            spec = job[key]["detector"]
            power = row["response"]["totals"]["power_on_pixels_W"]
            electrons = np.sum(row["response"]["quantities"]["signal_electrons"]["values"])
            expected = power*spec["exposure_s"]*500e-9/(6.62607015e-34*299792458)
            np.testing.assert_allclose(electrons,expected*spec["quantum_efficiency"]["rows"][0]["qe"],rtol=1e-12)
            assert abs(row["port_difference_W"])<1e-16
            print(padding,key,row["emitted_W"],row["plane_W"],power,electrons)
