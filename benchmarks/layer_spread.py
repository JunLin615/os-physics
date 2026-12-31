"""Optional Photonics packet and independent OS Optics half steps (mm)."""
import numpy as np
from os_photonics.finite_aperture import solve
from os_optics.optics.fields.propagation import angular_spectrum
from os_physics import examples, hot_etalon


def main():
    packet = solve(source="synthetic circular",plane=dict(ex=[[[1,0]]],ey=[[[0,1]]],
        field_unit_v_m=1e7,wavelength_nm=500,dx_nm=1000,dy_nm=1000),
        origin_nm=[0,0],target_origin_nm=[-700,-700],shape=[8,8],
        dx_nm=200,dy_nm=200,gap_nm=100000,subcells=10)
    job = examples.load("analysis/hot_backing")
    job["optics"].update(packet=packet,impedance_ohm=376.730313,
                         layers=[dict(n=1,thickness_m=5e-6)])
    job["coupling"] = [dict(nodes=np.zeros((8,8),int).tolist())]
    for padding in (2,4,8):
        job["spatial"] = dict(lateral=dict(padding=padding,tolerance=1e-12,max_rounds=50))
        response = hot_etalon.solve(**job)["final_unit_response"]
        plane = response["waves"]["forward"]["plane"]
        def unpack(values):
            a = np.asarray(values)
            return a[...,0]+1j*a[...,1]
        field = unpack([plane["ex"],plane["ey"]])
        for _ in range(2):
            field = np.array([angular_spectrum(a,.0002,.0002,.0005,1,.0025,padding).field
                              for a in field])[:,4*padding-4:4*padding+4,4*padding-4:4*padding+4]
        out = unpack(response["transmitted_xy_V_m"])
        print(padding,response["transmitted_W"],response["removed_W"],
              response["imbalance_W"],np.max(abs(field-out)))
        np.testing.assert_allclose(field,out,rtol=1e-10,atol=1e-7)


if __name__ == "__main__":
    main()
