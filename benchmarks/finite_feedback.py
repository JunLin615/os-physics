"""Optional read-only cross-engine check of the finite two-way propagator."""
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
    job["optics"].update(packet=packet,impedance_ohm=376.730313)
    job["spatial"].pop("backing")
    for link in job["coupling"]:
        link["nodes"] = np.zeros((8,8),int).tolist()
    cavity = job["spatial"]["cavity"]
    cavity.update(distance_m=5e-6)
    y,x = np.indices((8,8))-3.5
    mask = x*x+y*y<14
    for padding in (2,4,8):
        cavity["finite"] = dict(padding=padding,stack_mask=mask.tolist())
        result = hot_etalon.solve(**job)["final_unit_response"]
        plane = result["waves"]["forward"]["plane"]
        def unpack(pairs):
            a = np.asarray(pairs)
            return a[...,0]+1j*a[...,1]
        field = unpack([plane["ex"],plane["ey"]])
        reflection = unpack(result["reflection"])

        def leg(v):
            # Linear propagation on the same V/m scale, with mm distances.
            return np.array([angular_spectrum(a,.0002,.0002,.0005,1,.005,padding).field
                             for a in v])[:,4*padding-4:4*padding+4,4*padding-4:4*padding+4]

        # Sum individual returned beams instead of iterating the total field.
        beam = mask*leg(.8*field)
        reflected = -.6*field
        for _ in range(60):
            back = leg(reflection*beam)
            reflected += .8*back
            beam = mask*leg(.6*back)
        ledger = result["cavity"]
        difference = np.max(abs(reflected-unpack(ledger["reflected_xy_V_m"])))
        print(padding,ledger["reflected_W"],result["absorbed_W"],ledger["removed_W"],
              ledger["imbalance_W"],difference)
        np.testing.assert_allclose(reflected,unpack(ledger["reflected_xy_V_m"]),rtol=1e-10,atol=1e-7)


if __name__ == "__main__":
    main()
