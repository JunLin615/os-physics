"""Synthetic Photonics packet, independent shifted OS Optics round-trip series."""
import numpy as np
from os_photonics.finite_aperture import solve
from os_optics.optics.fields.propagation import angular_spectrum
from os_physics import examples, hot_etalon


def unpack(values):
    a = np.asarray(values)
    return a[...,0]+1j*a[...,1]


def main(vector_ports=False):
    packet = solve(source="synthetic circular",plane=dict(ex=[[[1,0]]],ey=[[[0,1]]],
        field_unit_v_m=1e7,wavelength_nm=500,dx_nm=1000,dy_nm=1000),
        origin_nm=[0,0],target_origin_nm=[-700,-700],shape=[8,8],
        dx_nm=200,dy_nm=200,gap_nm=100000,subcells=10)
    job = examples.load("analysis/hot_backing")
    job["optics"].update(packet=packet,impedance_ohm=376.730313,
                         layers=[dict(n=1.5,thickness_m=5e-6)])
    job["steps"][0]["power_factor"] = 0
    job["coupling"] = [dict(nodes=np.zeros((8,8),int).tolist())]
    law = dict(source="synthetic",axis_rad=0.,delta_n=.05 if vector_ports else 0.,slope_xy=[[.16,0],[0,-.16]])
    for padding in (2,4,8):
        job["spatial"] = dict(lateral=dict(padding=padding,tolerance=1e-13,
                                           max_rounds=150,slices=2,vector_ports=vector_ports,principal=[law]))
        response = hot_etalon.solve(**job)["final_unit_response"]
        plane = response["waves"]["forward"]["plane"]
        incident = unpack([plane["ex"],plane["ey"]])

        def travel(field,sign):
            start = padding*4-4
            for _ in range(4):
                full = [angular_spectrum(a,.0002,.0002,.0005,1.5,.00125,padding).field
                        for a in field]
                field = np.array([np.roll(full[0],sign,axis=1),np.roll(full[1],-sign,axis=0)])
                field = field[:,start:start+8,start:start+8]
            return field

        indices = np.array([1.5,1.5+law["delta_n"]])[:,None,None]
        rho = (indices-1)/(indices+1)
        tau = np.sqrt(1-rho**2)
        phase = np.exp(2j*np.pi*(indices-1.5)*10)
        forward = tau*incident
        reflected = -rho*incident
        transmitted = np.zeros_like(incident)
        for _ in range(14):
            exit_field = phase*travel(forward,1)
            transmitted += tau*exit_field
            back = phase*travel(rho*exit_field,-1)
            reflected += tau*back
            forward = rho*back
        errors = []
        for key,expected in (("reflected",reflected),("transmitted",transmitted)):
            actual = unpack(response[key+"_xy_V_m"])
            errors.append(float(np.max(abs(actual-expected))))
            np.testing.assert_allclose(actual,expected,rtol=1e-10,atol=1e-6)
        print(padding,response["transmitted_W"],response["imbalance_W"],errors)


if __name__ == "__main__":
    main()
    main(vector_ports=True)
