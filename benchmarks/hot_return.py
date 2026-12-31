"""Optional synthetic interop using OS Photonics and OS Optics. See docs/lens_cavity.md."""
import numpy as np
from os_photonics.finite_aperture import solve
from os_optics.optics.fields.propagation import angular_spectrum
from os_physics import aperture_waves, examples, photothermal_return


def main():
    packet = solve(source="synthetic circular", plane=dict(ex=[[[1,0]]],ey=[[[0,1]]],
        field_unit_v_m=1e7,wavelength_nm=500,dx_nm=1000,dy_nm=1000),
        origin_nm=[0,0],target_origin_nm=[-700,-700],shape=[8,8],
        dx_nm=200,dy_nm=200,gap_nm=100000,subcells=10)
    z = 376.730313
    waves = aperture_waves.solve(packet, impedance_ohm=z)
    job = examples.load("analysis/mirror_transient")
    del job["launches"]
    result = photothermal_return.solve(waves["forward"], job, [.002,.001,-.000101])
    row = result["thermal"]["steps"][0]
    reflected = result["reflected"]
    print(waves["reverse"]["signed_W"], result["launch_W"], row["absorbed_J"],
          result["truncated_W"], reflected["mapped"], reflected["phase_rad"][0][0])
    plane = reflected["request"]["plane"]
    x,y = (plane[k]*1e-6 for k in ("dx_nm","dy_nm"))

    def propagate(plane, gap, padding):
        fields = []
        for key in ("ex","ey"):
            a = np.asarray(plane[key])
            # Peak E in V/m to scalar sqrt(W/mm²) in a nonmagnetic medium.
            field = (a[...,0]+1j*a[...,1])/(1e3*np.sqrt(2*z))
            out = angular_spectrum(field,x,y,plane["wavelength_nm"]*1e-6,plane["n"],gap,padding)
            fields.append(out.field*1e3*np.sqrt(2*z))
        # Fixed square aperture and flat x-polarized local oscillator.
        select = np.ix_(abs(out.y)<.0008,abs(out.x)<.0008)
        signal = np.array([e[select] for e in fields])
        mode = np.zeros_like(signal)
        mode[0] = 1
        return out.band_sine,photothermal_return.receive(
            signal,mode,dx_m=x*.001,dy_m=y*.001,impedance_ohm=z)

    for padding in (2,4,8):
        print(padding,*propagate(plane,.005,padding))

    # Separate plane-parallel alternative on the same input packet.
    from os_physics import etalon
    slab = dict(source="synthetic parallel windows",
                layers=[dict(n=1.5,k=.001,thickness_m=5e-6),dict(n=1,thickness_m=125e-9),
                        dict(n=1.6,k=.002,thickness_m=3e-6)])
    slab.update(packet=packet, impedance_ohm=z)
    model = etalon.solve(**slab)
    print("normal stack", {k:v for k,v in model.items() if k.endswith("_W")})
    for padding in (2,4,8):
        print("stack return",padding,*propagate(model["reflected"]["request"]["plane"],.005,padding))

    mode = dict(ex=np.tile([1.,0.], (8,8,1)), ey=np.zeros((8,8,2)))
    # Independent local columns with lateral thermal links, common rear datum.
    from os_physics import hot_etalon
    nodes = np.arange(64).reshape(8,8)
    links = [[i,i+d,1e-5] for i in range(64) for d in (1,8)
             if i+d<64 and (d==8 or i%8!=7)]
    hot = hot_etalon.solve(optics=slab,reference_K=300,spatial={},
        network=dict(initial_K=[300]*64,capacity_J_K=[1e-8]*64,links=links),
        coupling=[dict(nodes=nodes.tolist(),dn_per_K=1e-4,alpha_z_per_K=1e-5)]*3,
        steps=[dict(dt_s=.01)]*2,tolerance_K=1e-8,max_iterations=30)
    last = hot["steps"][-1]
    print("hot",hot["absorbed_J"],min(last["temperature_K"]),max(last["temperature_K"]),
          np.min(last["front_m"]),last["imbalance_W"])
    for label,source in (("mirror",reflected),("hot",hot["final_unit_response"]["reflected"])):
        split = photothermal_return.split_return(source, {
            name: dict(mode=mode, jones=np.stack((np.eye(2)/np.sqrt(2), np.zeros((2,2))),axis=-1))
            for name in ("short","long")}, impedance_ohm=z)
        print(label,"split",split["available_W"],split["unrouted_W"])
        for padding in (2,4,8):
            amplitudes = []
            for name,gap in (("short",.005),("long",.00525)):
                plane = split["ports"][name]["request"]["plane"]
                _, receiver = propagate(plane,gap,padding)
                amplitudes.append(complex(*receiver["amplitude_sqrt_W"]))
            print(label,"split propagated",padding,amplitudes,
                  photothermal_return.combine(amplitudes,np.array([[1,1],[1,-1]])/np.sqrt(2)))


if __name__ == "__main__":
    main()
