"""First-interface reflection of the same field used for volumetric lens heating."""
import numpy as np

from . import instrument, return_wave


def solve(forward, transient, translation_m, *, step=0):
    """Trace incident power, then reflect the complex input from the hot P1 entrance."""
    lens = transient["lens"]
    ref = lens["refraction"]
    if (lens.get("order", 1) != 1 or not ref.get("reflections") or
            lens["curvature_per_m"][0] != 0 or type(step) is not int or
            not 0 <= step < len(transient["times_s"])-1):
        raise ValueError("select a transient step with a flat reflecting P1 entrance")
    if "launches" in transient:
        raise ValueError("remove launches, supplied by the forward plane")
    scale = transient.get("launch_scale")
    power = 1. if scale is None else scale[step]
    spot = instrument.aperture_spot(lens, forward, translation_m=translation_m, frame=lens["frame"])
    fields = instrument.mirror_transient(**dict(transient, lens=spot["lens"], launches=spot["launches"]))
    end = fields["steps"][step]
    glass = end["lens"]
    n0, n1 = forward["plane"]["n"], ref["index"]
    r = (n0-n1)/(n0+n1)
    # Multiplying the launched powers by s multiplies the phasors by sqrt(s).
    plane = dict(forward["plane"])
    for key in ("ex", "ey"):
        plane[key] = (np.sqrt(power)*np.asarray(plane[key])).tolist()
    beam = dict(forward, plane=plane, flux_z_W_m2=(power*np.asarray(forward["flux_z_W_m2"])).tolist())
    reflected = return_wave.solve(
        beam, glass["case"]["nodes_m"], glass["surfaces"]["back"]["triangles"],
        glass["fields"]["displacement_m"], frame=glass["frame"], translation_m=translation_m,
        reflection=[float(r), 0.], source=ref["source"])
    return dict(thermal=fields, step=step, time_s=end["time_s"], reflected=reflected,
                launch_W=power*spot["launch_W"], reflection=float(r),
                truncated_W=sum(b["truncated"]["power_W"] for b in end["budgets"]))


def receive(signal, mode, *, dx_m, dy_m, impedance_ohm):
    """Scalar normal-incidence power projection on one sampled vector mode."""
    e, ref = map(lambda a: np.asarray(a, complex), (signal, mode))
    if (e.ndim != 3 or e.shape[0] != 2 or ref.shape != e.shape or
            not all(0 < x < np.inf for x in (dx_m, dy_m, impedance_ohm)) or
            not np.isfinite(e).all() or not np.isfinite(ref).all() or not np.linalg.norm(ref)):
        raise ValueError("match finite (2,y,x) complex fields with nonzero mode and positive scales")
    factor = dx_m*dy_m/(2*impedance_ohm)
    amplitude = np.sqrt(factor)*np.vdot(ref, e)/np.linalg.norm(ref)
    return dict(amplitude_sqrt_W=[float(amplitude.real), float(amplitude.imag)],
                collected_W=float(abs(amplitude)**2), window_W=float(factor*np.vdot(e,e).real))


def coherent_return(packet, transient, translation_m, mode, *, impedance_ohm=None, step=0):
    """Resolve one saved incident plane and project its hot reflection on the return plane."""
    from . import aperture_waves
    waves = aperture_waves.solve(packet,impedance_ohm=impedance_ohm)
    result = solve(waves["forward"],transient,translation_m,step=step)
    plane = result["reflected"]["request"]["plane"]

    def phasors(field):
        a = np.asarray([field["ex"],field["ey"]],float)
        if a.ndim != 4 or a.shape[-1] != 2:
            raise ValueError("use [real, imaginary] pairs for both mode components")
        return a[...,0]+1j*a[...,1]

    projected = receive(phasors(plane),phasors(mode),dx_m=plane["dx_nm"]*1e-9,
                        dy_m=plane["dy_nm"]*1e-9,impedance_ohm=waves["impedance_ohm"])
    return dict(result,waves=waves,receiver=projected)


def _complex_pairs(data):
    a = np.asarray(data, float)
    if a.ndim < 1 or a.shape[-1] != 2 or not np.isfinite(a).all():
        raise ValueError("give finite [real, imaginary] pairs")
    return a[..., 0]+1j*a[..., 1]


def combine(amplitudes, matrix):
    """Coherently mix projected single-mode amplitudes in explicit input order."""
    a = np.asarray(amplitudes, complex)
    m = np.asarray(matrix, complex)
    if (a.ndim != 1 or m.ndim != 2 or m.shape[1] != len(a) or not m.size
            or not np.isfinite(a).all() or not np.isfinite(m).all()
            or np.linalg.norm(m, 2) > 1+1e-12):
        raise ValueError("supply finite amplitudes and a passive mixing matrix")
    out = m @ a
    return dict(amplitude_sqrt_W=np.stack((out.real, out.imag), axis=-1).tolist(),
                collected_W=(abs(out)**2).tolist(),
                rejected_W=float(np.vdot(a, a).real-np.vdot(out, out).real))


def split_return(reflected, ports, *, impedance_ohm, mixer=None):
    """Split a finite reflected field with a passive, possibly patterned Jones stack."""
    request = reflected["request"]
    plane = request["plane"]
    field = _complex_pairs([plane["ex"],plane["ey"]])
    if (not isinstance(ports, dict) or not ports or any(
            not isinstance(k, str) or not k.strip() or set(p) != {"jones", "mode"}
            for k,p in ports.items())):
        raise ValueError("give named ports with jones and mode")
    scale = dict(dx_m=plane["dx_nm"]*1e-9, dy_m=plane["dy_nm"]*1e-9,
                 impedance_ohm=impedance_ohm)
    ports_out = {}
    gram = np.zeros((*field.shape[1:],2,2), complex)
    for name, port in ports.items():
        matrix = _complex_pairs(port["jones"])
        if matrix.shape not in ((2,2), gram.shape):
            raise ValueError("give one 2x2 Jones matrix or one per return pixel")
        gram += matrix.conj().swapaxes(-1,-2) @ matrix
        signal = np.einsum("...ij,j...->i...",matrix,field)
        mode = _complex_pairs([port["mode"][key] for key in ("ex","ey")])
        measured = receive(signal,mode,**scale)
        emit = dict(plane)
        for key,e in zip(("ex","ey"),signal):
            emit[key] = np.stack((e.real,e.imag),axis=-1).tolist()
        ports_out[name] = dict(request=dict(request,plane=emit), receiver=measured)
    gain = float(np.linalg.eigvalsh(gram).max())
    if not gain <= 1+1e-12:
        raise ValueError("return ports must be jointly passive at each pixel")
    available = receive(field, np.ones_like(field), **scale)["window_W"]
    routed = sum(v["receiver"]["window_W"] for v in ports_out.values())
    collected = sum(v["receiver"]["collected_W"] for v in ports_out.values())
    result = dict(ports=ports_out, peak_power_gain=gain, available_W=available,
                  unrouted_W=available-routed, mode_rejected_W=routed-collected)
    if mixer is not None:
        order = mixer["order"]
        if len(order) != len(ports) or set(order) != set(ports):
            raise ValueError("list every receiver exactly once in mixer order")
        amplitudes = [complex(*ports_out[k]["receiver"]["amplitude_sqrt_W"]) for k in order]
        result["combined"] = combine(amplitudes, _complex_pairs(mixer["matrix"]))
    return result


def return_ports(packet, transient, translation_m, ports, *, impedance_ohm=None, step=0, mixer=None):
    """Heat once from the incident field, then distribute its hot entrance reflection."""
    from . import aperture_waves
    waves = aperture_waves.solve(packet, impedance_ohm=impedance_ohm)
    result = solve(waves["forward"], transient, translation_m, step=step)
    split = split_return(result["reflected"], ports, impedance_ohm=waves["impedance_ohm"], mixer=mixer)
    return dict(result, waves=waves, **split)
