"""World electric polarization with incoherent power addition across paths."""
import numpy as np

from ._instrument_film import coat


def initial(rays):
    if "coherency_xyz" in rays:
        if "jones_xyz" in rays:
            raise ValueError("choose jones_xyz or coherency_xyz")
        raw = np.asarray(rays.pop("coherency_xyz"), float)
        directions = np.asarray(rays["directions"], float)
        if raw.shape != (len(directions), 3, 3, 2) or not np.isfinite(raw).all():
            raise ValueError("give a 3 by 3 matrix of finite real/imaginary pairs per ray")
        c = raw[..., 0]+1j*raw[..., 1]
        if (np.any(abs(c-c.conj().transpose(0, 2, 1)) > 1e-10)
                or np.any(abs(c.trace(axis1=1, axis2=2)-1) > 1e-10)
                or np.any(np.linalg.eigvalsh(c) < -1e-10)
                or np.any(abs(c @ directions[..., None]) > 1e-10)):
            raise ValueError("use transverse, Hermitian positive semidefinite coherency_xyz of trace one")
        return raw.tolist()
    if "jones_xyz" not in rays:
        return None
    raw = np.asarray(rays.pop("jones_xyz"), float)
    directions = np.asarray(rays["directions"], float)
    if raw.shape != (len(directions), 3, 2) or not np.isfinite(raw).all():
        raise ValueError("give three finite real/imaginary pairs per ray")
    vectors = raw[..., 0]+1j*raw[..., 1]
    if (np.any(np.abs(np.linalg.norm(vectors, axis=1)-1) > 1e-10)
            or np.any(np.abs((directions*vectors).sum(axis=1)) > 1e-10)):
        raise ValueError("use unit transverse jones_xyz")
    return raw.tolist()


def scatter(face, index, hit, direction, watts, law):
    d = np.asarray(direction)
    reflected = np.asarray(hit["reflected_direction"])
    # Tangential p convention of the Photonics film solver.
    s = np.cross(d, reflected)
    if np.linalg.norm(s) < 1e-12:
        s = np.cross(d, np.eye(3)[np.argmin(abs(d))])
    s /= np.linalg.norm(s)
    basis = np.array([s, np.cross(s, d)])
    mixed = "coherency_xyz" in hit
    if mixed:
        raw = np.asarray(hit["coherency_xyz"])
        c = basis @ (raw[..., 0]+1j*raw[..., 1]) @ basis.T
        # Each column carries an independent field, scaled by sqrt(power fraction).
        values, vectors = np.linalg.eigh((c+c.conj().T)/2)
        components = vectors*np.sqrt(np.maximum(0., values))
    else:
        raw = np.asarray(hit["jones_xyz"])
        components = basis @ (raw[:, :1]+1j*raw[:, 1:])
    components /= np.linalg.norm(components)
    weights = (abs(components)**2).sum(axis=1)
    hit.update(s_axis=s.tolist(), incident_s_fraction=float(weights[0]))
    probes = []
    phases = {"reflected": [], "transmitted": []}
    for pol in ("s", "p"):
        if law is None:
            probe = dict(reflected_W=hit["reflected_W"]/watts,
                         absorbed_W=hit["absorbed_W"]/watts, transmitted_W=0.)
        else:
            probe = dict(triangle=hit["triangle"], point_m=hit["point_m"])
            if "coating_side" in hit:
                probe["coating_side"] = hit["coating_side"]
            channel = dict(law, polarization=pol)
            if law["model"] == "table" and "channels" in law:
                values = law["channels"][pol]
                if set(values)-{"absorptance", "transmittance", "r_phase_rad", "t_phase_rad"}:
                    raise ValueError("use table fractions and phases in each channel")
                channel.update(values)
            coat(face, index, probe, direction, 1., channel)
            hit.update(temperature_K=probe["temperature_K"], angle_deg=probe["angle_deg"])
            if "transmitted_direction" in probe:
                hit.update(transmitted_direction=probe["transmitted_direction"],
                           transmitted_n=probe["transmitted_n"])
        for key in phases:
            phase = 0.
            if "calculation" in probe:
                amplitude = probe["calculation"]["result"]["samples"][0][key[0]]
                phase = np.angle(complex(*amplitude))
            elif "r_phase_rad" in probe:
                phase = probe[key[0]+"_phase_rad"]
            elif law is not None:
                phase = float(channel.get(key[0]+"_phase_rad", 0.))
            if not np.isfinite(phase):
                raise ValueError("use finite channel phases")
            phases[key].append(phase)
        probes.append(probe)
    hit["unit_probes"] = dict(zip(("s", "p"), probes))
    for key in ("absorbed", "reflected", "transmitted"):
        fractions = np.array([probe[key+"_W"] for probe in probes])
        hit[key+"_W"] = float(watts*(weights @ fractions))
        if hit[key+"_W"] and key+"_direction" in hit:
            out = hit[key+"_direction"]
            p = np.cross(out, s) if key == "reflected" else np.cross(s, out)
            gains = np.sqrt(fractions)*np.exp(1j*np.array(phases[key]))
            fields = np.column_stack((s, p)) @ (components*gains[:, None])
            fields /= np.linalg.norm(fields)
            if mixed:
                c = fields @ fields.conj().T
                hit[key+"_coherency_xyz"] = np.stack((c.real, c.imag), axis=-1).tolist()
            else:
                hit[key+"_jones_xyz"] = np.column_stack((fields.real, fields.imag)).tolist()
