"""Continuum multiport thermal impedance of a fin with loaded contacts."""
import numpy as np

from .fin_loaded import _array, _positive, _probe


def _section(*, lead_W_K, lead_capacity_J_K=0., lead_side_W_K=0.):
    return (_positive(lead_W_K),_positive(lead_capacity_J_K,zero=True),
            _positive(lead_side_W_K,zero=True))


def _geometry(length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes):
    length, k, c, h = map(_positive, (length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K))
    if not isinstance(probes, list):
        raise ValueError("supply a list of probe descriptions")
    ends = np.array([0., length])
    contacts, wires = [], []
    for p in probes:
        contact = dict(p)
        tail = ()
        if "lead_sections" in contact:
            sections = contact.pop("lead_sections")
            if not isinstance(sections,list) or not sections or any(
                    key in contact for key in ("lead_W_K","lead_capacity_J_K","lead_side_W_K")):
                raise ValueError("replace scalar lead properties with a nonempty section list")
            (first,*tail) = [_section(**row) for row in sections]
            contact.update(zip(("lead_W_K","lead_capacity_J_K","lead_side_W_K"),first))
        mass = _positive(contact.pop("lead_capacity_J_K", 0.), zero=True)
        side = _positive(contact.pop("lead_side_W_K", 0.), zero=True)
        b = _probe(length, ends, **contact)[-1]
        if b == 0 and (mass or side):
            raise ValueError("distributed lead needs positive axial conductance")
        contacts.append(contact)
        wires.append((b, mass, side, tail))
    edges = np.unique([0., length, *(x for p in probes for x in p["span_m"])])
    dx = np.diff(edges)
    capacities = np.array([p["capacity_J_K"] for p in probes])
    conductance = np.array([_probe(length, edges, **p)[0]*p["contact_W_K"]
                            for p in contacts]).reshape(len(probes), len(dx))
    return k, c, h, dx, capacities, wires, conductance.T


def _wire(s, b, mass, side, tail=()):
    """Condense sections from the fixed far end towards the bead."""
    if tail:
        load = _wire(s,*tail[-1])
        for k,c,h in reversed([(b,mass,side),*tail[:-1]]):
            shunt = h+s*c
            z = np.sqrt(shunt/k)
            ratio = 1. if not shunt else np.tanh(z)/z
            load = (load+shunt*ratio)/(1+load*ratio/k)
        return load
    if b == 0 or (mass*s + side) == 0:
        return b
    z = np.sqrt((side+mass*s)/b)
    return b*z/np.tanh(z)


def _impedance(s, k, c, h, dx, capacities, wires, links, *, report=False, tilt=0., complex_work=False,
               ratio=None):
    """Condense each interval exactly, retaining both endpoints and all beads."""
    leads = np.array([_wire(s, *wire) for wire in wires])
    n = len(dx)+1
    ports = [0, n-1, *range(n, n+len(leads))]
    Y = np.zeros((n+len(leads),)*2, dtype=complex)
    Y[n:, n:] = np.diag(capacities*s + leads + links.sum(axis=0))
    segments = []
    for j, (d, g) in enumerate(zip(dx, links)):
        total = (h+s*c)*d + g.sum()
        z = np.sqrt(total*d/k)
        # Integral of one homogeneous shape function per unit length.
        f = np.tanh(z/2)/z
        # k*z/(d*sinh(z)), avoiding overflow in long thermal spans.
        cross = (k/d)*2*z*np.exp(-z)/(-np.expm1(-2*z))
        both = slice(j, j+2)
        ends = cross*np.array([[1, -1], [-1, 1]]) + total*f*np.eye(2)
        Y[both, both] += ends
        Y[both, n:] -= f*g
        Y[n:, both] -= f*g[:, None]
        feedback = ((1-2*f)/total)*np.outer(g, g)
        Y[n:, n:] -= feedback
        if report:
            segments.append((ends, f*g, np.diag(g)-feedback))
    sources = np.eye(len(Y))[:, ports]
    try:
        fields = np.linalg.solve(Y, sources)
    except np.linalg.LinAlgError as error:
        raise ArithmeticError("unresolved port admittance") from error
    if not report:
        return fields[ports]
    if ratio is not None:
        a,b,d = ratio
        numerator,denominator = fields[ports[a],d],fields[ports[b],d]
        column = np.zeros(len(Y),dtype=complex)
        if denominator:
            column = fields[:,a]-(numerator/denominator)*fields[:,b]
        fields = np.column_stack([fields,column])
    losses = []
    beads = fields[n:]
    for j, (ends, coupling, diagonal) in enumerate(segments):
        temp = fields[j:j+2]
        flux = ends@temp - coupling@beads
        heat = diagonal@beads - np.outer(coupling,temp.sum(axis=0))
        work = (temp.conj()*flux).sum(axis=0)+(beads.conj()*heat).sum(axis=0)
        losses.append(work if complex_work else work.real + tilt*work.imag)
    return fields[ports], losses


def _intervals(probe, bounds):
    """Yield individual parameter bounds, including repeated wire keys."""
    lead = {"lead_W_K", "lead_capacity_J_K", "lead_side_W_K"}
    keys = {"contact_W_K", "capacity_J_K"}
    if "lead_sections" in probe:
        keys.add("lead_sections")
    else:
        keys.update(lead)
    if not isinstance(bounds,dict) or set(bounds)-keys:
        raise ValueError("unknown probe uncertainty")
    for key,pair in bounds.items():
        if key!="lead_sections":
            yield key,probe.get(key,0.),pair
            continue
        if not isinstance(pair,list) or len(pair)!=len(probe[key]):
            raise ValueError("supply one range dictionary per lead section")
        for section,sub in zip(probe[key],pair):
            if not isinstance(sub,dict) or set(sub)-lead:
                raise ValueError("unknown lead section uncertainty")
            for k,interval in sub.items():
                yield k,section.get(k,0.),interval


def _floor(probes, ranges):
    return min([1.] + [lo/x for p,r in zip(probes,ranges)
                       for key,x,(lo,_) in _intervals(p,r) if key.endswith("_W_K")])


def _uncertainty(probes, ranges):
    if not isinstance(ranges, list) or len(ranges) != len(probes):
        raise ValueError("supply one range dictionary per probe")
    keys = {"contact_W_K", "capacity_J_K", "lead_W_K", "lead_capacity_J_K", "lead_side_W_K"}
    result = []
    for probe, bounds in zip(probes, ranges):
        rates = dict.fromkeys(keys, 0.)
        for key,nominal,interval in _intervals(probe,bounds):
            lo, hi = _array(interval)
            if not 0 < lo <= nominal <= hi:
                raise ValueError("ranges must be positive and contain nominal parameters")
            rates[key] = max(rates[key],max(nominal-lo, hi-nominal)/nominal)
        result.append(rates)
    return result


def _rod_box(geometry, ranges):
    """Conductive, storage perturbations relative to nominal and lower limits."""
    nominal = dict(zip(("axial_W_m_K","capacity_J_m_K","side_W_m_K"),geometry[:3]))
    if ranges is None:
        ranges = {}
    if not isinstance(ranges,dict) or set(ranges)-set(nominal):
        raise ValueError("unknown rod uncertainty")
    relative,lower = [0.,0.],[0.,0.]
    floor = 1.
    for key,interval in ranges.items():
        x = nominal[key]
        lo,hi = _array(interval).tolist()
        if not 0<lo<=x<=hi:
            raise ValueError("positive rod ranges must contain nominal values")
        i = int(key=="capacity_J_m_K")
        gap = max(x-lo,hi-x)
        relative[i] = max(relative[i],gap/x)
        lower[i] = max(lower[i],gap/lo)
        if not i:
            floor = min(floor,lo/x)
    return (*relative,*lower,floor)


def _radius(s, z, losses, geometry, rates, probes, ranges, box, *, tilt=None):
    """Energy estimate for the first variation and exact resolvent remainder."""
    omega = abs(s)
    capacity, wires = geometry[4:6]
    conduction,storage,eta,eta_storage,_ = box
    if omega:
        eta = max(eta,eta_storage)
    energy = np.zeros(z.shape[1])
    for link, loss in zip(geometry[-1],losses):
        weight = max((rates[i]["contact_W_K"] for i in np.flatnonzero(link)), default=0.)
        if tilt is None:
            energy += max(conduction,weight)*loss.real+storage*loss.imag
        else:
            energy += max(conduction,storage,weight)*loss
    for i, (wire,r) in enumerate(zip(wires, rates)):
        for key,x,(lo,hi) in _intervals(probes[i],ranges[i]):
            if omega or key not in {"capacity_J_K","lead_capacity_J_K"}:
                eta = max(eta, r[key]*x/lo)
        y = _wire(s, *wire)
        axial = max(r["lead_W_K"],r["lead_side_W_K"])
        if tilt is None:
            line = axial*y.real + r["lead_capacity_J_K"]*y.imag
        else:
            line = max(axial,r["lead_capacity_J_K"])*(y.real+tilt*y.imag)
        factor = line + r["capacity_J_K"]*omega*capacity[i]
        energy += factor*abs(z[2+i])**2
    if np.any(energy < 0):
        raise ArithmeticError("unresolved local energy estimate")
    inverse = np.sqrt(2) if tilt is None else np.hypot(1., tilt)
    return np.sqrt(np.outer(energy, energy))*(1+inverse*eta)


def solve(*, length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes, frequency_Hz,
          probe_ranges=None, rod_ranges=None, response_ratio=None):
    """Return real and imaginary impedance matrices, ports left, tip, then beads."""
    geometry = _geometry(length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes)
    box = _rod_box(geometry,rod_ranges)
    ports = 2+len(probes)
    if response_ratio is not None and (
            not isinstance(response_ratio,list) or len(response_ratio)!=3 or
            any(type(j) is not int or not 0<=j<ports for j in response_ratio)):
        raise ValueError("use [numerator port, denominator port, drive port]")
    if rod_ranges is not None and probe_ranges is None:
        probe_ranges = [{} for _ in probes]
    freq = _array(frequency_Hz)
    if not len(freq) or min(freq) < 0:
        raise ValueError("supply one or more nonnegative frequencies in Hz")
    if probe_ranges is None:
        Z = np.array([_impedance(2j*np.pi*f, *geometry) for f in freq])
    else:
        rates = _uncertainty(probes, probe_ranges)
        values, radii, joint = [], [], []
        for f in freq:
            s = 2j*np.pi*f
            z, losses = _impedance(s,*geometry,report=True,complex_work=True,ratio=response_ratio)
            bounds = _radius(s,z,losses,geometry,rates,probes,probe_ranges,box)
            values.append(z[:,:ports])
            radii.append(bounds[:ports,:ports].tolist())
            if response_ratio is not None:
                joint.append(bounds[-1,response_ratio[2]])
        Z = np.array(values)
    result = dict(frequency_Hz=freq.tolist(), real_K_W=Z.real.tolist(), imag_K_W=Z.imag.tolist())
    if probe_ranges is not None:
        result["radius_K_W"] = radii
    if response_ratio is not None:
        a,b,d = response_ratio
        rows = []
        for j,z in enumerate(Z):
            lower = abs(z[b,d])-(radii[j][b][d] if probe_ranges is not None else 0.)
            if lower<=0:
                rows.append(None)
                continue
            r = complex(z[a,d]/z[b,d])
            radius = 0.
            if probe_ranges is not None:
                separate = radii[j][a][d]+abs(r)*radii[j][b][d]
                radius = min(joint[j],separate)/lower
            rows.append([r.real,r.imag,float(radius)])
        result["response_ratio"] = rows
    return result
