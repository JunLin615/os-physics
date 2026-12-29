"""One-sided support displacement densities, direct multi-RHS response."""
import numpy as np

from . import _sparse, shutter
from .base_response import _harmonic_solution
from .frame import _array, _indices
from .solid import _element, _quadratic_B, _PAIRS


class _Stress:
    """Recover elastic stress and energetic moments before summing sources."""
    def __init__(self, structure, edges=None):
        xyz = np.asarray(structure["nodes_m"], float)
        cells = np.asarray(structure["tetrahedra"])
        self.dofs = (3*cells[:, :, None]+np.arange(3)).reshape(-1, 12)
        data = [_element(xyz[cell], **structure["materials"][idx])
                for cell, idx in zip(cells, structure["material_ids"])]
        self.volume = np.array([row[0] for row in data])
        self.B = np.array([row[1] for row in data])
        self.D = np.array([row[2] for row in data])
        self.quadratic = edges is not None
        if self.quadratic:
            mids = {tuple(pair): len(xyz)-len(edges)+i for i, pair in enumerate(edges)}
            local = [[*cell, *(mids[tuple(sorted((cell[i], cell[j])))] for i, j in _PAIRS)]
                     for cell in cells]
            self.dofs = (3*np.asarray(local)[:, :, None]+np.arange(3)).reshape(-1, 30)
            grad = self.B[:, :3].reshape(-1, 3, 4, 3).diagonal(axis1=1, axis2=3)
            self.B = np.array([[_quadratic_B(g, q) for q in np.eye(4)] for g in grad])
            self.vertex = np.zeros((len(cells), 4))
            self.centroid = np.zeros(len(cells))
        self.variance = np.zeros((len(cells), 6))
        self.mises2 = np.zeros(len(cells))
        self.energy = np.zeros(len(cells))
        self.loss = np.zeros(len(cells))

    @staticmethod
    def equivalent2(stress):
        normal = stress[..., :3, :]
        difference = normal - np.roll(normal, 1, axis=-2)
        return (.5*(abs(difference)**2).sum(axis=(-2, -1))
                + 3*(abs(stress[..., 3:, :])**2).sum(axis=(-2, -1)))

    def add(self, x, weight, w, b):
        local = x[self.dofs]
        if self.quadratic:
            strain = self.B @ local[:, None]
            stress = self.D[:, None] @ strain
            self.vertex += weight*self.equivalent2(stress)
            self.centroid += weight*self.equivalent2(stress.mean(axis=1))
            # For any affine a,b, <a*b> = (sum(a)*sum(b)+sum(a*b))/20.
            strain = np.concatenate((strain, strain.sum(axis=1, keepdims=True)), axis=1)
            stress = np.concatenate((stress, stress.sum(axis=1, keepdims=True)), axis=1)
            strain = strain.transpose(0, 2, 1, 3).reshape(len(local), 6, -1)
            stress = stress.transpose(0, 2, 1, 3).reshape(len(local), 6, -1)
            weight /= 20
        else:
            strain = self.B @ local
            stress = self.D @ strain
        self.variance += weight*(abs(stress)**2).sum(axis=2)
        self.mises2 += weight*self.equivalent2(stress)
        work = weight*self.volume*(strain.conj()*stress).real.sum(axis=(1, 2))
        self.energy += .5*work
        self.loss += b*w*w*work

    def result(self):
        extra = {}
        if self.quadratic:
            extra.update(vertex_von_mises_rms_Pa=np.sqrt(self.vertex).tolist(),
                         centroid_von_mises_rms_Pa=np.sqrt(self.centroid).tolist())
        return dict(**extra, stress_rms_Pa=np.sqrt(self.variance).tolist(),
                    von_mises_rms_Pa=np.sqrt(self.mises2).tolist(),
                    mean_strain_energy_J=self.energy.tolist(), damping_W=self.loss.tolist())



def _footprints(probes, weights):
    a = _array(weights, (2, len(probes)), "footprints")
    if (np.any(a < 0) or not np.allclose(a.sum(axis=1), 1, atol=1e-12, rtol=0)):
        raise ValueError("footprints require nonnegative weights summing to one")
    a = a/a.sum(axis=1, keepdims=True)
    # Center coordinates first to avoid amplifying a large frame offset.
    centered = a @ (probes - probes[0])
    return a, centered + probes[0], centered[1] - centered[0]


def _rigid(transfer, xyz, ids, nodes, centroids, factor, weights):
    """Linear rigid motion about the mean of equally weighted datum nodes."""
    datum = _indices(nodes, len(xyz), "datum_nodes")
    if len(set(datum)) != len(datum) or len(datum) < 3 or not set(datum).issubset(ids):
        raise ValueError("datum_nodes requires at least three distinct observe nodes")
    center = xyz[datum].mean(axis=0)
    # Each column is the displacement from a unit rotation about one axis.
    def design(points):
        return np.cross(np.eye(3), (points-center)[:, None]).transpose(0, 2, 1)

    matrix = design(xyz[datum]).reshape(-1, 3)
    u, s, vh = np.linalg.svd(matrix, full_matrices=False)
    if s[-1] <= 1e-12*s[0]:
        raise ValueError("datum_nodes must span a non-collinear reference")
    index = {node: j for j, node in enumerate(ids)}
    observed = transfer[:, [index[node] for node in datum]] @ factor[:, None]
    translation = observed.mean(axis=1)
    delta = observed-translation[:, None]
    rotation = ((vh.T/s) @ u.T) @ delta.reshape(len(weights), -1, factor.shape[-1])
    rigid_z = translation[:, 2:3] + design(centroids)[:, 2] @ rotation
    error = delta - design(xyz[datum]) @ rotation[:, None]
    rms = np.sqrt(np.einsum("f,fnck->", weights, abs(error)**2)/len(datum))
    info = dict(center_m=center.tolist(), fit_rms_m=float(rms),
                singular_ratio=float(s[-1]/s[0]), datum_nodes=datum.tolist())
    return rigid_z, info


def integrate_random(K, M, b, bed, free, fixed, ids, *, inputs, frequencies_Hz,
                     real_m2_Hz, imag_m2_Hz, probes, exposure, structure, subdivisions=1,
                     element_fields=False, bands_Hz=None, audit_modes=None, edges=None, segment_record=None, sampling=None):
    if sampling is not None and exposure is None:
        raise ValueError("sampling requires exposure")
    if segment_record is not None and exposure is None:
        raise ValueError("segment_influence requires exposure")
    if bands_Hz is not None and exposure is None:
        raise ValueError("bands_Hz requires exposure")
    hz, factor, weights = shutter._density(frequencies_Hz, inputs, real_m2_Hz, imag_m2_Hz, subdivisions)
    coverage, patterns, delays = {}, [], []
    for row in inputs:
        if not isinstance(row, dict) or set(row)-{"delay_s"} != {"name", "pattern"}:
            raise ValueError("each input needs name, pattern and optional delay_s")
        name = row["name"]
        patterns.append(_array(row["pattern"], fixed.shape, "pattern"))
        delays.append(float(_array(row.get("delay_s", 0.), (), "delay_s")))
        coverage[name] = dict(delay_s=delays[-1])

    if type(element_fields) is not bool:
        raise ValueError("element_fields must be boolean")
    fields = _Stress(structure, edges) if element_fields else None
    grid = np.ix_(free, free)
    k, m = (K + bed)[grid], M[grid]
    static = _sparse.factor(k, "check fixed DOFs, rigid motion and mesh conditioning")
    hard = bed.diagonal()[fixed] == 0
    if audit_modes is not None:
        from .support_drive import _modes
        w2, phi = _modes(k, m, audit_modes)
        # Resolve each static support pattern once, then apply its phase at each frequency.
        lift = np.zeros((K.shape[0], len(inputs)))
        lift[fixed[hard]] = np.transpose(patterns)[hard]
        force = (bed[:, fixed] @ np.transpose(patterns) - K @ lift)[free]
        lift[free] = np.column_stack([static(col) for col in force.T])
        inertia = phi.T @ (M @ lift)[free]
        loss_load = b * (phi.T @ (K @ lift)[free])
        damping = b * (phi.T @ (K[grid] @ phi))
        observed = (3*np.asarray(ids)[:, None]+np.arange(3)).ravel()
        modes = np.zeros((K.shape[0], audit_modes))
        modes[free] = phi
        modes = modes[observed]
        lift = lift[observed]
    del static
    variance = np.zeros(K.shape[0])
    force_variance = np.zeros(len(fixed))
    power = np.zeros((len(hz), len(fixed)))
    loss = np.zeros(len(hz))
    residual = np.zeros(len(hz))
    transfer = np.empty((len(hz), len(ids), 3, len(inputs)), complex)
    if audit_modes is not None:
        modal = np.empty_like(transfer)
    for i, f in enumerate(hz):
        w = 2*np.pi*f
        phase = np.exp(-1j*w*np.asarray(delays))
        base = np.transpose(patterns)*phase
        dynamic = (1+1j*w*b)*K - w*w*M
        operator = dynamic + bed
        u = np.zeros((K.shape[0], len(inputs)), complex)
        u[fixed[hard]] = base[hard]
        load = bed[:, fixed] @ base
        rhs = (load - operator @ u)[free]
        u[free] = _harmonic_solution(operator[grid], k, m, w, f, rhs)
        transfer[i] = u.reshape(-1, 3, len(inputs))[ids]
        if audit_modes is not None:
            reduced = np.diag(w2-w*w)+1j*w*damping
            try:
                q = np.linalg.solve(reduced, w*w*inertia-1j*w*loss_load)
            except np.linalg.LinAlgError as exc:
                raise ValueError(f"singular modal response at {f} Hz, check resonance") from exc
            modal[i] = ((lift + modes @ q)*phase).reshape(len(ids), 3, len(inputs))
        residual[i] = np.max(abs((operator @ u - load)[free]))
        # Columns now represent independent unit-density sources (RMS, not peak).
        x = u @ factor[i]
        if fields is not None:
            fields.add(x, weights[i], w, b)
        reaction = (dynamic @ x)[fixed]
        variance += weights[i]*np.sum(abs(x)**2, axis=1)
        force_variance += weights[i]*np.sum(abs(reaction)**2, axis=1)
        power[i] = np.sum((reaction.conj() * (1j*w*(base @ factor[i]))).real, axis=1)
        loss[i] = b*w*w*np.vdot(x, K @ x).real

    result = dict(
        frequencies_Hz=hz.tolist(), weights_Hz=weights.tolist(), channels=list(coverage),
        transfer_real=transfer.real.tolist(), transfer_imag=transfer.imag.tolist(),
        displacement_rms_m=np.sqrt(variance).reshape(-1, 3).tolist(),
        reaction_rms_N=np.sqrt(force_variance).tolist(), support_power_W=(weights @ power).tolist(),
        input_W=float(weights @ power.sum(axis=1)), damping_W=float(weights @ loss),
        imbalance_W_Hz=(power.sum(axis=1)-loss).tolist(), max_residual_N_m=residual.tolist())
    if audit_modes is not None:
        error = (modal-transfer) @ factor[:, None]
        observed_variance = np.einsum("f,fnck->nc", weights, abs(error)**2)
        result["audit"] = dict(natural_Hz=(np.sqrt(w2)/(2*np.pi)).tolist(),
                               observed_error_rms_m=np.sqrt(observed_variance).tolist())
    if fields is not None:
        result["element_fields"] = fields.result()
    if exposure is not None:
        if (not isinstance(exposure, dict)
                or set(exposure)-{"far_offset_s", "footprints", "datum_nodes"} != {"windows_s"}):
            raise ValueError("use windows_s and optional far_offset_s, footprints, datum_nodes")
        response = transfer[:, :, 2] @ factor
        if "footprints" in exposure:
            a, probes, delta = _footprints(probes, exposure["footprints"])
            means = a @ response
            spread = [np.einsum("f,n,fnk->", weights, row,
                                abs(response-means[:, j:j+1])**2)
                      for j, row in enumerate(a)]
            response = means
            result["footprints"] = dict(centroids_m=probes.tolist(),
                                        spatial_rms_m=np.sqrt(spread).tolist())
        else:
            if len(ids) != 2:
                raise ValueError("exposure requires two observe nodes or footprints")
            delta = probes[1] - probes[0]
        dx, dy, dz = delta
        if dx <= 0 or max(abs(dy), abs(dz)) > 1e-12*dx:
            raise ValueError("exposure requires near then far centroids aligned along +x")
        offset = float(_array(exposure.get("far_offset_s", 0.), (), "far_offset_s"))
        windows = np.asarray(exposure["windows_s"], float)
        if windows.ndim != 2 or windows.shape[1] != 4:
            raise ValueError("windows_s needs rows of four shutter times")
        rigid = None
        if "datum_nodes" in exposure:
            rigid, result["datum"] = _rigid(
                transfer, np.asarray(structure["nodes_m"], float), ids, exposure["datum_nodes"],
                probes, factor, weights)
        result.update(shutter._covariance(windows+[0, 0, offset, offset], dx, hz, weights,
                                          response, coverage, subdivisions, rigid, bands_Hz, sampling))
        if audit_modes is not None:
            dz_error = error[:, :, 2]
            if "footprints" in exposure:
                dz_error = a @ dz_error
            discrepancy = shutter._covariance(windows+[0, 0, offset, offset], dx, hz, weights,
                                              dz_error, coverage, 1, bands_Hz=bands_Hz)
            audit = result["audit"]
            audit["error_covariance_rad2"] = discrepancy["linear_covariance_rad2"]
            audit["error_rms_rad"] = [row["linear_rms_rad"] for row in discrepancy["exposures"]]
            if bands_Hz is not None:
                audit["error_bands"] = discrepancy["bands"]
        if segment_record is not None:
            from .sensor_spectrum import influence
            z = transfer[:, :, 2]
            if "footprints" in exposure:
                z = a @ z
            result["segment_influence"] = influence(
                segment_record, coverage, z, windows+[0, 0, offset, offset], dx)
        result["baseline_m"] = float(dx)
    return result
