"""Affine scalar or tensor conductivity over a declared interval per material."""
import numpy as np

from . import _sparse


def field(values, count, label="conductivity_W_mK"):
    """Allow a scalar or a symmetric matrix per material in structure coordinates."""
    if not isinstance(values, (list, tuple, np.ndarray)) or len(values) != count:
        raise ValueError(f"need one {label} per material")
    entries = []
    for i, value in enumerate(values):
        if isinstance(value,dict) and label == "conductivity_W_mK":
            if set(value) - {"rotvec_rad"} != {"axes","principal_W_mK"}:
                raise ValueError("principal conductivity needs axes and principal_W_mK")
            axes = np.asarray(value["axes"],float)
            principal = np.asarray(value["principal_W_mK"],float)
            if (axes.shape != (3,3) or not np.isfinite(axes).all()
                    or not np.allclose(axes @ axes.T, np.eye(3), atol=1e-10, rtol=0)
                    or np.linalg.det(axes) < 0 or principal.shape != (3,)
                    or not np.isfinite(principal).all() or np.any(principal <= 0)):
                raise ValueError("need right-handed orthonormal axes and three positive principal_W_mK")
            if "rotvec_rad" in value:
                from scipy.spatial.transform import Rotation
                vector = np.asarray(value["rotvec_rad"], float)
                if vector.shape != (3,) or not np.isfinite(vector).all():
                    raise ValueError("rotvec_rad needs three finite components in the structure frame")
                axes = Rotation.from_rotvec(vector).apply(axes)
            rotated = axes.T @ (principal[:,None]*axes)
            value = .5*rotated + .5*rotated.T
        a = np.asarray(value, float)
        if (a.shape not in ((), (3, 3)) or not np.isfinite(a).all()
                or not np.allclose(a, a.T, atol=0, rtol=1e-12)):
            raise ValueError(f"{label} material {i} requires a finite scalar or symmetric 3x3 tensor")
        entries.append(a if a.ndim == 0 else .5*a + .5*a.T)
    if any(a.ndim for a in entries):
        entries = [a if a.ndim else a*np.eye(3) for a in entries]
    return np.asarray(entries)


def positive(k):
    if not np.isfinite(k).all():
        raise ValueError("nonfinite conductivity, check slope and temperature range")
    minima = k if k.ndim == 1 else np.linalg.eigvalsh(k)[:, 0]
    bad = np.flatnonzero(minima <= 0)
    if len(bad):
        raise ValueError(f"need positive k (positive definite) throughout range_K, material {bad[0]}")


def operator(k, grad):
    return -k*grad.T if k.ndim == 0 else -k @ grad.T


class Law:
    def __init__(self, cells, ids, k, slope_W_mK2, reference_K, range_K):
        slopes = field(slope_W_mK2, len(k), "slope_W_mK2")
        ref = np.asarray(reference_K, float)
        limits = np.asarray(range_K, float)
        if (ref.shape != (len(k),) or limits.shape != (len(k), 2)
                or not np.isfinite(ref).all() or not np.isfinite(limits).all()
                or np.any(limits[:, 0] <= 0) or np.any(limits[:, 0] >= limits[:, 1])
                or np.any(ref < limits[:, 0]) or np.any(ref > limits[:, 1])):
            raise ValueError("need reference_K within range_K per material")
        if k.ndim != slopes.ndim:
            if k.ndim == 1:
                k = k[:, None, None]*np.eye(3)
            else:
                slopes = slopes[:, None, None]*np.eye(3)
        # Convexity of the positive definite cone covers the entire interval.
        for endpoint in limits.T:
            positive(k + slopes*(endpoint-ref).reshape((-1,) + (1,)*(k.ndim-1)))
        self.cells = cells
        if len(ids) != len(cells) or any(type(i) is not int or not 0 <= i < len(k) for i in ids):
            raise ValueError("invalid material index")
        self.ids = np.asarray(ids, dtype=int)
        self.ref = ref[self.ids]
        self.k = k[self.ids]
        self.slopes = slopes
        self.limits = limits[self.ids]
        self.blocks = []
        self.operators = []

    def element(self, mid, grad, volume):
        op = operator(self.slopes[mid], grad)
        self.operators.append(op)
        self.blocks.append(-volume*(grad @ op))

    def conductivity(self, temp):
        delta = self.change(temp).reshape((-1,) + (1,)*(self.k.ndim-1))
        return self.k + self.slopes[self.ids]*delta

    def flux_change(self, temp):
        return self.change(temp)[:, None]*np.einsum("ijk,ik->ij", self.operators, temp[self.cells])

    def initialize(self, temp, free):
        # Adjacent materials constrain the same shared temperature.
        lower = np.zeros_like(temp)
        upper = np.full_like(temp, np.inf)
        np.maximum.at(lower, self.cells, self.limits[:, :1])
        np.minimum.at(upper, self.cells, self.limits[:, 1:])
        if np.any(lower > upper):
            raise ValueError("no common conductivity range_K at shared nodes")
        temp[free] = np.clip(temp, lower, upper)[free]

    def check(self, temp):
        values = temp[self.cells]
        bad = np.flatnonzero((values.min(axis=1) < self.limits[:, 0])
                             | (values.max(axis=1) > self.limits[:, 1]))
        if len(bad):
            i = bad[0]
            raise ValueError(f"tetrahedron {i} outside conductivity range_K {self.limits[i].tolist()}")

    def change(self, temp):
        return temp[self.cells].mean(axis=1)-self.ref

    def correction(self, temp, tangent):
        values = temp[self.cells]
        blocks = self.change(temp)[:, None, None]*self.blocks
        if tangent:
            # Each vertex changes the cell mean by one quarter of its update.
            flux = np.einsum("ijk,ik->ij", self.blocks, values)
            blocks += flux[:, :, None]/4
        return _sparse.matrix(self.cells, blocks, len(temp))


def jumps(x, cells, temp, flux, law, limit):
    """Rank interior triangles by exact RMS normal mismatch of P1 flux traces."""
    from ._faces import interior
    geometry = interior(x,cells)
    if geometry is None:
        return dict(count=0, area_m2=0., rms_W_m2=None, largest=[])
    faces, adj, normal, twice = geometry
    left, right = adj.T
    # Cell mean flux is the value at the cell centroid. Shift each trace
    # to the three common vertices before taking the normal difference.
    flux = np.asarray(flux)
    jump = np.einsum("ij,ij->i", flux[left]-flux[right], normal)
    values = np.repeat(jump[:,None],3,axis=1)
    if law:
        derivative = np.einsum("ijk,ik->ij",law.operators,temp[cells])
        mean = temp[cells].mean(axis=1)
        for ids, sign in ((left,1),(right,-1)):
            slope = np.einsum("ij,ij->i",derivative[ids],normal)
            values += sign*slope[:,None]*(temp[faces]-mean[ids,None])
    # Integral of barycentric products divided by face area is (1+δij)/12.
    square = ((values**2).sum(axis=1)+values.sum(axis=1)**2)/12
    largest = []
    for i in np.argsort(-square,kind="stable")[:limit]:
        largest.append(dict(nodes=faces[i].tolist(), cells=adj[i].tolist(),
                            centroid_m=x[faces[i]].mean(axis=0).tolist(),
                            normal=normal[i].tolist(), area_m2=float(twice[i]/2),
                            vertex_jump_W_m2=values[i].tolist(),
                            jump_W=float(values[i].mean()*twice[i]/2),
                            rms_W_m2=float(np.sqrt(square[i]))))
    return dict(count=len(faces), area_m2=float(twice.sum()/2),
                rms_W_m2=float(np.sqrt(np.average(square,weights=twice))), largest=largest)
