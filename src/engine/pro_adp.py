"""Rotational displacement constraints for the local Pro interpreter.

Fit a tangent vector at the starting orientation, avoiding Euler-angle
singularities. Physical displacement tensors live in Cartesian coordinates.
"""


def _cross_matrix(x):
    import numpy as np
    a, b, c = x
    return np.array([[0., -c, b], [c, 0., -a], [-b, a, 0.]])


def _left_jacobian(x):
    """SO(3) differential for the variation dR R^T."""
    import numpy as np
    t2 = x @ x
    k = _cross_matrix(x)
    if t2 < 1.e-8:
        a, b = .5 - t2 / 24, 1 / 6 - t2 / 120
    else:
        t = np.sqrt(t2)
        a, b = (1 - np.cos(t)) / t2, (1 - np.sin(t) / t) / t2
    return np.eye(3) + a * k + b * k @ k


def _adp_axis(spec, pos, reference):
    """Return direction and Cartesian site derivatives dn/dx."""
    import numpy as np
    kind = spec["type"]
    if kind == "static":
        v = np.array(spec["vector"], dtype=float)
        return v / np.linalg.norm(v), []
    if kind == "vector" and len(pos) == 2:
        v, g = pos[1] - pos[0], [-np.eye(3), np.eye(3)]
    elif kind == "normal" and len(pos) == 3:
        u, w = pos[0] - pos[1], pos[2] - pos[1]
        v = np.cross(u, w)
        left, right = -_cross_matrix(w), _cross_matrix(u)
        g = [left, -left - right, right]
    else:
        # The derivative of a normalized eigenvector is perpendicular
        # to that vector. Only one extremal eigenvalue must be simple.
        pos = np.asarray(pos)
        x = pos - pos.mean(0)
        e, frame = np.linalg.eigh(x.T @ x)
        k = 0 if kind == "normal" else 2
        gaps = e[k] - np.delete(e, k)
        if np.min(np.abs(gaps)) < 1.e-12:
            raise ValueError("ADP 约束的轴或法向不唯一")
        n = frame[:, k]
        # Keep the signed smtbx direction throughout the nonlinear fit.
        if n @ np.asarray(reference) < 0:
            n = -n
        basis = np.delete(frame, k, axis=1)
        resolvent = (basis / gaps) @ basis.T
        grad = [resolvent @ ((a @ n) * np.eye(3) + np.outer(a, n)) for a in x]
        return n, grad
    length = np.linalg.norm(v)
    if length < 1.e-10:
        raise ValueError("ADP 约束的轴或法向退化")
    n = v / length
    tangent = (np.eye(3) - np.outer(n, n)) / length
    return n, [tangent @ b for b in g]


def _adp_names(spec):
    stem = "radp." + spec["target"] + "."
    if spec["type"] == "rotating_adp":
        names = ["r1", "r2", "r3"] if spec["refine_rotation"] else []
        if spec["refine_scale"]:
            names.append("log_scale")
    else:
        names = ["angle"] if spec["refine_rotation"] else []
    return [stem + n for n in names]


class AdpRotation:
    def __init__(self, p, spec):
        import numpy as np
        self.pair = spec["type"] == "rotating_adp"
        self.source, self.target = p.index[spec["source"]], p.index[spec["target"]]
        self.spec = spec
        self.sites = [p.index[x] for x in spec.get("direction", {}).get("sites", [])]
        self.ref = np.asarray(spec.get("rotation", np.eye(3)))
        self.base = np.radians(spec.get("angle", 0.))
        names = _adp_names(spec)
        # Increments are zero at the starting orientation and scale.
        limits = [8. if n.endswith("log_scale") else np.inf for n in names]
        sl = p._add(np.zeros(len(names)), names, -np.asarray(limits), limits) if names else slice(0, 0)
        cols = list(range(sl.start, sl.stop))
        self.log_scale = cols.pop() if spec.get("refine_scale") else None
        self.angles = cols

    def rotate(self, model, values, tangent=None):
        import numpy as np
        from scipy.spatial.transform import Rotation
        a = model.cell.matrix
        f = self.spec.get("scale", 1.)
        if self.log_scale is not None:
            f *= np.exp(values[self.log_scale])
        if self.pair:
            spin = np.asarray(values)[self.angles] if self.angles else np.zeros(3)
        else:
            n, grad = _adp_axis(self.spec["direction"], [a @ model.atoms[i].frac for i in self.sites], self.spec["axis"])
            angle = self.base + (values[self.angles[0]] if self.angles else 0.)
            spin = -angle * n
        q = Rotation.from_rotvec(spin).as_matrix() @ self.ref
        src, dest = model.atoms[self.source], model.atoms[self.target]
        u = f * q @ src.u_aniso @ q.T
        if tangent is None:
            dest.u_aniso, dest.u_iso = u, float(np.trace(u) / 3)
            return
        d, extend = tangent
        # Assemble local contributions by physical parameter index. Multiple
        # atoms can follow the same coordinate through EXYZ or riding links.
        deriv = {}
        parent = d.atoms[self.source]
        for j, du in zip(parent.columns, parent.tensor):
            deriv[j] = f * q @ du @ q.T
        if self.log_scale is not None:
            deriv[self.log_scale] = u
        spin_grad = {}
        if self.pair:
            spin_grad.update(zip(self.angles, np.eye(3)))
        else:
            if self.angles:
                spin_grad[self.angles[0]] = -n
            for i, jac in zip(self.sites, grad):
                b = d.atoms[i]
                for col, dx in zip(b.columns, b.xyz):
                    if np.any(dx):
                        spin_grad[col] = spin_grad.get(col, 0.) - angle * jac @ a @ dx
        left = _left_jacobian(spin)
        for j, ds in spin_grad.items():
            skew = _cross_matrix(left @ ds)
            deriv[j] = deriv.get(j, 0.) + skew @ u - u @ skew
        if deriv:
            child, idx = extend(self.target, list(deriv))
            child.tensor[idx] = list(deriv.values())


def store_adp_rotations(request, result):
    import numpy as np
    rows = (request.get("shelx_parameters") or {}).get("rotations", [])
    if not rows:
        return
    from scipy.spatial.transform import Rotation
    parameters = dict(zip(result["parameter_names"], result["parameters"]))
    updated = []
    for spec in rows:
        values = [parameters[name] for name in _adp_names(spec)]
        info = {k: spec[k] for k in ("source", "target", "type", "index")}
        if spec["type"] == "rotating_adp":
            scale = spec["scale"] * (np.exp(values.pop()) if spec["refine_scale"] else 1.)
            delta = Rotation.from_rotvec(values).as_matrix() if values else np.eye(3)
            info.update(rotation=(delta @ spec["rotation"]).tolist(), scale=float(scale))
        else:
            info.update(axis=spec["axis"], angle=spec["angle"] + (float(np.degrees(values[0])) if values else 0.))
        updated.append(info)
    result["rotated_adp"] = updated
