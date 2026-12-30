"""Translate the Pro optimizer's physical model to the Rust restraint kernel.

Only the sites referenced by the requested restraints are transferred.
Each payload is little-endian float64 in an immutable, pre-agreed layout.
"""
from contextlib import contextmanager


@contextmanager
def studio_restraints(request):
    spec = request.get("shelx_restraints")
    control = request.get("shelx_parameters") or {}
    motion = control.get("motion")
    if not spec and not motion:
        yield None
        return
    import os
    import sys
    if (spec and spec.get("version") != 1) or os.getenv("ARIADNE_RESTRAINT_PIPE") != "1":
        raise RuntimeError("请用 Ariadne Studio 运行含 SHELX 限制的 Pro 任务")
    # Reserve the parent's output pipe for binary data. Normal Python/Fortran
    # and C++ messages continue into the job log, including import diagnostics.
    sys.stdout.flush()
    out = os.fdopen(os.dup(sys.stdout.fileno()), "wb")
    os.dup2(sys.stderr.fileno(), sys.stdout.fileno())
    out.write(b"AS1R\n")
    out.flush()
    import numpy as np
    from ariadne_xtal import refinement, joint_refinement
    from ariadne_xtal.model import Structure
    read = sys.stdin.buffer.read
    def exchange(code, values, size):
        out.write(code)
        out.write(np.asarray(values, dtype="<f8").tobytes())
        out.flush()
        raw = read(size * 8)
        if len(raw) != size * 8:
            raise RuntimeError("未收到完整的 Rust 计算结果")
        return np.frombuffer(raw, dtype="<f8")

    if motion:
        control["_exchange"] = exchange
        control["_motion_labels"] = [request["structure"]["atoms"][i]["label"]
                                      for i, kind, _ in motion["fields"] if kind == "occ"]
    if not spec:
        def finish_motion(result):
            out.write(b"Q")
            out.flush()
        try:
            yield finish_motion
        finally:
            out.close()
        return
    xyz, adp, links = spec["xyz"], spec["adp"], spec["links"]
    cols = np.empty(3 * len(xyz) + 6 * len(adp) + len(links), dtype="<f8")
    labels = tuple(x["label"] for x in request["structure"]["atoms"])

    class External:
        """Keep the Pro optimizer's restraint Jacobian and covariance active."""
        def to_dict(self):
            return {"type": "studio_shelx", "rows": spec["rows"]}

        def residuals(self, model, final=False):
            sites = model.atoms
            if len(sites) != len(labels):
                raise ValueError("精修位点数量发生变化")
            n = 0
            for i in xyz:
                if sites[i].label != labels[i]:
                    raise ValueError("精修位点顺序发生变化")
                cols[n:n+3] = sites[i].frac
                n += 3
            for i in adp:
                a = sites[i]
                if a.label != labels[i]:
                    raise ValueError("位移参数位点顺序发生变化")
                u = a.u_aniso
                if u is None:
                    cols[n:n+3], cols[n+3:n+6] = a.u_iso, 0.
                else:
                    cols[n:n+6] = u[0,0], u[1,1], u[2,2], u[0,1], u[0,2], u[1,2]
                n += 6
            for link in links:
                if "parameter" in link:
                    cols[n] = model._studio_fvars[link["parameter"]]
                elif "fixed" in link:
                    cols[n] = link["fixed"]
                else:
                    a = sites[link["index"]]
                    cols[n] = (a.occupancy - link["offset"]) / link["slope"]
                n += 1
            return exchange(b"F" if final else b"E", cols, spec["rows"])

    external = External()
    originals = [(m, m.normalize_restraints, m.restraint_residuals)
                 for m in (refinement, joint_refinement)]
    normalize_native, native_residuals = originals[0][1:]

    def normalize(values):
        return normalize_native([v for v in (values or []) if v is not external]) + [external]

    def residuals(model, values):
        native = [v for v in (values or []) if v is not external]
        raw = external.residuals(model)
        return np.concatenate((native_residuals(model, native), raw)) if native else raw

    def finish(result):
        model = Structure.from_dict(result["structure"])
        model._studio_fvars = dict(zip(result["parameter_names"], result["parameters"]))
        external.residuals(model, final=True)

    try:
        for m, _, _ in originals:
            m.normalize_restraints, m.restraint_residuals = normalize, residuals
        yield finish
    finally:
        for m, norm, res in originals:
            m.normalize_restraints, m.restraint_residuals = norm, res
        out.close()
