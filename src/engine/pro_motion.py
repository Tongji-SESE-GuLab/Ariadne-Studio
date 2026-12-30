"""Physical XYZ, SOF and coded-U variables supplied by the Rust core."""


class CrystalMotion:
    def __init__(self, param, desc, call):
        import numpy as np
        self.np = np
        self.call = call
        low = [-np.inf if v is None else v for v in desc["lower"]]
        high = [np.inf if v is None else v for v in desc["upper"]]
        self.slice = param._add(desc["start"], desc["names"], low, high)
        self.names = desc["names"]
        self.fields = [(i, kind, np.asarray(cols, int) + self.slice.start)
                       for i, kind, cols in desc["fields"]]
        self.params = {"FVAR" + str(v["number"]): self.slice.start + v["column"]
                       for v in desc["fvars"]}
        self.layout = {"xyz": 3, "u": 6, "occ": 1}
        self.size = sum(self.layout[t] for _, t, _ in self.fields)
        self.dsize = sum(self.layout[t] * len(c) for _, t, c in self.fields)
        self.indices = np.array([0, 3, 4, 3, 1, 5, 4, 5, 2])
        self.saved = None
        self.rows = None

    def update(self, model, values):
        np = self.np
        vector = values[self.slice]
        if self.saved is None or not np.array_equal(vector, self.saved):
            self.rows = self.call(b"P", vector, self.size)
            self.saved = vector.copy()
        n = 0
        for i, k, cols in self.fields:
            atom = model.atoms[i]
            if k == "xyz":
                atom.frac = self.rows[n:n+3].copy()
            elif k == "occ":
                atom.occupancy = float(self.rows[n])
            else:
                atom.u_iso = float(self.rows[n:n+3].mean())
                if atom.u_aniso is not None:
                    atom.u_aniso = self.rows[n+self.indices].reshape(3,3)
            n += self.layout[k]
        model._studio_fvars = {k: float(values[j]) for k, j in self.params.items()}

    def tangent(self, values, extend):
        raw = self.call(b"G", values[self.slice], self.dsize)
        n = 0
        for i, kind, cols in self.fields:
            if not len(cols):
                continue
            a, k = extend(i, cols)
            count = len(k) * self.layout[kind]
            part = raw[n:n+count]
            n += count
            if kind == "xyz":
                a.xyz[k] = part.reshape(-1, 3)
            elif kind == "u":
                a.tensor[k] = part.reshape(-1, 6)[:, self.indices].reshape(-1, 3, 3)
            else:
                a.occupancy[k] = part


def store_shelx_variables(request, result):
    control = request.get("shelx_parameters")
    if not control:
        return
    import numpy as np
    names = list(result["parameter_names"])
    cov = result.get("covariance")
    variables = []
    for j, name in enumerate(names):
        if name.startswith("FVAR") and name[4:].isdigit():
            sigma = None if cov is None else float(np.sqrt(max(0., cov[j][j])))
            variables.append({"number":int(name[4:]), "value":float(result["parameters"][j]), "su":sigma})
    if variables:
        result["shelx_variables"] = variables
    if control.get("motion"):
        desc = control["motion"]
        result["geometry_parameters"] = {k: desc[k] for k in ("rigid", "copies", "rotors", "riding_geometry")}
        result["geometry_parameters"].update(count=len(desc["names"]),
             coordinate_derivatives="Rust central differences of physical coordinates",
             diffraction_derivatives=request["parameters"].get("jacobian", "analytic"))
