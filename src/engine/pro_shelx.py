"""Project SHELX variables onto the local Pro parameterization.

This private adapter lives only in the job's short-lived interpreter. Its
hooks supply both the evaluated model and its tangent vectors, including
the projection used to compute physical standard uncertainties.
"""
from contextlib import contextmanager


@contextmanager
def shelx_parameters(control):
    if not control or not any(control.values()):
        yield
        return
    import numpy as np
    from scipy.linalg import null_space
    from ariadne_xtal import derivatives, refinement, joint_refinement

    original = refinement._Parameterization
    joint_original = joint_refinement._Parameterization
    original_tangent = derivatives.parameter_differentials
    links, riders, partial = (control[key] for key in ("occupancies", "riders", "fixed_xyz"))
    grouped = {x["label"] for group in links for x in group["terms"]}
    if control.get("motion"):
        grouped.update(control["_motion_labels"])
        links = []

    class Constrained(original):
        def _adps(self):
            super()._adps()
            self.rotations = [AdpRotation(self, q) for q in control.get("rotations", [])]

        def _coordinates(self):
            self.motion = None
            if control.get("motion"):
                self.motion = CrystalMotion(self, control["motion"], control["_exchange"])
                return
            # The site-symmetry subspace and the fixed-component planes must
            # be intersected. Zeroing individual columns breaks oblique sites.
            following = {r["label"] for r in riders if r["follow_xyz"]}
            if not partial and not following:
                return super()._coordinates()
            # Only truly fixed coordinates break an origin freedom. A rider's
            # zero independent columns still follow the pivot's translations.
            gauge = self.options.origin_gauge
            self.options.origin_gauge = "none"
            try:
                super()._coordinates()
            finally:
                self.options.origin_gauge = gauge
            base, self.blocks = self.blocks, []
            self.start, self.lower, self.upper, self.names = [], [], [], []
            xyz = []
            restrict = [refinement._rotation(op) - np.eye(3) for op in self.base.operations]
            for kind, _, labels, anchor, offsets, tangent in base:
                axes = sorted({axis for key in labels for axis in partial.get(key, [])})
                if axes and tangent.shape[1]:
                    rows = tangent[axes, :].copy()
                    rows[np.abs(rows) < 1e-12] = 0
                    tangent = tangent @ null_space(rows, rcond=1e-10)
                if following.isdisjoint(labels):
                    restrict.append(np.eye(3) - tangent @ tangent.T)
                elif len(labels) != 1:
                    raise ValueError("An AFIX rider cannot also have an EXYZ constraint")
                xyz.append((kind, labels, anchor, offsets, tangent))
            polar = refinement._kernel(restrict)
            pin = gauge == "auto" and polar.shape[1] > 0
            for kind, labels, anchor, offsets, tangent in xyz:
                if pin and following.isdisjoint(labels):
                    tangent = tangent @ null_space(polar.T @ tangent, rcond=1e-10)
                    self.gauge = dict(dimension=polar.shape[1], anchor=labels[0],
                                      directions_fractional=polar.T.tolist())
                    self.warnings.append(f"以 {labels[0]} 固定 {polar.shape[1]} 个连续原点自由度")
                    pin = False
                n = tangent.shape[1]
                cols = self._add(np.zeros(n), [f"{labels[0]}.position_mode[{i}]" for i in range(n)],
                                 [-np.inf] * n, [np.inf] * n)
                self.blocks.append((kind, cols, labels, anchor, offsets, tangent))

        def _occupancies(self):
            for term in self.constraints:
                if "occupancy" in term["type"] and grouped.intersection(term["atoms"]):
                    raise ValueError("FVAR and another occupancy constraint affect the same site")
            super()._occupancies()
            self.linked = []
            for group in links:
                idx = self._add([group["value"]], ["FVAR" + str(group["number"])],
                                [group["lower"]], [group["upper"]])
                for term in group["terms"]:
                    self.linked.append((self.index[term["label"]], idx.start,
                                        term["offset"], term["slope"]))
            self.riding = []
            for term in riders:
                site, pivot = (self.index[term[x]] for x in ("label", "parent"))
                offset = self.base.atoms[site].frac - self.base.atoms[pivot].frac
                self.riding.append((site, pivot, offset, term["follow_xyz"] and self.motion is None, term["multiplier"]))

        def unpack(self, values):
            model, scale, fractions = super().unpack(values)
            if self.motion is not None:
                self.motion.update(model, values)
            for site, column, offset, slope in self.linked:
                model.atoms[site].occupancy = float(offset + slope * values[column])
            for link in self.rotations:
                link.rotate(model, values)
            for site, pivot, delta, xyz, ratio in self.riding:
                child, parent = model.atoms[site], model.atoms[pivot]
                if xyz:
                    child.frac = parent.frac + delta
                if ratio is not None:
                    child.u_iso = ratio * parent.u_iso
            return model, scale, fractions

    def differential(p, values, model=None, scale=None, fractions=None):
        d = original_tangent(p, values, model, scale, fractions)
        if not isinstance(p, Constrained):
            return d
        # Occupancy columns can coincide between a rider and its parent.
        # Union the physical coordinates and take each occupancy only once.
        def extend(i, extra):
            a = d.atoms[i]
            cols = np.union1d(a.columns, np.asarray(extra, dtype=int))
            k = np.searchsorted(cols, a.columns)
            b = derivatives.AtomDifferential(cols, np.zeros((len(cols),3)),
                                             np.zeros((len(cols),3,3)), np.zeros(len(cols)))
            b.xyz[k], b.tensor[k], b.occupancy[k] = a.xyz, a.tensor, a.occupancy
            d.atoms[i] = b
            return b, np.searchsorted(cols, extra)

        if p.motion is not None:
            p.motion.tangent(values, extend)
        for site, column, _, slope in p.linked:
            b, k = extend(site, [column])
            b.occupancy[k] = slope
        if p.rotations and model is None:
            model = p.unpack(values)[0]
        for link in p.rotations:
            link.rotate(model, values, (d, extend))
        for site, pivot, _, xyz, ratio in p.riding:
            a = d.atoms[pivot]
            b, k = extend(site, a.columns)
            if xyz:
                b.xyz[k] = a.xyz
            if ratio is not None:
                du = np.trace(a.tensor, axis1=1, axis2=2) * (ratio/3)
                b.tensor[k] = du[:, None, None] * np.eye(3)
        return d

    try:
        refinement._Parameterization = joint_refinement._Parameterization = Constrained
        derivatives.parameter_differentials = differential
        yield
    finally:
        refinement._Parameterization = original
        joint_refinement._Parameterization = joint_original
        derivatives.parameter_differentials = original_tangent
