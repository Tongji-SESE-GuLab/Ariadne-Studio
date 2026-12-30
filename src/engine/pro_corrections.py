"""Studio corrections in the per-job Pro interpreter.

The Pro optimizer owns the structure, restraints and covariance. This adapter
adds the partial complex structure factor *before* squaring, and both scalar
corrections inside each domain of a twin. All integration points are restored
on exit so the host SDK and installation remain untouched.
"""
from contextlib import contextmanager


def studio_weights(w, stl, measured, sigma, predicted):
    import numpy as np
    a, b, c, d, e, mix = w
    p = mix * np.maximum(measured, 0.) + (1 - mix) * predicted
    exponent = c * stl * stl
    q = -np.expm1(exponent) if c < 0 else np.exp(np.minimum(90., exponent))
    denominator = sigma**2 + (a * p)**2 + b * p + d + e * stl
    if not np.isfinite(denominator).all() or (denominator <= 0.).any():
        raise ValueError("WGHT 产生非正或非有限方差，请核对系数")
    return q / denominator


def studio_stol(cell, hkl):
    import numpy as np
    return np.linalg.norm(np.asarray(hkl) @ cell.reciprocal.T, axis=1) * .5


@contextmanager
def studio_corrections(request):
    spec = request.get("corrections")
    if not spec:
        yield
        return
    import numpy as np
    from ariadne_xtal import derivatives, refinement, joint_refinement, scattering
    from ariadne_xtal.model import Cell

    original_params = refinement._Parameterization
    original_joint = joint_refinement._Parameterization
    original_plan = derivatives._StructureFactorPlan
    original_calc = refinement.calculated_intensities
    original_joint_calc = joint_refinement.calculated_intensities
    original_weights = refinement._weights
    fields = {}
    if "exti" in spec:
        fields["EXTI"] = float(spec["exti"])
    if "swat" in spec:
        fields["SWAT.g"], fields["SWAT.U"] = map(float, spec["swat"])
    partial = {(h, k, l): complex(a, b) for h, k, l, a, b in spec.get("fab", [])}
    use_corrections = bool(fields or partial)
    need_complex = bool(partial)
    fit_names = list(fields) if spec["fit"] else []
    weight = spec.get("wght")
    cell = Cell(**request["structure"]["cell"])
    if weight and request["action"] == "refine":
        stl = studio_stol(cell, request["reflections"]["hkl"])

    class CorrectedParameters(original_params):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.correction_columns = {}
            for name in fit_names:
                lo = 0. if name == "SWAT.U" else -np.inf
                sl = self._add([fields[name]], [name], [lo], [np.inf])
                self.correction_columns[name] = sl.start

        def unpack(self, vector):
            model, scale, fractions = super().unpack(vector)
            model._studio_values = dict(fields)
            model._studio_columns = self.correction_columns
            for name, column in self.correction_columns.items():
                model._studio_values[name] = float(vector[column])
            return model, scale, fractions

    class CorrectedPlan(original_plan):
        def __init__(self, structure, hkl, cpp_block_size=None):
            # Only complex interference requires the reference complex Jacobian.
            super().__init__(structure, hkl, None if need_complex else cpp_block_size)
            self.damping = 8 * np.pi**2 * self.s2
            st = structure.wavelength * np.sqrt(self.s2)
            sin2 = 2 * st * np.sqrt(np.maximum(0., 1 - st**2))
            self.kappa = np.where(st < 1, 0.001 * structure.wavelength**3 /
                                  np.maximum(sin2, 1.e-6), 0.)
            if need_complex:
                self.partial = np.array([partial.get(tuple(h), 0j) for h in self.hkl])

        def intensity_block(self, model, sites, start, stop, npar, jacobian, packed=None):
            sl = slice(start, stop)
            if need_complex:
                f, df = self.block(model, sites, start, stop, npar, jacobian)
                total = f + self.partial[sl]
                power = total.real**2 + total.imag**2
                derivative = scattering.intensity_derivative(total[:, None], df) if jacobian else None
            else:
                power, derivative = super().intensity_block(model, sites, start, stop, npar,
                                                          jacobian, packed)
            params = getattr(model, "_studio_values", fields)
            cols = getattr(model, "_studio_columns", {})
            if "SWAT.g" in params:
                b = self.damping[sl]
                decay = np.exp(-b * params["SWAT.U"])
                bulk = 1 - params["SWAT.g"] * decay
                if jacobian:
                    derivative *= (bulk**2)[:, None]
                    if "SWAT.g" in cols:
                        slope = 2 * power * bulk * decay
                        derivative[:, cols["SWAT.g"]] -= slope
                        derivative[:, cols["SWAT.U"]] += slope * params["SWAT.g"] * b
                power *= bulk**2
            if "EXTI" in params:
                k = self.kappa[sl]
                t = params["EXTI"] * k * power
                denom = np.sqrt(np.maximum(1 + t, 1e-8))
                if jacobian:
                    interior = 1 + t > 1e-8
                    d = np.where(interior, (1 + .5 * t) / denom**3, 1. / denom)
                    derivative *= d[:, None]
                    if "EXTI" in cols:
                        derivative[:, cols["EXTI"]] -= np.where(interior, .5*k*power**2 / denom**3, 0.)
                power /= denom
            return power, derivative

    def calculated(structure, hkl, scale=1., twin_laws=None, twin_fractions=None):
        # The start-scale estimate and the final metrics must see exactly the
        # same corrected power as the least-squares residuals.
        laws, fractions = scattering.validate_twin_laws(twin_laws, twin_fractions, structure.cell)
        indices = np.asarray(hkl).reshape(-1, 3)
        sites = derivatives._prepare_sites(structure, derivatives._site_orbits(structure))
        combined = np.zeros(len(indices))
        for fraction, law in zip(fractions, laws):
            if not fraction:
                continue
            plan = CorrectedPlan(structure, indices @ law.T)
            for start in range(0, len(indices), 4096):
                stop = min(start + 4096, len(indices))
                p, _ = plan.intensity_block(structure, sites, start, stop, 0, False)
                combined[start:stop] += fraction * p
        return combined * scale

    def weights(measured, sigma, predicted, opts):
        if len(measured) != len(stl):
            raise ValueError("WGHT 的观测与分辨率表不对应")
        return studio_weights([opts.weight_a, opts.weight_b, *weight[2:]], stl,
                              measured, sigma, predicted)

    try:
        if use_corrections:
            derivatives._StructureFactorPlan = CorrectedPlan
            refinement._Parameterization = joint_refinement._Parameterization = CorrectedParameters
            refinement.calculated_intensities = joint_refinement.calculated_intensities = calculated
        if weight and request["action"] == "refine":
            refinement._weights = weights
        yield
    finally:
        derivatives._StructureFactorPlan = original_plan
        refinement._Parameterization = original_params
        joint_refinement._Parameterization = original_joint
        refinement.calculated_intensities = original_calc
        joint_refinement.calculated_intensities = original_joint_calc
        refinement._weights = original_weights


def correction_result(request, result):
    spec = request.get("corrections")
    if not spec:
        return
    import numpy as np
    params, errors = {}, {}
    names = list(result["parameter_names"])
    cov = result.get("covariance")
    active = result.get("active_mask")
    if "exti" in spec:
        params["EXTI"] = spec["exti"]
    if "swat" in spec:
        params["SWAT.g"], params["SWAT.U"] = spec["swat"]
    for k in params:
        if not spec["fit"]:
            continue
        j = names.index(k)
        params[k] = float(result["parameters"][j])
        if cov is not None and (active is None or not active[j]):
            errors[k] = float(np.sqrt(max(0., cov[j][j])))
    extra = dict(parameters=params, standard_uncertainties=errors,
                 fab_indices=len(spec.get("fab", [])), fit=spec["fit"])
    if spec.get("coverage"):
        extra["coverage"] = spec["coverage"]
    if spec.get("wght"):
        extra["wght"] = list(spec["wght"])
        if request["action"] == "refine":
            opts = request["parameters"]
            extra["wght"][:2] = [opts["weight_a"], opts["weight_b"]]
        result["metrics"]["weighting"] = "SHELX WGHT"
    result["corrections"] = extra


def studio_joint(model, groups, opts, request, set_data):
    """Freeze the WGHT variance for each physical HKLF 5 group for one fit.

    The final (positive batch) record identifies the measured intensity and
    its resolution. All components of an overlap share the same row weight.
    """
    from ariadne_xtal.joint_refinement import refine_observations
    from ariadne_xtal import joint_refinement
    import numpy as np
    o = request["options"]
    original = np.array([g["R"][0][0] for g in groups])
    io = np.array([g["z"][0] for g in groups]) / original
    w = (request.get("corrections") or {}).get("wght")
    inv = original
    if w:
        flat = [h for g in groups for h in g["hkl"]]
        stl = studio_stol(model.cell, [g["hkl"][-1] for g in groups])
        components = joint_refinement.calculated_intensities(model, flat)
        domains = np.array([i for g in groups for i in g["domain_ids"]])
        fractions = np.array(o["fractions"])[domains]
        starts = np.cumsum([0] + [len(g["hkl"]) for g in groups[:-1]])
        ic = np.add.reduceat(components * fractions, starts)
        scale = opts.scale or max(1.e-12, (ic * io * original**2).sum() /
                                  max(1.e-30, np.square(ic * original).sum()))
        ic *= scale
    cycles = []
    for iteration in range(opts.weight_cycles if w else 1):
        current = groups
        if w:
            inv = np.sqrt(studio_weights(w, stl, io, 1. / original, ic))
            current = [dict(g, R=[[float(x)]*len(g["hkl"])], z=[float(y*x)])
                       for g,x,y in zip(groups, inv, io)]
        set_data(io, 1. / original, np.square(inv))
        result = refine_observations(model, current, opts,
            domain_fractions=o.get("fractions"), refine_domain_fractions=o.get("fit_fractions", True),
            phase_relation="same_phase_supported",
            restraints=request["restraints"], constraints=request["constraints"])
        ic = np.array([sum(g["predicted_components"]) for g in result["groups"]])
        if not w:
            break
        revised = studio_weights(w, stl, io, 1. / original, ic)
        change = float(np.max(np.abs(revised / inv**2 - 1.)))
        cycles.append(dict(cycle=iteration + 1, relative_change=change))
        if change < 1e-7 or not result.get("success", True):
            break
    if cycles:
        result["weight_history"] = cycles
        if change > 1e-3:
            result.setdefault("warnings", []).append("末轮 WGHT 最大相对变化为 %.3g" % change)
    return result, io, ic, inv, original
