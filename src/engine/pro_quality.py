"""Observe accepted least-squares iterates and the actual final work weights."""
from contextlib import contextmanager


def strong_wr2(obs, calc, weights, strong):
    import numpy as np
    norm = np.dot(weights[strong], np.square(obs[strong]))
    if norm <= 0.0:
        return None
    return float(np.sqrt(np.dot(weights[strong], np.square(obs[strong] - calc[strong])) / norm))


def store_fit_rows(hkl, obs, sigma, calc, weights):
    """Write on the observation scale, with the final frozen work weights."""
    import numpy as np
    columns = np.column_stack((hkl, obs, sigma, calc, weights, np.sqrt(weights)*(obs-calc)))
    np.savetxt("intensities.csv", columns, delimiter=",", comments="",
               header="h,k,l,I_observed,sigma,I_calc,weight,weighted_residual",
               fmt=["%d"]*3+["%.17g"]*5)


@contextmanager
def fit_diagnostics(module):
    """The isolated Pro process evaluates Jacobians at accepted trf points.

    Never use a residual-only evaluation to measure a step. It may be a
    rejected trial, a finite-difference probe, or the start of a weight cycle.
    """
    import inspect
    import json
    import numpy as np
    solver = getattr(module, "least_squares", None)
    agreement = getattr(module, "_r_metrics", None)
    weights_fn = getattr(module, "_weights", None)
    points = []
    trace = []
    steps = []
    active = None
    final_work = None
    current_data = None
    cycle = 0
    stream = None

    def set_data(obs, sigma, weights):
        nonlocal current_data
        current_data = (obs, sigma, weights)

    def observed_weights(obs, sigma, calc, opts):
        weights = weights_fn(obs, sigma, calc, opts)
        set_data(obs, sigma, weights)
        return weights

    def observed_solver(fun, x0, *args, **kwargs):
        nonlocal active, cycle
        # Start a fresh step sequence for every fixed set of weights. Joint
        # refinement can reinitialize x0 from the submitted coordinates.
        cycle += 1
        points.clear()
        data = current_data
        latest = None
        iteration = 0
        evaluations = 0

        def residual(values, *extra, **keywords):
            nonlocal latest, evaluations
            diff = fun(values, *extra, **keywords)
            evaluations += 1
            latest = (np.copy(values), diff)
            return diff

        def note(values, diff=None, nfev=None):
            nonlocal iteration
            point = np.asarray(values, dtype=float)
            if points and np.array_equal(points[-1], point):
                return
            step = (point - points[-1]) if points else None
            points.append(point.copy())
            del points[:-2]
            if data is not None:
                if diff is None and latest is not None and np.array_equal(point, latest[0]):
                    diff = latest[1]
                if diff is not None:
                    obs, sigma, weights = data
                    n = len(obs)
                    if n and len(diff) >= n and np.all(weights > 0):
                        # Both Pro observation paths use sqrt(w) * (Ic - Io).
                        calc = obs + diff[:n] / np.sqrt(weights)
                        from ariadne_xtal.refinement import _r_metrics
                        score = (agreement or _r_metrics)(obs, sigma, calc, weights)
                        score.update(cycle=cycle, step=iteration,
                                     stage=("step" if iteration else
                                            ("initial" if cycle == 1 else "weights")),
                                     evaluations=int(nfev or evaluations),
                                     restraint_sum=float(np.dot(diff[n:], diff[n:])))
                        if n > len(point):
                            score["gof"] = float(np.sqrt(score["chi_squared"] / (n - len(point))))
                        trace.append(score)
                        if stream is not None:
                            try:
                                stream.write(json.dumps(score, allow_nan=False) + "\n")
                                stream.flush()
                            except (OSError, TypeError, ValueError):
                                pass
                        if step is not None:
                            steps.append((score, step))
            iteration += 1

        fun_to_solve = residual
        jac = kwargs.get("jac")
        if callable(jac) and kwargs.get("method", "trf") == "trf":
            def monitor(values, *extra, **keywords):
                matrix = jac(values, *extra, **keywords)
                note(values)
                return matrix
            kwargs["jac"] = monitor
        elif "callback" in inspect.signature(solver).parameters and not kwargs.get("callback"):
            def callback(intermediate_result):
                note(intermediate_result.x, intermediate_result.fun, intermediate_result.nfev)
            kwargs["callback"] = callback
            def numeric(values, *extra, **keywords):
                result = residual(values, *extra, **keywords)
                if not points:
                    note(values, result, 1)
                return result
            fun_to_solve = numeric
        fit = solver(fun_to_solve, x0, *args, **kwargs)
        note(fit.x, fit.fun, fit.nfev)
        active = np.asarray(fit.active_mask)
        return fit

    def observed_agreement(observed, sigma, calculated, weights):
        nonlocal final_work
        values = agreement(observed, sigma, calculated, weights)
        # A build with a validation partition may call the same function
        # once more for free observations. Empty calls never replace work.
        if len(observed):
            final_work = (observed, sigma, calculated, weights)
        values["wr2_gt"] = strong_wr2(observed, calculated, weights, observed > 2. * sigma)
        return values

    def finish(result, data=None):
        metrics = result["metrics"]
        if trace:
            result["iteration_trace"] = trace
        if data is not None and final_work is not None:
            obs, sigma, calc, weights = final_work
            if (np.array_equal(obs, data.intensity) and np.array_equal(sigma, data.sigma)
                    and np.array_equal(calc, result.get("calculated"))):
                store_fit_rows(data.hkl, obs, sigma, calc, weights)
        for key in ("jacobian_rank", "diffraction_jacobian_rank", "identifiable"):
            if key in result:
                metrics[key] = result[key]
        covariance = result.get("covariance")
        if covariance is None or metrics.get("identifiable") is False:
            return
        names = result.get("parameter_names", [])
        n = len(names)
        if not n or np.shape(covariance) != (n, n):
            return
        cov = np.asarray(covariance, dtype=float)
        su = np.sqrt(np.maximum(np.diag(cov), 0.))
        valid = np.isfinite(su) & (su > 0.)
        if active is not None and active.shape == valid.shape:
            valid &= active == 0
        if not np.any(valid):
            return
        result["independent_su"] = [float(x) if use else None for x, use in zip(su, valid)]
        # A single uncertainty reference makes step sizes comparable across
        # all weight cycles. Bound, non-estimable variables are excluded.
        for row, step in steps:
            if step.shape != (n,):
                continue
            ratio = np.divide(np.abs(step), su, out=np.zeros_like(su), where=valid)
            if np.all(np.isfinite(ratio)):
                j = int(np.argmax(ratio))
                row["shift"] = float(ratio[j])
                row["mean_shift"] = float(np.mean(ratio[valid]))
                row["shift_parameter"] = names[j]
        # Keep the existing Studio format of [index1, index2, correlation].
        # Process one row at a time so no second covariance matrix is needed.
        pairs = []
        for i in np.flatnonzero(valid):
            den = su[i] * su[:i]
            rho = np.divide(cov[i,:i], den, out=np.zeros(i), where=valid[:i])
            pairs.extend((int(i), int(j), float(rho[j])) for j in np.flatnonzero(np.abs(rho) > .7))
            if len(pairs) > 1000:
                pairs.sort(key=lambda q: -abs(q[2]))
                del pairs[200:]
        result["correlations"] = sorted(pairs, key=lambda q: -abs(q[2]))[:200]
        if len(points) != 2 or not np.array_equal(points[-1], result.get("parameters")):
            return
        step = points[-1] - points[-2]
        if step.shape != (n,):
            return
        ratio = np.divide(step, su, out=np.zeros_like(su), where=valid)
        if not np.all(np.isfinite(ratio)):
            return
        k = int(np.argmax(np.abs(ratio)))
        metrics["max_shift_over_su"] = float(abs(ratio[k]))
        metrics["mean_shift_over_su"] = float(np.mean(np.abs(ratio[valid])))
        metrics["max_shift_parameter"] = names[k]
        result["last_parameter_step"] = step.tolist()
        result["shift_active_mask"] = valid.tolist()

    try:
        if callable(solver):
            module.least_squares = observed_solver
        if callable(agreement):
            module._r_metrics = observed_agreement
        if callable(weights_fn):
            module._weights = observed_weights
        try:
            stream = open("progress.jsonl", "w", encoding="utf8")
        except OSError:
            pass
        yield finish, set_data
    finally:
        if stream is not None:
            try:
                stream.close()
            except OSError:
                pass
        if callable(solver):
            module.least_squares = solver
        if callable(agreement):
            module._r_metrics = agreement
        if callable(weights_fn):
            module._weights = weights_fn
