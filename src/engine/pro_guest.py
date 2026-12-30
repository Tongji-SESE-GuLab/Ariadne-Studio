def guest_analysis(model, observations, options):
    """Score poses on selection, then expose audit for the chosen model alone."""
    import csv
    import json
    import numpy as np
    from ariadne_xtal.guest import GuestModel, MODES, pose_vectors
    from ariadne_xtal.guest_search import locate

    decision = options.get("decision", "dual")
    if decision not in MODES:
        raise ValueError("Select dual, plus, minus or free for the N2O orientation model")
    problem = GuestModel(model, observations, law=options.get("law"),
                         dispersion=options["dispersion"], disorder=options.get("disorder"))
    seed, draws = int(options.get("seed", 1729)), int(options.get("draws", 2000))
    if not 100 <= draws <= 20000:
        raise ValueError("Use 100 to 20000 grouped bootstrap draws")
    split = problem.partition(seed)
    roles, groups = split["roles"], split["component_ids"]
    work, selection, audit = [roles == label for label in ("work", "selection", "audit")]
    if not all(np.any(mask) for mask in (work, selection, audit)):
        raise ValueError("There are too few independent orbits for guest cross-validation")
    with open("split.csv", "w", encoding="ascii", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(("h", "k", "l", "group", "role"))
        writer.writerows([*h, group, label] for h, group, label in zip(observations.hkl, groups, roles))
    explicit = options.get("pose")
    if explicit is not None:
        centre, direction, u_iso = pose_vectors(**explicit)
        poses = [{"pose": dict(centre=centre.tolist(), axis=direction.tolist(), u_iso=u_iso),
                  "source": "specified"}]
    else:
        poses = locate(problem, work, limit=int(options["limit"]), samples=int(options["samples"]),
                       size=int(options["size"]), clearance=options["clearance"], u_iso=options["u_iso"])
        if not poses:
            raise ValueError("在给定接触距离内未找到可容纳线性客体的正峰，请检查空腔或手动给出中心与方向。")
    ranked = []
    for item in poses:
        if explicit is None:
            item = refine_guest_location(problem, work, item, decision)
            if item["nearest_host_A"] < options["clearance"]:
                continue
        # Refit against the work mask and select the location without looking at audit.
        pair = problem.pair(item["pose"])
        weights = problem.work_weights(pair, work)
        params, pred = problem.fit(pair, decision, work, weights=weights)
        ranked.append(dict(item, parameters=params, selection=problem.metrics(pred, selection)))
    if not ranked:
        raise ValueError("优化后的取向均未满足主体接触距离要求。")
    ranked.sort(key=lambda a: (not a.get("converged", True), a["selection"]["R1"]))
    best = ranked[0]
    report = problem.evaluate(best["pose"], seed=seed, draws=draws, decision=decision)
    parameters = report["models"][decision]["parameters"]
    final = problem.structure(best["pose"], parameters)
    report.update(locations=ranked, search="manual" if explicit else "work",
                  law=options.get("law"), dispersion=options["dispersion"],
                  host_disorder=options.get("disorder", {}))
    with open("profile.json", "w", encoding="utf8") as out:
        json.dump(report, out, default=native, allow_nan=False, indent=2)
    return {"guest": report, "structure": final.to_dict()}



def refine_guest_location(problem, work, candidate, mode):
    """Polish a work-only seed with a two-axis tangent chart and active variables."""
    import numpy as np
    from scipy.optimize import least_squares
    from ariadne_xtal.model import Reflections
    from ariadne_xtal.guest import GuestModel, MODES, pose_vectors
    from ariadne_xtal.quantum import DISTANCES
    obs = problem.obs
    p = GuestModel(problem.host, Reflections(obs.hkl[work], obs.intensity[work], obs.sigma[work]),
                   law=problem.law, disorder=problem.disorder, dispersion=problem.dispersion)
    cell = p.host.cell
    centre, axis, u = pose_vectors(**candidate["pose"])
    first = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    first /= np.linalg.norm(first)
    tangent = np.stack((first, np.cross(axis, first)))
    mask = np.ones(len(p.fo), bool)
    pair = p.pair(candidate["pose"])
    w = p.work_weights(pair, mask, "robust")
    init, _ = p.fit(pair, mode, mask, weights=w)
    names = ["occupancy"]
    if MODES[mode] is None:
        names.append("plus_fraction")
    if p.law is not None:
        names.append("twin_fraction")
    if p.split:
        names.append("host_A")

    def pose(z):
        direction = axis + z[3:5] @ tangent
        return dict(centre=(centre + cell.to_fractional(z[:3])).tolist(),
                    axis=(direction/np.linalg.norm(direction)).tolist(), u_iso=u)

    def residual(z):
        params = {**init, **dict(zip(names, z[5:]))}
        vector = p.amplitudes(params, p.pair(pose(z))) * w
        scale = vector @ (w*p.fo) / max(vector @ vector, 1.e-30)
        return vector*scale - w*p.fo

    limits = np.array([0.65]*3+[0.5]*2)
    opt = least_squares(residual, [0.]*5 + [init[k] for k in names], max_nfev=60,
                        bounds=(np.r_[-limits, np.zeros(len(names))], np.r_[limits, np.ones(len(names))]),
                        ftol=1.e-9, gtol=1.e-9, xtol=1.e-9)
    final = pose(opt.x)
    xyz, direction, _ = pose_vectors(**final)
    offsets = np.array([0., *DISTANCES, -DISTANCES[0], -DISTANCES[1]])
    guest = xyz + cell.to_fractional(offsets[:,None]*direction)
    host = [op.apply_to_xyz(site.frac.tolist()) for op in p.host.operations
            for site in p.host.atoms if site.element not in ("H","D") and site.occupancy > 0.]
    displacements = cell.minimum_image(guest[:,None,:] - np.asarray(host))
    distance = float(np.linalg.norm(cell.to_cartesian(displacements),axis=-1).min())
    return dict(candidate, seed_pose=candidate["pose"], seed_converged=candidate["converged"],
                pose=final, nearest_host_A=distance, converged=bool(opt.success),
                iterations=int(opt.nfev), active_parameters=names)
