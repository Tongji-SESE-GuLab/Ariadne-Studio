"""Bridge to the installed Ariadne Pro Python API. Calculations run in its own interpreter."""
import json
import sys
import traceback
import os
from pathlib import Path

if os.environ.get("STUDIO_PRO_SOURCE"):
    root = Path(os.environ["STUDIO_PRO_SOURCE"])
    sys.path[:0] = [str(root / "native/src"), str(root / "native"), str(root / "python/src")]


def native(obj):
    if hasattr(obj, "to_dict"):
        return obj.to_dict()
    if hasattr(obj, "tolist"):
        return obj.tolist()
    raise ValueError(type(obj).__name__)


def physical_covariance(model, opts, fit, result):
    """Store the Jacobian projection, when supplied by this Pro build.

    Pro coordinates are tangent-space variables. Their raw covariance entries
    cannot safely be interpreted as x, y and z. Check against independently
    reported marginal uncertainties before exposing a physical projection.
    """
    if getattr(fit, "covariance", None) is None or len(model.atoms) > 450:
        return
    try:
        import numpy as np
        from ariadne_xtal.refinement import _Parameterization
        from ariadne_xtal.derivatives import physical_parameter_jacobian
        params = _Parameterization(model, opts, fit.scale,
                                   np.asarray(fit.twin_fractions), fit.constraints)
        n = len(params.names)
        if list(fit.parameter_names[:n]) != params.names or any(
                not key.startswith("domain_logit[") for key in fit.parameter_names[n:]):
            raise ValueError("parameter order differs")
        values = np.asarray(fit.parameters[:n])
        marginal = np.asarray(fit.covariance)[:n,:n]
        labels, physical = params.physical_values(values)
        jac = physical_parameter_jacobian(params, values)
        indices = {k: i for i, k in enumerate(labels)}
        xyz = [f"{a.label}.{k}" for a in model.atoms for k in "xyz"]
        grad = jac[[indices[k] for k in xyz]]
        cov = grad @ marginal @ grad.T
        diag = np.sqrt(np.maximum(0, cov.diagonal()))
        for label, sigma in zip(xyz, diag):
            esd = fit.standard_uncertainties.get(label)
            if esd is not None and not np.isclose(esd, sigma, rtol=1e-6, atol=1e-12):
                raise ValueError("marginal coordinate uncertainty differs")
        thermal = {}
        for atom in model.atoms:
            if atom.u_aniso is None:
                continue
            g = jac[[indices[f"{atom.label}.U{k}_cart"] for k in ("11","22","33","12","13","23")]]
            thermal[atom.label] = (g @ marginal @ g.T).tolist()
        if "standard_uncertainties" not in result:
            variance = np.einsum("ij,ij->i", jac @ marginal, jac)
            result["standard_uncertainties"] = {key:float(np.sqrt(max(y,0.))) for key,y in zip(labels,variance)}
        result["xyz_covariance_lower"] = cov[np.tril_indices(len(cov))].tolist()
        result["thermal_covariance_cart"] = thermal
    except (ImportError, AttributeError, TypeError, KeyError, ValueError, IndexError) as exc:
        result.setdefault("warnings", []).append("Using marginal uncertainties. " + str(exc))


def call(request):
    import ariadne_xtal as xtal
    from ariadne_xtal.model import Cell, Structure, Reflections
    from ariadne_xtal.refinement import RefinementOptions, refine

    action = request["action"]
    if action == "capabilities":
        from ariadne_xtal.capabilities import capabilities
        from importlib.util import find_spec
        info = capabilities()
        if isinstance(info, dict):
            info["studio_twin_solve"] = find_spec("ariadne_xtal.twin_assignment") is not None
        return info
    s = request["structure"]
    c = Cell(**s["cell"])
    o = request.get("options", {})
    model = Structure.from_dict(s) if s["atoms"] else None
    r = Reflections.from_dict(request["reflections"]) if request.get("reflections") else None
    params = request["parameters"]
    if action == "inspect":
        from ariadne_xtal.symmetry import unique_sites
        return {"version": xtal.__version__, "volume": c.volume,
                "atoms": len(model.atoms), "operations": len(model.operations),
                "sites": sum(len(unique_sites(model, a)) for a in model.atoms)}
    if action == "guest":
        return guest_analysis(model, r, o)
    if action == "symmetry":
        from ariadne_xtal.symmetry import rank_spacegroups
        return {"groups": rank_spacegroups(c, r, o.get("groups") or list(dict.fromkeys(["P 1","P -1",s["spacegroup"]])) )}
    if action == "absolute":
        from ariadne_xtal.absolute import friedel_quotient
        return friedel_quotient(model, r)
    if action == "twin-solve":
        import numpy as np
        from ariadne_xtal.autonomy import evidence_partition
        from ariadne_xtal.scattering import validate_twin_laws, calculated_intensities
        try:
            from ariadne_xtal.twin_assignment import solve_twin_p1
        except ImportError as exc:
            raise ValueError("当前 Pro 环境缺少 P1 孪晶求解模块，请将 ARIADNE_PRO_HOME 指向包含 twin_assignment 的源码目录。") from exc
        law = np.asarray(o["twin_laws"][0], dtype=float)
        validate_twin_laws([law], [.5, .5], c)
        law = np.rint(law).astype(int)
        seed = request["phase"]["seed"]
        roles = evidence_partition(r, rotations=[law.T], seed=seed)["roles"]
        work, selection, audit = [r.subset(roles == tag) for tag in ("work","selection","audit")]
        if not all(len(x) for x in (work, selection, audit)):
            raise ValueError("缺少可划分的独立反射轨道")
        _, fit, stats = solve_twin_p1(c, work, selection, request["elements"], law,
             spread=float(o.get("spread", 0.010)), steps=int(o.get("steps", 80)))
        fit.structure.wavelength = s["wavelength"]
        pred = calculated_intensities(fit.structure, audit.hkl, fit.scale, [law], fit.twin_fractions)
        stats.update(work=len(work), selection=len(selection), n_audit=len(audit), seed=seed, law=law.tolist(),
                     sigma_rmse=float(np.sqrt(np.mean(((pred-audit.intensity)/audit.sigma)**2))))
        np.savez("split.npz", hkl=r.hkl, role=roles)
        return {"audit": stats, "refinement":fit.to_dict()}
    if action == "refine":
        opts = RefinementOptions(**params)
        from ariadne_xtal import refinement
        with fit_diagnostics(refinement) as (enrich, _):
            fit = refine(model, r, opts, request["restraints"], request["constraints"])
        result = fit.to_dict()
        enrich(result, r)
        physical_covariance(model, opts, fit, result)
        return result
    if action == "joint-refine":
        from types import SimpleNamespace
        import numpy as np
        if o.get("same_phase") is not True:
            raise ValueError("请确认各衍射畴来自同一物相")
        opts = RefinementOptions(**params)
        groups = request["overlaps"]
        from ariadne_xtal import joint_refinement
        with fit_diagnostics(joint_refinement) as (enrich, set_data):
            result, io, ic, inv, observed_inv = studio_joint(model, groups, opts, request, set_data)
        # The significance cut uses the input uncertainty, independently of WGHT.
        fo = np.sqrt(np.maximum(io,0.))
        fc = np.sqrt(np.maximum(ic,0.))
        strong = (io*observed_inv > 2.)
        npar = result["n_parameters"]
        chi = float(np.sum(((io-ic)*inv)**2))
        norm = float(np.sum((io*inv)**2))
        if not np.isclose(chi, result["scores"]["work"]["chi_squared"], rtol=1e-7, atol=1e-9):
            raise ValueError("逐组强度残差与 Pro 目标函数不一致")
        result["metrics"] = dict(n_work=len(io), n_parameters=npar, n_gt=int(strong.sum()),
            r1_gt=float(np.sum(abs(fo[strong]-fc[strong]))/fo[strong].sum()) if np.any(strong) else None,
            r1_all=float(np.sum(abs(fo-fc))/fo.sum()) if fo.sum()>0. else None,
            wr2=float(np.sqrt(chi/norm)) if norm>0. else None,
            wr2_gt=strong_wr2(io,ic,inv*inv,strong),
            sigma_rmse=float(np.sqrt(np.mean(np.square((io-ic)*observed_inv)))),
            gof=float(np.sqrt(chi/(len(io)-npar))) if len(io)>npar else None,
            chi_squared=chi, weights="WGHT" if "weight_history" in result else "1/sigma(I)^2", unit="observation group")
        enrich(result)
        store_fit_rows([g["hkl"][-1] for g in groups], io, 1./observed_inv, ic, inv*inv)
        fit = SimpleNamespace(scale=result["scale"], twin_fractions=[1.],
            constraints=request["constraints"], covariance=result["covariance"],
            parameter_names=result["parameter_names"], parameters=result["parameters"],
            standard_uncertainties={})
        physical_covariance(model,opts,fit,result)
        return result
    if action in ("solve", "autosolve"):
        from ariadne_xtal.phasing import solve_p1, PhasingOptions
        phase = request["phase"]
        if action == "autosolve":
            from ariadne_xtal.autonomy import solve_refine
            return solve_refine(c, r, request["elements"], phasing_options=phase,
                                refinement_options=params, spacegroup_candidates=o.get("groups", [s["spacegroup"]]),
                                options=o.get("selection"))
        fit = solve_p1(c, r, request["elements"], PhasingOptions(**phase), o.get("scale", 1.0))
        candidates = fit.to_dict()
        if not fit.candidates:
            raise ValueError("No candidate passed the phase search")
        candidates["structure"] = fit.candidates[0]["structure"].to_dict()
        return candidates
    raise ValueError("Unknown action " + action)


try:
    with open("request.json", encoding="utf8") as f:
        request = json.load(f)
    with studio_restraints(request) as finish, shelx_parameters(request.get("shelx_parameters")), studio_corrections(request):
        result = call(request)
        if finish is not None:
            finish(result)
        correction_result(request, result)
        store_adp_rotations(request, result)
        store_shelx_variables(request, result)
        if request["action"] in ("refine", "joint-refine") and request["options"].get("cycles") == 0:
            result["status"] = "evaluation"
            result["message"] = "Evaluated initial parameters"
            result.pop("success", None)
            if "warnings" in result:
                result["warnings"] = [x for x in result["warnings"]
                                      if not x.startswith("IRLS weights have not reached")]
    with open("response.json", "w", encoding="utf8") as f:
        json.dump(result, f, default=native, allow_nan=False, ensure_ascii=False)
except Exception as exc:
    traceback.print_exc()
    sys.exit(1)
