//! Controlled perturbations for checking stability on repeated refinement.
use super::*;
use crate::native::phase::Rng;
pub(super) fn run(s: &mut State, t: &[&str]) -> Result<Answer> {
    let mut args = vec![];
    let mut seed = None;
    let mut labels = vec![];
    for &w in t {
        if let Some(text) = w.strip_prefix("-seed=") {
            seed = Some(text.parse::<u64>()?)
        } else if let Ok(x) = number(w) {
            args.push(x)
        } else {
            labels.push(w)
        }
    }
    let dl = args.first().copied().unwrap_or(0.20);
    let du = args.get(1).copied().unwrap_or(0.20);
    ensure!(
        args.len() <= 2 && (0.0..=5.).contains(&dl) && (0.0..1.).contains(&du),
        "wigl [位移上限 Å] [U 主值相对变化 0–1) [-seed=整数] [位点]"
    );
    let seed = match seed {
        Some(v) => v,
        None => getrandom::u64().map_err(|e| anyhow::anyhow!("{e}"))?,
    };
    let mut rng = Rng(seed);
    let mut random = || rng.uniform() * 2. - 1.;
    let indices = if labels.is_empty() && s.selection.is_empty() {
        (0..s.model.atoms.len()).collect()
    } else {
        select::required(s, &labels)?
    };
    let mut changed = vec![];
    let mut moves = vec![V::zeros(); s.model.atoms.len()];
    let m = &mut s.model;
    for i in indices {
        let a = &m.atoms[i];
        if a.is_q() || a.afix != 0 || m.mult(a.p) < m.ops.len() {
            continue;
        }
        let a = &mut m.atoms[i];
        let mut d = m.cell.inv * V::new(dl * random(), dl * random(), dl * random());
        for k in 0..3 {
            if a.fixed[k] || a.coord_code[k].is_some() {
                d[k] = 0.
            }
        }
        let overshoot = (m.cell.a * d).amax();
        if overshoot > dl && dl > 0. {
            d *= dl / overshoot
        }
        if d.norm_squared() > 0. {
            a.p += d;
            a.sigma = None;
            moves[i] = d
        }
        let modify =
            du > 0. && !a.fixed[4] && a.u_link.is_none() && a.u_code.iter().all(Option::is_none);
        if modify {
            if a.aniso.is_some() {
                let (values, axes) = crate::adp::eigensystem(a.u_cart(&m.cell));
                let u = (0..3)
                    .map(|k| axes[k] * axes[k].transpose() * (values[k] * (1. + du * random())))
                    .sum::<M>();
                a.aniso = Some(m.cell.cif_u(u));
                a.u = u.trace() / 3.;
                a.aniso_su = None;
            } else {
                a.u *= 1. + du * random()
            }
            a.u_su = None;
        }
        if modify || d.norm_squared() > 0. {
            changed.push(a.key())
        }
    }
    let mut pivot = None;
    let mut riding = 0;
    for (i, a) in m.atoms.iter_mut().enumerate() {
        if !a.is_h() && !a.is_q() {
            pivot = Some((i, a.u))
        } else if a.is_h()
            && a.afix != 0
            && let Some((id, u)) = pivot
        {
            if moves[id] != V::zeros() && !a.fixed[..3].contains(&true) {
                a.p += moves[id];
                a.sigma = None;
                riding += 1
            }
            if let Some(f) = a.u_link {
                a.u = f.abs() * u
            }
        }
    }
    ensure!(!changed.is_empty(), "没有可扰动的独立位点");
    let mut a = Answer::mutation(format!(
        "扰动 {} 个自由位点，随动 {riding} 个氢原子，种子 {seed}",
        changed.len()
    ));
    a.payload =
        json!({"seed":seed.to_string(),"sites":changed,"riding":riding,"limit_A":dl,"limit_U":du});
    Ok(a)
}
