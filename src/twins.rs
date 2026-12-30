//! Reciprocal-lattice metric symmetries, intensity-pair diagnostics and
//! weighted two-component fits at a fixed structure.
use crate::{
    crystal::*,
    lattice,
    reflections::{self, Data, Reflection},
    scattering::Scatter,
    symmetry,
};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    sync::atomic::{AtomicBool, Ordering},
};

fn act(op: M, h: H) -> H {
    (op * v(h)).map(|x| x.round() as i32).into()
}
fn neg(h: H) -> H {
    h.map(|x| -x)
}
fn has(m: &Model, op: M) -> bool {
    m.ops.iter().any(|r| (r.r.transpose() - op).norm() < 1e-7)
}
fn order(m: &Model, op: M) -> Option<usize> {
    let mut p = op;
    for n in 1..=12 {
        if has(m, p) {
            return Some(n);
        }
        p *= op;
    }
    None
}
fn normal(m: &Model, op: M) -> bool {
    let inv = op.try_inverse().unwrap();
    m.ops.iter().all(|x| has(m, op * x.r.transpose() * inv))
}
/// Enumerate integral unimodular transformations in a reduced reciprocal
/// basis. Columns must obey both metric lengths and mutual scalar products.
pub fn operators(m: &Model, tol: f64) -> Result<Vec<M>> {
    ensure!(
        (1e-9..=0.08).contains(&tol),
        "孪晶度量容差应在 10⁻⁹ 到 0.08 之间"
    );
    let reciprocal = m.cell.inv.transpose();
    let rc = Cell::from_matrix(reciprocal * 1000.)?;
    let t = lattice::reduce(&rc, 'P')?.basis;
    let ti = t.try_inverse().unwrap();
    let b = reciprocal * t;
    let inv = b.try_inverse().unwrap();
    let g = b.transpose() * b;
    let mut lists = [vec![], vec![], vec![]];
    for i in 0..3 {
        let length = g[(i, i)].sqrt();
        let [u, vv, w] = [0, 1, 2].map(|j| {
            (length * (1. + tol) * inv.row(j).norm() + 1e-6)
                .floor()
                .min(300.) as i32
        });
        ensure!(
            (2 * u + 1) * (2 * vv + 1) * (2 * w + 1) < 4_000_000,
            "倒易基底长度差过大，请指定孪晶操作"
        );
        for h in -u..=u {
            for k in -vv..=vv {
                for l in -w..=w {
                    let x = v([h, k, l]);
                    let q = (b * x).norm_squared();
                    if (q / g[(i, i)] - 1.).abs() <= tol * 1.5 {
                        lists[i].push(x)
                    }
                }
            }
        }
    }
    let inner = |x: V, y: V, i: usize, j: usize| {
        (x.dot(&(g * y)) - g[(i, j)]).abs() <= tol * 1.5 * (g[(i, i)] * g[(j, j)]).sqrt()
    };
    let mut found = vec![];
    for &a in &lists[0] {
        for &b in &lists[1] {
            if !inner(a, b, 0, 1) {
                continue;
            }
            for &c in &lists[2] {
                if !inner(a, c, 0, 2) || !inner(b, c, 1, 2) {
                    continue;
                }
                let r = (t * M::from_columns(&[a, b, c]) * ti).map(f64::round);
                if (r.determinant().abs() - 1.).abs() > 1e-7
                    || symmetry::strain(reciprocal, r) > tol
                    || order(m, r).is_none()
                    || has(m, r)
                {
                    continue;
                }
                found.push(r);
            }
        }
    }
    found.sort_by(|a, b| {
        b.determinant()
            .total_cmp(&a.determinant())
            .then(a.norm().total_cmp(&b.norm()))
    });
    let mut distinct = Vec::<M>::new();
    for r in found {
        // A and R^T A predict the same second-domain intensities.
        if distinct
            .iter()
            .any(|a| has(m, r * a.try_inverse().unwrap()))
        {
            continue;
        }
        distinct.push(r)
    }
    Ok(distinct)
}

fn paired_statistics(vals: &[f64]) -> Value {
    if vals.is_empty() {
        return json!({"count":0});
    }
    let n = vals.len() as f64;
    let mut cdf = [0usize; 20];
    for x in vals {
        for (j, v) in cdf.iter_mut().enumerate() {
            if *x <= ((j + 1) as f64 / 20.) {
                *v += 1
            }
        }
    }
    json!({"count":vals.len(),"mean_abs":vals.iter().sum::<f64>()/n,"mean_square":vals.iter().map(|x|x*x).sum::<f64>()/n,
        "cdf":cdf.map(|x|x as f64/n)})
}
fn paired(ops: &[Op], h: H, rows: &BTreeMap<H, Reflection>) -> Option<Reflection> {
    rows.get(&reflections::canonical(ops, h, true)).copied()
}
/// Local intensity difference for positive acentric observations of the
/// same parity. Form disjoint pairs within similar resolution shells.
pub fn l_test(m: &Model, input: &[Reflection]) -> Value {
    if m.centrosymmetric() {
        return json!({"count":0,"reason":"中心对称反射不适用 L 检验的非中心分布"});
    }
    let rows = reflections::merge(m, input, true)
        .rows
        .into_iter()
        .filter(|q| {
            q.i > 0. && !m.is_absent(q.h) && !m.ops.iter().any(|o| o.reciprocal(q.h) == neg(q.h))
        })
        .map(|r| (r.h, r))
        .collect::<BTreeMap<_, _>>();
    let mut in_use = BTreeSet::new();
    let mut vals = vec![];
    for (&h, r) in &rows {
        if in_use.contains(&h) {
            continue;
        }
        let radius = m.cell.reciprocal(h).norm();
        let mut best = None;
        let mut norm = 0.15;
        for x in [-2, 0, 2] {
            for y in [-2, 0, 2] {
                for z in [-2, 0, 2] {
                    let k = [h[0] + x, h[1] + y, h[2] + z];
                    if let Some(mate) = paired(&m.ops, k, &rows) {
                        if mate.h == h || in_use.contains(&mate.h) {
                            continue;
                        }
                        let delta = (m.cell.reciprocal(k).norm() / radius - 1.).abs();
                        if delta < norm {
                            norm = delta;
                            best = Some(mate)
                        }
                    }
                }
            }
        }
        if let Some(b) = best {
            in_use.insert(h);
            in_use.insert(b.h);
            vals.push((r.i - b.i).abs() / (r.i + b.i));
        }
    }
    let mut out = paired_statistics(&vals);
    out["theory"] = json!({"untwinned":[0.5,1./3.],"equal_twin":[0.375,0.2]});
    out
}
fn h_test(m: &Model, rows: &BTreeMap<H, Reflection>, op: M) -> Value {
    if order(m, op) != Some(2) || !normal(m, op) {
        return json!({"count":0});
    }
    let mut vals = vec![];
    for (&h, r) in rows {
        if let Some(b) = paired(&m.ops, act(op, h), rows)
            && b.h > h
            && r.i > 0.
            && b.i > 0.
        {
            vals.push((r.i - b.i).abs() / (r.i + b.i))
        }
    }
    let mut out = paired_statistics(&vals);
    if !m.centrosymmetric() && !vals.is_empty() {
        out["estimate"] = json!(0.5 - vals.iter().sum::<f64>() / vals.len() as f64)
    }
    out
}
pub fn absolute(m: &Model, d: &Data, o: &Value) -> Result<Value> {
    ensure!(!m.centrosymmetric(), "中心对称模型不能测定绝对结构");
    ensure!(d.format != 5, "绝对结构商值法需要分离的 Friedel 反射对");
    let sc = Scatter::new(m)?;
    let min = o["minimum_sum_significance"].as_f64().unwrap_or(5.);
    ensure!(min >= 0., "显著性不能为负");
    let p1 = Model::new("P1", m.cell.clone(), vec![Op::identity()]);
    let merge = if o["merge"] == true { m } else { &p1 };
    let rows = reflections::merge(merge, &d.usable(m), false)
        .rows
        .into_iter()
        .map(|r| (r.h, r))
        .collect::<BTreeMap<_, _>>();
    let (mut xy, mut xx) = (0., 0.);
    let mut points = vec![];
    for (&h, r) in &rows {
        let mate = reflections::canonical(&merge.ops, neg(h), false);
        if mate >= h {
            continue;
        }
        let Some(b) = rows.get(&mate) else { continue };
        let sum = r.i + b.i;
        if sum <= min * r.sig.hypot(b.sig) {
            continue;
        }
        if let Some(t) = &m.tsc {
            t.check(m, h)?;
            t.check(m, neg(h))?
        }
        let u = sc.fc(h).norm_sqr();
        let w = sc.fc(neg(h)).norm_sqr();
        let var = 4. * ((b.i * r.sig).powi(2) + (r.i * b.sig).powi(2)) / sum.powi(4);
        if var <= 0. || u + w < 1e-14 {
            continue;
        }
        let x = (u - w) / (u + w);
        let y = (r.i - b.i) / sum;
        xx += x * x / var;
        xy += x * y / var;
        points.push((h, x, y, var))
    }
    let n = points.len();
    ensure!(n >= 3, "可用的 Friedel 反射对少于 3 对，请导入未合并数据");
    ensure!(xx > 1e-12, "模型中没有可区分的反常散射信号");
    let slope = xy / xx;
    let chi = points
        .iter()
        .map(|(_, x, y, v)| (y - slope * x).powi(2) / v)
        .sum::<f64>();
    let su = 0.5 / xx.sqrt();
    let reduced = chi / (n - 1) as f64;
    Ok(
        json!({"method":"Friedel quotient slope","x":(1.-slope)/2.,"n_friedel_pairs":n,
        "standard_uncertainty_conditional":su,"standard_uncertainty_scaled":su*reduced.sqrt(),
        "chi_square":chi,"degrees_of_freedom":n-1,"minimum_sum_significance":min,"merge_symmetry":o["merge"]==true,
        "pair_hkl":points.iter().map(|a|a.0).collect::<Vec<_>>(),"q_calculated":points.iter().map(|a|a.1).collect::<Vec<_>>(),
        "q_observed":points.iter().map(|a|a.2).collect::<Vec<_>>(),"q_sigma":points.iter().map(|a|a.3.sqrt()).collect::<Vec<_>>() }),
    )
}

/// Linear beta = scale * [1-alpha, alpha]. The minimum on each boundary
/// is compared explicitly, so a negative fraction cannot improve the score.
fn fit(rows: &[Reflection], a: &[f64], b: &[f64]) -> Value {
    let (mut aa, mut ab, mut bb, mut ya, mut yb, mut yy) = (0., 0., 0., 0., 0., 0.);
    for ((q, &x), &z) in rows.iter().zip(a).zip(b) {
        let w = 1. / q.sig.powi(2);
        aa += w * x * x;
        bb += w * z * z;
        ab += w * x * z;
        ya += w * x * q.i;
        yb += w * z * q.i;
        yy += w * q.i * q.i;
    }
    let det = aa * bb - ab * ab;
    if det < 1e-10 * aa * bb || aa <= 0. || bb <= 0. || yy <= 0. {
        return json!({"identifiable":false,"reason":"两畴的计算强度线性相关或强度为零"});
    }
    let (x, z) = ((ya * bb - yb * ab) / det, (yb * aa - ya * ab) / det);
    let k = (ya / aa).max(0.);
    let second = (yb / bb).max(0.);
    let (u, v) = if x >= 0. && z >= 0. {
        (x, z)
    } else if aa * k * k >= bb * second * second {
        (k, 0.)
    } else {
        (0., second)
    };
    let scale = u + v;
    if scale <= 1e-10 {
        return json!({"identifiable":false,"reason":"没有正的强度比例因子"});
    }
    let mut chi0 = 0.;
    let mut chi = 0.;
    let mut num0 = 0.;
    let mut num = 0.;
    let mut den = 0.;
    for ((q, &x), &z) in rows.iter().zip(a).zip(b) {
        let f0 = x * k;
        let f = u * x + v * z;
        chi0 += ((q.i - f0) / q.sig).powi(2);
        chi += ((q.i - f) / q.sig).powi(2);
        if q.i > 2. * q.sig {
            num0 += (q.i.sqrt() - f0.sqrt()).abs();
            num += (q.i.sqrt() - f.sqrt()).abs();
            den += q.i.sqrt();
        }
    }
    let alpha = v / scale;
    let sigma = ((v * v * bb + u * u * aa + 2. * u * v * ab) / det).sqrt() / scale.powi(2);
    json!({"identifiable":true,"fraction":alpha,"scale":scale,"sigma_conditional":sigma,
        "fraction_unconstrained":((x+z).abs()>1e-14).then(||z/(x+z)),"boundary":u==0.||v==0.,
        "weighted_correlation":ab/(aa*bb).sqrt(),"r1_single":(den>0.).then(||num0/den),"r1":(den>0.).then(||num/den),
        "delta_chi_square":chi0-chi,"chi_square":chi,"wR2_single":(chi0/yy).sqrt(),"wR2":(chi/yy).sqrt()})
}
pub fn screen(m: &Model, d: &Data, o: &Value, cancel: &AtomicBool) -> Result<Value> {
    ensure!(d.format == 4, "筛查完整重叠孪晶需要 HKLF 4");
    let tol = o["tolerance"].as_f64().unwrap_or(0.00001);
    let laws = if o["twin_laws"].is_array() {
        crate::native::observations::laws(m, o)?[1..].to_vec()
    } else {
        operators(m, tol)?
    };
    let input = d.usable(m);
    let p1 = Model::new("P1", m.cell.clone(), vec![Op::identity()]);
    let rows = reflections::merge(&p1, &input, false).rows;
    ensure!(!rows.is_empty(), "缺少有效观测");
    let positive = reflections::merge(m, &rows, true)
        .rows
        .into_iter()
        .filter(|q| !m.is_absent(q.h))
        .map(|r| (r.h, r))
        .collect();
    let l = l_test(m, &rows);
    let model = m.atoms.iter().any(|a| !a.is_q());
    let sc = if model { Some(Scatter::new(m)?) } else { None };
    let mut lookup = HashMap::<H, f64>::new();
    let mut factors = |op: M| -> Result<Vec<f64>> {
        let Some(sc) = &sc else { return Ok(vec![]) };
        let mut ys = Vec::with_capacity(rows.len());
        for (i, q) in rows.iter().enumerate() {
            if i % 128 == 0 {
                ensure!(!cancel.load(Ordering::Relaxed), "计算已取消")
            }
            let h = reflections::canonical(&m.ops, act(op, q.h), false);
            if lookup.len() > 1_500_000 {
                lookup.clear()
            }
            if let Some(t) = &m.tsc
                && !lookup.contains_key(&h)
            {
                t.check(m, h)?
            }
            ys.push(*lookup.entry(h).or_insert_with(|| sc.fc(h).norm_sqr()));
        }
        Ok(ys)
    };
    let first = factors(M::identity())?;
    let mut results = vec![];
    for r in laws {
        ensure!(!cancel.load(Ordering::Relaxed), "计算已取消");
        let other = factors(r)?;
        let mut row = if model {
            fit(&rows, &first, &other)
        } else {
            json!({"identifiable":false,"reason":"待载入原子模型"})
        };
        row["matrix"] = json!(lattice::rows(r));
        row["order"] = json!(order(m, r));
        row["h_test"] = h_test(m, &positive, r);
        row["metric_error"] = json!(symmetry::strain(m.cell.inv.transpose(), r));
        row["normalizes_point_group"] = json!(normal(m, r));
        row["inversion"] = json!(has(m, -r));
        results.push(row)
    }
    let key = |v: &Value| v["chi_square"].as_f64().unwrap_or(f64::INFINITY);
    results.sort_by(|a, b| key(a).total_cmp(&key(b)));
    Ok(
        json!({"observations":input.len(),"unique":rows.len(),"model":model,"tolerance":tol,
        "l_test":l,"laws":results,"method":"fixed model, weighted nonnegative intensity fit, conditional errors"}),
    )
}
pub fn component_count(d: &Data) -> Result<usize> {
    ensure!(d.format == 5 && !d.rows.is_empty(), "需要 HKLF 5 数据");
    ensure!(
        d.rows.last().is_some_and(|r| r.batch > 0),
        "重叠组没有正的结束分量"
    );
    ensure!(
        d.rows
            .iter()
            .all(|q| (1..=128).contains(&q.batch.unsigned_abs())),
        "HKLF 5 分量需为 ±1 至 ±128"
    );
    Ok(d.rows
        .iter()
        .map(|q| q.batch.unsigned_abs() as usize)
        .max()
        .unwrap())
}
/// Convert a single fully overlapping intensity to one signed HKLF5 group.
pub fn overlap(m: &Model, d: &Data, o: &Value) -> Result<Data> {
    ensure!(d.format == 4, "原数据已经是分畴观测");
    let ops = crate::native::observations::laws(m, o)?;
    ensure!(ops.len() > 1, "请使用 TWIN 指定至少一个附加畴");
    let mut rows = vec![];
    for r in &d.rows {
        for (i, op) in ops.iter().enumerate().rev() {
            let mut q = *r;
            q.h = act(*op, r.h);
            q.batch = if i == 0 { 1 } else { -(i as i32 + 1) };
            q.fc = None;
            q.phase = None;
            rows.push(q)
        }
    }
    Ok(Data {
        name: "overlap.hkl".into(),
        format: 5,
        rows,
        notes: vec![format!("{} 个整格孪晶分量", ops.len())],
    })
}
/// Extract independent reflections or estimate separated intensities.
/// For model proportional splitting the full I and sigma are multiplied by
/// Fc_i² / sum(alpha_j Fc_j²), yielding an unscaled single-domain estimate.
pub fn separate(m: &Model, d: &Data, domain: usize, proportional: bool) -> Result<Data> {
    let count = component_count(d)?;
    ensure!((1..=count).contains(&domain), "可用畴号为 1 至 {count}");
    let sc = proportional.then(|| Scatter::new(m)).transpose()?;
    let frac = if proportional {
        crate::native::observations::fractions(m, &Value::Null, count)?
    } else {
        vec![1.; count]
    };
    let mut rows = vec![];
    let mut skipped = 0;
    for items in d.rows.split_inclusive(|r| r.batch > 0) {
        let terminal = items.last().unwrap();
        if items.iter().any(|r| r.excluded || m.omit.contains(&r.h)) || terminal.sig <= 0. {
            continue;
        }
        let relevant = items
            .iter()
            .filter(|r| r.batch.unsigned_abs() as usize == domain)
            .collect::<Vec<_>>();
        if relevant.is_empty() {
            continue;
        }
        if !proportional && items.len() != 1 {
            skipped += 1;
            continue;
        }
        let sum = if let Some(sc) = &sc {
            if let Some(tab) = &m.tsc {
                for it in items {
                    tab.check(m, it.h)?
                }
            }
            items
                .iter()
                .map(|r| frac[r.batch.unsigned_abs() as usize - 1] * sc.fc(r.h).norm_sqr())
                .sum::<f64>()
        } else {
            1.
        };
        if sum < 1e-12 {
            skipped += 1;
            continue;
        }
        for r in relevant {
            let w = sc.as_ref().map_or(1., |sc| sc.fc(r.h).norm_sqr() / sum);
            if w > 0. {
                rows.push(Reflection::new(r.h, w * terminal.i, w * terminal.sig))
            }
        }
    }
    ensure!(
        !rows.is_empty(),
        "没有该畴的独立强度，重叠组可用 detwin 按模型分配"
    );
    let note = if proportional {
        "按模型 Fc² 与畴分数拆分重叠强度，σ 仅传播观测误差"
    } else {
        "保留未重叠观测"
    };
    Ok(Data {
        name: format!("domain-{domain}.hkl"),
        format: 4,
        rows,
        notes: vec![format!("畴 {domain}，{note}，跳过 {skipped} 组")],
    })
}
/// Invert I1=(1-a)J1+aJ2 and I2=(1-a)J2+aJ1 for complete pairs.
pub fn detwin_pairs(m: &Model, d: &Data) -> Result<Data> {
    let law = crate::native::observations::laws(m, &Value::Null)?;
    ensure!(
        d.format == 4 && law.len() == 2 && order(m, law[1]) == Some(2) && normal(m, law[1]),
        "代数去孪晶需要二阶且保持点群的双畴矩阵"
    );
    ensure!(
        m.cards.iter().any(|s| crate::io::shelx::key(s) == "BASF"),
        "请先精修或输入 BASF"
    );
    let fractions = crate::native::observations::fractions(m, &Value::Null, 2)?;
    let [a, b] = [fractions[0], fractions[1]];
    ensure!((a - b).abs() > 1e-5, "两畴比例接近 1:1，无法稳定地代数分离");
    let data = reflections::merge(m, &d.usable(m), false)
        .rows
        .into_iter()
        .map(|r| (r.h, r))
        .collect::<BTreeMap<_, _>>();
    let mut rows = vec![];
    let mut missing = 0;
    for (&h, r) in &data {
        let k = reflections::canonical(&m.ops, act(law[1], h), false);
        if k == h {
            rows.push(*r);
            continue;
        }
        if let Some(t) = data.get(&k) {
            let i = (a * r.i - b * t.i) / (a - b);
            let sig = (a * r.sig).hypot(b * t.sig) / (a - b).abs();
            rows.push(Reflection::new(h, i, sig))
        } else {
            missing += 1
        }
    }
    ensure!(!rows.is_empty(), "没有完整的孪晶反射对");
    Ok(Data {
        name: "detwinned.hkl".into(),
        rows,
        format: 4,
        notes: vec![format!(
            "二阶代数去孪晶，跳过 {missing} 个未配对指数，σ 按固定畴分数传播"
        )],
    })
}
