use crate::{
    crystal::*,
    io::shelx,
    reflections::{self, Data},
    scattering,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::collections::BTreeMap;

pub(super) fn matrix(m: M) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| m[(i, j)]))
}
use super::pro_restraints::{Bridge, Channel};
fn controls(m: &Model, notes: &mut Vec<String>) -> Result<(Vec<Value>, Option<Bridge>)> {
    use crate::native::{ls, params, restraint};
    let mut constraints = vec![];
    let mut work = ls::clean(m);
    work.cards = crate::io::scoped::cards(&work)?;
    let map = params::lookup(&work);
    let soft = work
        .cards
        .iter()
        .any(|l| restraint::supported(&shelx::key(l)));
    for line in &work.cards {
        let kind = shelx::key(line);
        if restraint::supported(&kind) {
            continue;
        }
        match kind.as_str() {
            "EXYZ" | "EADP" => {
                let tokens = line.split_whitespace().skip(1).collect::<Vec<_>>();
                let ids = params::atom_tokens(&work, &map, &tokens)
                    .with_context(|| format!("无法解析 {line} 的位点"))?;
                ensure!(ids.len() >= 2, "需要至少两个位点 {line}");
                let names = ids
                    .into_iter()
                    .map(|id| work.atoms[id].key())
                    .collect::<Vec<_>>();
                constraints.push(
                    json!({"type":if kind=="EXYZ"{"equal_xyz"}else{"equal_adp"},"atoms":names}),
                );
            }
            "ANIS" | "HFIX" | "HOPE" | "TWST" | "BEDE" | "LONE" | "NCSY" if soft => (),
            "FRAG" | "ANIS" | "HFIX" | "HOPE" | "TWST" | "BEDE" | "LONE" | "NCSY" => {
                notes.push(format!("沿用当前位点，Pro 本次保留指令 {line}"))
            }
            _ => (),
        }
    }
    let program = if soft {
        Bridge::new(&work, notes)?
    } else {
        None
    };
    Ok((constraints, program))
}
/// Construct one physical occupancy function per SHELX SOF, grouped by
/// variable number. The multiplicity ratio includes special positions.
fn shelx_projection(m: &Model, o: &Value, structure: &mut Value) -> Result<Value> {
    let mut grouped = BTreeMap::<usize, Vec<Value>>::new();
    let mut riders = vec![];
    let mut fixed_xyz = BTreeMap::new();
    let mut pivot = None::<&Atom>;
    let riding = o["hydrogens"] == "riding";
    let respect = o["controls"] != false;
    let sites = structure["atoms"].as_array_mut().unwrap();
    for (a, site) in m.atoms.iter().filter(|a| !a.is_q()).zip(sites) {
        if respect && let Some(raw) = a.sof.filter(|v| v.abs() >= 20.) {
            let n = (raw.abs() / 10.) as usize;
            let slope = (raw % 10.) * m.ops.len() as f64 / m.mult(a.p) as f64;
            let offset = if raw < 0. { -slope } else { 0. };
            let value = *m.fvar.get(n - 1).context("占位代码指向未定义的 FVAR")?;
            ensure!(
                (a.occ - offset - slope * value).abs() < 1e-6,
                "{} 占位与 FVAR {n} 不一致",
                a.key()
            );
            site["refine_occupancy"] = json!(false);
            if slope.abs() > 1e-12 {
                grouped
                    .entry(n)
                    .or_default()
                    .push(json!({"label":a.key(),"slope":slope,"offset":offset}));
            }
        }
        if o["xyz"] != false && (!a.is_h() || o["hydrogens"] == "free") {
            let fixed = (0..3).filter(|&k| a.fixed[k]).collect::<Vec<_>>();
            if (1..3).contains(&fixed.len()) {
                site["refine_xyz"] = json!(true);
                fixed_xyz.insert(a.key(), fixed);
            }
        }
        if !a.is_h() {
            pivot = Some(a);
            continue;
        }
        if !riding {
            continue;
        }
        let follow = a.afix != 0 && a.fixed[..3].iter().all(|v| !*v) && o["xyz"] != false;
        let ratio = a
            .u_link
            .map(|v| -v)
            .filter(|&v| v > 0. && o["adp"] != false);
        if follow || ratio.is_some() {
            let parent = pivot.with_context(|| format!("{} 的骑乘母原子缺失", a.key()))?;
            ensure!(
                !follow || (m.cell.a * (parent.p - a.p)).norm() < 2.1,
                "{} 与其母原子 {} 距离过长",
                a.key(),
                parent.key()
            );
            riders.push(json!({"label":a.key(),"parent":parent.key(),"multiplier":ratio,"follow_xyz":follow}));
        }
    }
    let mut occupancies = vec![];
    for (n, terms) in grouped {
        let shared = m.atoms.iter().any(|a| {
            a.coord_code
                .iter()
                .chain(&a.u_code)
                .flatten()
                .any(|r| r.abs() as usize / 10 == n)
        });
        if shared {
            continue;
        } // Processed by the full coordinate and Uij parameterization.
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for entry in &terms {
            let a = entry["slope"].as_f64().unwrap();
            let b = entry["offset"].as_f64().unwrap();
            let (x, y) = (-b / a, (1. - b) / a);
            lo = lo.max(x.min(y));
            hi = hi.min(x.max(y));
        }
        let v = m.fvar[n - 1];
        ensure!(
            lo < hi && v >= lo - 1e-9 && v <= hi + 1e-9,
            "FVAR {n} 的占位超出 0 到 1"
        );
        occupancies
            .push(json!({"number":n,"value":v.clamp(lo,hi),"lower":lo,"upper":hi,"terms":terms}));
    }
    Ok(json!({"occupancies":occupancies,"riders":riders,"fixed_xyz":fixed_xyz}))
}
pub fn structure(m: &Model, o: &Value, cons: &[Value]) -> Value {
    let params = m.cell.params;
    let mut atoms = vec![];
    for a in &m.atoms {
        if a.is_q() {
            continue;
        }
        let [fp, fpp] = scattering::site_dispersion(m, a);
        let h_fixed = a.is_h() && o["hydrogens"].as_str() != Some("free");
        let linked = cons.iter().any(|item| {
            item["type"]
                .as_str()
                .is_some_and(|x| x.contains("occupancy"))
                && item["atoms"]
                    .as_array()
                    .is_some_and(|v| v.contains(&json!(a.key())))
        });
        let pos = !a.fixed[..3].iter().any(|&q| q) && !h_fixed && o["xyz"] != false;
        let thermal =
            !a.fixed[4] && a.u_code.iter().all(Option::is_none) && !h_fixed && o["adp"] != false;
        let occ = (!a.fixed[3] || linked || o["occupancy"] == true) && !h_fixed;
        let u = a.aniso.map(|u| matrix(m.cell.cart_u(u)));
        atoms.push(json!({"label":a.key(),"element":if a.el=="D"{"H"}else{&a.el},"frac":a.p,"occupancy":a.occ,"u_iso":a.u,"u_aniso":u,
         "f_prime":fp,"f_double_prime":fpp,"refine_xyz":pos,"refine_u":thermal,"refine_occupancy":occ}));
    }
    json!({"schema_version":1,"cell":{"a":params[0],"b":params[1],"c":params[2],"alpha":params[3],"beta":params[4],"gamma":params[5]},
        "atoms":atoms,"spacegroup":m.group,"sym_ops":m.ops.iter().map(Op::xyz).collect::<Vec<_>>(),"wavelength":m.wavelength})
}
pub fn request(m: &Model, d: Option<&Data>, action: &str, o: &Value) -> Result<Value> {
    request_with_fab(m, d, None, action, o)
}
/// Correction parameters are evaluated by the isolated Pro adapter. Index
/// expansion is shared with the Rust kernel, including non-symmorphic phases.
fn corrections(
    m: &Model,
    d: &Data,
    fab: Option<&str>,
    o: &Value,
    action: &str,
    weight: crate::weighting::Scheme,
    notes: &mut Vec<String>,
) -> Result<Value> {
    let mut spec = json!({});
    let mut names = vec![];
    for k in ["SWAT", "EXTI", "ABIN"] {
        let Some(l) = m.cards.iter().find(|l| shelx::key(l) == k) else {
            continue;
        };
        let vals = values(&l.split_whitespace().skip(1).collect::<Vec<_>>())?;
        names.push(k);
        match k {
            "ABIN" => {
                ensure!(
                    vals.iter().all(|x| *x == 0.),
                    "含自由变量的 ABIN 请选择 SHELXL"
                );
                let factors = crate::native::observations::solvent(
                    m,
                    fab.context("ABIN 指令需要配套的 FAB 文件")?,
                )?;
                let obs = crate::native::observations::Observations::new(m, d, o)?;
                let mut partial = BTreeMap::new();
                let mut matched = vec![0usize; obs.fractions.len()];
                let mut total = vec![0usize; obs.fractions.len()];
                // Use the *merged* indices in the prediction plan. Restricting
                // to the original HKL file would lose symmetry mates.
                for r in &obs.data {
                    for &(domain, h) in &r.components {
                        total[domain] += 1;
                        if let Some(&f) = factors.get(&h) {
                            partial.insert(h, f);
                            matched[domain] += 1;
                        }
                    }
                }
                ensure!(!partial.is_empty(), "FAB 与当前观测没有匹配的反射指标");
                if matched != total {
                    let coverage = matched
                        .iter()
                        .zip(&total)
                        .map(|(n, t)| format!("{n}/{t}"))
                        .collect::<Vec<_>>()
                        .join("、");
                    notes.push(format!(
                        "各畴 FAB 指标匹配数为 {coverage}。未列出的部分结构因子采用零值"
                    ))
                }
                spec["coverage"] = json!({"matched":matched,"total":total});
                spec["fab"] = json!(
                    partial
                        .into_iter()
                        .map(|([h, k, l], z)| (h, k, l, z.re, z.im))
                        .collect::<Vec<_>>()
                )
            }
            "SWAT" => {
                ensure!(vals.len() <= 2, "SWAT g U");
                let u = vals.get(1).copied().unwrap_or(2.);
                ensure!(u >= 0., "SWAT 的 U 应为非负数");
                spec["swat"] = json!([vals.first().copied().unwrap_or_default(), u]);
            }
            _ => {
                ensure!(vals.len() <= 1, "EXTI [x]");
                spec["exti"] = json!(vals.first().copied().unwrap_or_default())
            }
        }
    }
    if weight.0[2..] != crate::weighting::SIGMA.0[2..]
        || action == "joint-refine" && weight != crate::weighting::SIGMA
    {
        spec["wght"] = json!(weight.0);
        names.push("WGHT");
    }
    if names.is_empty() {
        return Ok(Value::Null);
    }
    spec["fit"] = json!(o["controls"] != false);
    notes.push(format!(
        "Studio 为 Pro 提供 {} 的计算与参数传递",
        names.join("、")
    ));
    Ok(spec)
}
pub fn request_with_fab(
    m: &Model,
    d: Option<&Data>,
    fab: Option<&str>,
    action: &str,
    o: &Value,
) -> Result<Value> {
    Ok(prepare(m, d, fab, action, o)?.0)
}
pub(super) fn prepare(
    m: &Model,
    d: Option<&Data>,
    fab: Option<&str>,
    action: &str,
    o: &Value,
) -> Result<(Value, Option<Channel>)> {
    ensure!(
        matches!(action, "capabilities" | "inspect" | "symmetry")
            || m.probe() == crate::radiation::Probe::Xray && !m.nonstandard_sfac(),
        "当前 Pro 适配器使用 IT92 X 射线散射因子。请选择 Rust 计算中子、电子或自定义 SFAC。"
    );
    if matches!(action, "refine" | "joint-refine") {
        ensure!(m.tsc.is_none(), "TSC 散射表请使用 Rust 精修");
    }
    if action == "absolute" {
        ensure!(!m.centrosymmetric(), "中心对称空间群没有可区分的绝对结构")
    }
    let mut options = if o.is_object() { o.clone() } else { json!({}) };
    if matches!(action, "refine" | "joint-refine")
        && options["hydrogens"].is_null()
        && options["controls"] != false
        && m.atoms
            .iter()
            .any(|a| a.is_h() && (a.afix != 0 || a.u_link.is_some()))
    {
        options["hydrogens"] = json!("riding");
    }
    if action == "guest" {
        super::guest::configure(m, &mut options)?
    }
    if action == "twin-solve" {
        let laws = crate::native::observations::laws(m, o)?;
        ensure!(
            laws.len() == 2
                && (laws[1] * laws[1] - M::identity()).norm() < 1e-6
                && (laws[1] + M::identity()).norm() > 1e-6,
            "P1 孪晶求解需要非反演的二阶矩阵"
        );
        options["twin_laws"] = json!([matrix(laws[1])]);
    }
    if action == "joint-refine" {
        let data = d.context("请同时载入 HKLF 5")?;
        let count = data
            .rows
            .iter()
            .map(|r| r.batch.unsigned_abs() as usize)
            .max()
            .unwrap_or(0);
        ensure!((1..=128).contains(&count), "HKLF 5 畴数无效");
        let mut f = crate::native::observations::fractions(m, o, count)?;
        let total = f.iter().sum::<f64>();
        for v in &mut f {
            *v /= total
        }
        options["fractions"] = json!(f);
    }
    let o = &options;
    let mut notes = vec![];
    let (mut cons, bridge) =
        if matches!(action, "refine" | "joint-refine") && o["controls"] != false {
            controls(m, &mut notes)?
        } else {
            (vec![], None)
        };
    if o["controls"] == false {
        notes.push("使用独立原子参数，未传入 SHELX 限制".into())
    }
    let rest = o["restraints"].as_array().cloned().unwrap_or_default();
    if let Some(a) = o["constraints"].as_array() {
        cons.extend(a.clone())
    }
    if m.atoms.iter().any(|x| x.is_h())
        && !matches!(o["hydrogens"].as_str(), Some("free" | "riding"))
        && matches!(action, "refine" | "joint-refine")
    {
        notes.push("本轮在 Pro 中固定氢的坐标和 U，SHELX 骑乘组保留在输入副本".into());
    }
    let mut model = structure(m, o, &cons);
    let mut projection = if matches!(action, "refine" | "joint-refine") {
        shelx_projection(m, o, &mut model)?
    } else {
        Value::Null
    };
    let motion = super::pro_motion::Motion::new(m, o, &mut model, &mut projection, &mut notes)?;
    if projection.is_object() && motion.is_none() {
        if let Some(v) = projection["occupancies"]
            .as_array()
            .filter(|a| !a.is_empty())
        {
            notes.push(format!("按 SHELX 关联精修 {} 个占位自由变量", v.len()))
        }
        if let Some(v) = projection["riders"].as_array().filter(|a| !a.is_empty()) {
            notes.push(format!("{} 个氢随母原子平移或按 Ueq 倍率更新", v.len()))
        }
    }
    if projection.is_object()
        && o["controls"] != false
        && m.cards.iter().any(|l| shelx::key(l) == "RADP")
    {
        let constraints =
            crate::native::shared::pro_parameters(m, &mut model, &cons, o["adp"] != false)?;
        notes.push(format!(
            "按 {} 项旋转约束传递 ADP 和标准不确定度",
            constraints.len()
        ));
        projection["rotations"] = json!(constraints);
    }
    if action == "solve" || action == "autosolve" || action == "twin-solve" {
        model["atoms"] = json!([]);
    }
    let weight = crate::weighting::Scheme::active(m)?;
    let [a, b, ..] = weight.0;
    let corr = if matches!(action, "refine" | "joint-refine") {
        corrections(
            m,
            d.context("请同时载入 HKL 或 FCF")?,
            fab,
            o,
            action,
            weight,
            &mut notes,
        )?
    } else {
        Value::Null
    };
    let mut params = json!({"max_nfev":o["cycles"].as_u64().unwrap_or(if action=="autosolve"{200}else{12}).clamp(1,500),"weight_cycles":o["weight_cycles"].as_u64().unwrap_or(4).clamp(1,16),
        "weight_a":if action=="joint-refine"{0.}else{a},"weight_b":if action=="joint-refine"{0.}else{b}});
    if let Some(overrides) = o["parameters"].as_object() {
        for (k, v) in overrides {
            params[k] = v.clone()
        }
    }
    if matches!(action, "refine" | "joint-refine") && o["cycles"] == 0 {
        params["max_nfev"] = json!(1);
        params["weight_cycles"] = json!(1);
        notes.push("零轮评估，按当前参数计算衍射和限制残差".into())
    }
    if action == "refine" {
        let laws = crate::native::observations::laws(m, o)?;
        if laws.len() > 1 {
            let frac = crate::native::observations::fractions(m, o, laws.len())?;
            params["twin_laws"] = json!(laws[1..].iter().copied().map(matrix).collect::<Vec<_>>());
            params["refine_twin_fractions"] = json!(o["fit_fractions"] != false);
            params["twin_fractions"] = json!(frac);
            if o["merge"] != false {
                notes.push("按孪晶法则联合预测各畴强度，保留逐条观测".into())
            }
        }
    }
    let mut elements = vec![];
    if matches!(action, "solve" | "autosolve" | "twin-solve") {
        if let Some(t) = o["elements"].as_array() {
            for x in t {
                elements.push(strict_symbol(x.as_str().context("元素列表无效")?)?)
            }
        } else {
            let c = if m.sfac.is_empty() || m.sfac.len() != m.unit.len() {
                m.counts()
            } else {
                m.sfac.iter().cloned().zip(m.unit.iter().copied()).collect()
            };
            for (k, n) in c {
                if k == "H" || k == "D" {
                    continue;
                }
                ensure!(
                    (0.0..=256.).contains(&n) && (n - n.round()).abs() < 0.02,
                    "请提供用于求解的整数晶胞成分"
                );
                elements.extend(std::iter::repeat_n(k, n.round() as usize));
            }
        }
        ensure!(
            !elements.is_empty() && elements.len() <= 256,
            "请提供 1 到 256 个晶胞非氢原子"
        );
    }
    let trials = o["trials"].as_u64().unwrap_or(4).clamp(1, 256);
    let phase = json!({"trials":trials,"iterations":o["iterations"].as_u64().unwrap_or(350).clamp(1,10000),"keep":trials.min(3),
        "algorithm":o["algorithm"].as_str().unwrap_or("hybrid"),"seed":o["seed"].as_u64().unwrap_or(1729)});
    let mut reflections = Value::Null;
    let mut overlaps = vec![];
    if action != "inspect" && action != "capabilities" {
        let d = d.context("请同时载入 HKL 或 FCF")?;
        if action == "joint-refine" {
            ensure!(
                d.format == 5 && o["same_phase"] == true,
                "请选择同一物相的 HKLF 5 畴，确认后再进行联合精修"
            );
            let mut hs = vec![];
            let mut ids = vec![];
            let mut omit = false;
            for r in &d.rows {
                ensure!(
                    r.batch != 0 && r.batch.unsigned_abs() <= 128,
                    "HKLF 5 分量编号无效"
                );
                ids.push(r.batch.unsigned_abs() - 1);
                hs.push(r.h);
                omit |= r.excluded || m.omit.contains(&r.h);
                if r.batch > 0 {
                    if !omit && r.sig > 0. {
                        overlaps.push(json!({"hkl":hs,"domain_ids":ids,"R":[vec![1./r.sig;hs.len()]],"z":[r.i/r.sig]}))
                    }
                    hs.clear();
                    ids.clear();
                    omit = false;
                }
            }
            ensure!(
                hs.is_empty() && !overlaps.is_empty(),
                "没有完整的 HKLF 5 观测组"
            );
        } else {
            ensure!(d.format != 5, "请使用 joint-refine 处理 HKLF 5");
            let shelx_merge = action == "refine" && reflections::shelx_merge(m, o)?;
            let mut rows = if action == "refine" {
                let single = !params["twin_laws"].is_array();
                let mut rows = d.fit_rows(m, shelx_merge, single && o["merge"] != false);
                if single {
                    rows.retain(|x| !m.is_absent(x.h))
                }
                rows
            } else {
                d.usable_for(m, shelx_merge)
            };
            ensure!(!rows.is_empty(), "没有可用的反射");
            if matches!(action, "solve" | "autosolve") && m.ops.len() > 1 && o["expand"] == true {
                let mut all = vec![];
                for r in &rows {
                    for op in &m.ops {
                        let mut n = *r;
                        n.h = op.reciprocal(r.h);
                        all.push(n)
                    }
                }
                rows = reflections::merge(
                    &Model::new("P1", m.cell.clone(), vec![Op::identity()]),
                    &all,
                    true,
                )
                .rows;
            }
            reflections = json!({"hkl":rows.iter().map(|x|x.h).collect::<Vec<_>>(),"intensity":rows.iter().map(|x|x.i).collect::<Vec<_>>(),"sigma":rows.iter().map(|x|x.sig).collect::<Vec<_>>()});
        }
    }
    let program = bridge
        .as_ref()
        .map(|q| q.description(m, &projection, &mut notes))
        .transpose()?;
    Ok((
        json!({"schema":"studio.engine/1","action":action,"structure":model,"reflections":reflections,"options":o,"parameters":params,"phase":phase,
        "elements":elements,"overlaps":overlaps,"restraints":rest,"constraints":cons,"shelx_parameters":projection,"corrections":corr,"shelx_restraints":program,"notes":notes}),
        Channel::new(bridge, motion),
    ))
}
pub fn to_model(input: &Model, body: &Value, refine: bool) -> Result<Model> {
    let c = &body["cell"];
    let mut p = [0.; 6];
    for (i, k) in ["a", "b", "c", "alpha", "beta", "gamma"].iter().enumerate() {
        p[i] = c[k].as_f64().context("引擎缺少晶胞参数")?
    }
    let cell = Cell::new(p)?;
    let ops = if let Some(x) = body["sym_ops"].as_array() {
        x.iter()
            .map(|v| Op::parse(v.as_str().context("无效对称操作")?))
            .collect::<Result<Vec<_>>>()?
    } else {
        group_ops(group(body["spacegroup"].as_str().unwrap_or("P 1")).context("未知的求解空间群")?)
    };
    let mut m = if refine {
        let mut state = crate::edit::State::new(input.clone(), None);
        let indices = input
            .atoms
            .iter()
            .enumerate()
            .filter_map(|(i, a)| a.is_q().then_some(i))
            .collect::<Vec<_>>();
        if !indices.is_empty() {
            crate::edit::edit_atoms::remove(&mut state, &indices)
        }
        state.model
    } else {
        Model::new(&input.title, cell, ops)
    };
    m.wavelength = body["wavelength"].as_f64().unwrap_or(input.wavelength);
    let atoms = body["atoms"].as_array().context("引擎未返回原子模型")?;
    let old = if refine {
        m.atoms
            .iter()
            .filter(|a| !a.is_q())
            .cloned()
            .map(|a| (a.key(), a))
            .collect::<BTreeMap<_, _>>()
    } else {
        BTreeMap::new()
    };
    if refine {
        ensure!(old.len() == atoms.len(), "返回的原子数与初始模型不一致");
        let order = atoms
            .iter()
            .map(|a| {
                m.atoms
                    .iter()
                    .position(|x| x.key() == a["label"])
                    .context("精修返回未知位点")
            })
            .collect::<Result<Vec<_>>>()?;
        if order.iter().enumerate().any(|(i, &j)| i != j) {
            let mut state = crate::edit::State::new(m, None);
            crate::edit::edit_atoms::reorder(&mut state, &order);
            m = state.model;
        }
        m.xyz_cov = None;
    }
    m.atoms.clear();
    for x in atoms {
        let label = x["label"].as_str().context("缺少原子名称")?;
        let el = strict_symbol(x["element"].as_str().context("缺少元素")?)?;
        let mut a = if refine {
            old.get(label).context("精修返回未知位点")?.clone()
        } else {
            Atom::new(label, &el, V::zeros())
        };
        a.p = serde_json::from_value(x["frac"].clone())?;
        a.occ = x["occupancy"].as_f64().unwrap_or(1.);
        a.u = x["u_iso"].as_f64().unwrap_or(0.04);
        a.sigma = None;
        if !x["u_aniso"].is_null() {
            let u: [[f64; 3]; 3] = serde_json::from_value(x["u_aniso"].clone())?;
            let t = M::from_fn(|i, j| u[i][j]);
            a.aniso = Some(m.cell.cif_u(t));
            a.u = t.trace() / 3.;
        } else {
            a.aniso = None
        }
        m.atoms.push(a);
    }
    if m.atoms.is_empty() {
        bail!("返回的模型为空")
    }
    if !refine {
        m.fix_unit();
        m.z = input.z
    }
    m.metrics = Metrics::default();
    m.validate()?;
    Ok(m)
}

/// Map Pro output back to the SHELX independent variables and the CIF basis.
/// Fixed hydrogen coordinates stay fixed. For the return trip through RES the
/// thermal multiplier is adjusted to reproduce the actual refined Uiso.
pub fn finalize(model: &mut Model, fit: &Value, o: &Value, notes: &mut Vec<String>) -> Result<()> {
    if let Some(vars) = fit["shelx_variables"].as_array() {
        for term in vars {
            let index = term["number"]
                .as_u64()
                .filter(|&n| n >= 2)
                .context("自由变量编号无效")? as usize
                - 1;
            *model
                .fvar
                .get_mut(index)
                .context("自由变量编号大于 FVAR 个数")? =
                term["value"].as_f64().context("缺少精修后的自由变量")?;
        }
    }
    if let Some(rows) = fit["rotated_adp"].as_array() {
        crate::native::shared::finish_pro(model, rows)?
    }
    if let Some(values) = fit["corrections"]["parameters"].as_object() {
        for (key, names) in [("EXTI", vec!["EXTI"]), ("SWAT", vec!["SWAT.g", "SWAT.U"])] {
            if !values.contains_key(names[0]) {
                continue;
            }
            let row = names
                .iter()
                .map(|name| {
                    values[*name]
                        .as_f64()
                        .context("修正项数值缺失")
                        .map(|v| format!("{v:.10}"))
                })
                .collect::<Result<Vec<_>>>()?;
            model.cards.retain(|l| shelx::key(l) != key);
            model.cards.push(format!("{key} {}", row.join(" ")))
        }
    }
    let n = model.atoms.len() * 3;
    model.xyz_cov = None;
    if let Some(a) = fit["xyz_covariance_lower"].as_array() {
        ensure!(a.len() == n * (n + 1) / 2, "坐标协方差矩阵大小不符");
        let v = a
            .iter()
            .map(|x| x.as_f64().context("坐标协方差无效"))
            .collect::<Result<Vec<_>>>()?;
        model.xyz_cov = Some(std::sync::Arc::new(v));
    }
    let mut vars = BTreeMap::<usize, Vec<(usize, f64)>>::new();
    for (i, a) in model.atoms.iter().enumerate() {
        if let Some(raw) = a.sof.filter(|r| r.abs() >= 20.) {
            let index = raw.abs() as usize / 10 - 1;
            let coeff = (raw % 10.).abs() * model.ops.len() as f64 / model.mult(a.p) as f64;
            if coeff > 1e-12 {
                let x = a.occ / coeff;
                vars.entry(index)
                    .or_default()
                    .push((i, if raw < 0. { 1. - x } else { x }));
            }
        }
    }
    for (index, entries) in vars {
        let v = entries[0].1;
        let pos_link = model.atoms.iter().any(|a| {
            a.coord_code
                .iter()
                .chain(&a.u_code)
                .flatten()
                .any(|x| x.abs() as usize / 10 == index + 1)
        });
        if entries.iter().all(|t| (t.1 - v).abs() < 1e-7)
            && model
                .fvar
                .get(index)
                .is_some_and(|x| !pos_link || (x - v).abs() < 1e-8)
        {
            model.fvar[index] = v
        } else {
            for (i, _) in entries {
                let a = &mut model.atoms[i];
                a.sof = None;
                a.fixed[3] = true;
            }
            notes.push(format!(
                "FVAR {} 与返回的占位不一致，保留精修值并解除该占位关联",
                index + 1
            ));
        }
    }
    let unit: [M; 6] = std::array::from_fn(|i| {
        let mut t = [0.; 6];
        t[i] = 1.;
        tensor(t)
    });
    let transform = unit.map(|u| model.cell.cif_u(u));
    let mut parent = None;
    let mut corrected = 0;
    let mut detached = 0;
    for a in &mut model.atoms {
        let key = a.key();
        let err = |name: &str| {
            fit["standard_uncertainties"][format!("{key}.{name}")]
                .as_f64()
                .filter(|&x| x > 0.)
        };
        let xyz = V::from(["x", "y", "z"].map(|s| err(s).unwrap_or_default()));
        a.sigma = (xyz.norm() > 0.).then_some(xyz);
        a.occ_su = err("occupancy");
        a.u_su = err("Uiso");
        a.aniso_su = None;
        if a.aniso.is_some() && fit["thermal_covariance_cart"][&key].is_array() {
            let c: [[f64; 6]; 6] =
                serde_json::from_value(fit["thermal_covariance_cart"][&key].clone())?;
            let projection = |weights: [f64; 6]| {
                let mut v = 0.;
                for i in 0..6 {
                    for j in 0..6 {
                        v += c[i][j] * weights[i] * weights[j]
                    }
                }
                v.max(0.).sqrt()
            };
            let mut errors = [0.; 6];
            for (j, v) in errors.iter_mut().enumerate() {
                *v = projection(transform.map(|t| t[j]))
            }
            if errors.iter().any(|&x| x > 0.) {
                a.aniso_su = Some(errors)
            }
            let eq = projection([1. / 3., 1. / 3., 1. / 3., 0., 0., 0.]);
            a.u_su = (eq > 0.).then_some(eq);
        }
        if a.is_h() && o["hydrogens"] == "free" {
            a.u_link = None;
            a.afix = 0;
        }
        if let Some(old) = a.u_link {
            let ratio = parent.map(|v: f64| -a.u / v);
            if let Some(u) = ratio.filter(|x| (-9.99999..=-0.5).contains(x)) {
                if (u - old).abs() > 1e-7 {
                    a.u_link = Some(u);
                    corrected += 1
                }
            } else {
                a.u_link = None;
                a.fixed[4] = true;
                detached += 1
            }
        } else {
            parent = Some(a.u)
        }
    }
    if corrected > 0 {
        notes.push(format!(
            "{corrected} 个固定 Uiso 的 SHELX 倍率按本轮母原子 Ueq 换算"
        ))
    }
    if detached > 0 {
        notes.push(format!("{detached} 个氢的 Uiso 用固定值写出"))
    }
    if let Some(frac) = fit["domain_fractions"]
        .as_array()
        .or_else(|| fit["twin_fractions"].as_array())
        .filter(|f| f.len() > 1)
    {
        let fractions = frac
            .iter()
            .map(|v| v.as_f64().context("孪晶分数缺失"))
            .collect::<Result<Vec<_>>>()?;
        model.cards.retain(|l| shelx::key(l) != "BASF");
        model.cards.push(format!(
            "BASF {}",
            fractions[1..]
                .iter()
                .map(|v| format!("{v:.8}"))
                .collect::<Vec<_>>()
                .join(" ")
        ));
        if let Some(laws) = o["twin_laws"].as_array().filter(|v| !v.is_empty()) {
            model.cards.retain(|l| shelx::key(l) != "TWIN");
            let mut ops = vec![];
            for v in laws {
                let a: [[f64; 3]; 3] = serde_json::from_value(v.clone())?;
                ops.push(M::from_fn(|r, c| a[r][c]))
            }
            let mut ref_law = ops[0];
            let same = ops.iter().all(|law| {
                let ok = (law - ref_law).norm() < 1e-6;
                ref_law *= ops[0];
                ok
            });
            if same {
                model.cards.push(format!(
                    "TWIN {} {}",
                    ops[0]
                        .transpose()
                        .as_slice()
                        .iter()
                        .map(|v| v.to_string())
                        .collect::<Vec<_>>()
                        .join(" "),
                    ops.len() + 1
                ))
            } else {
                notes.push("多矩阵孪晶操作保存在任务设置中，SHELX 需要等价的分畴输入".into())
            }
        }
    }
    model.validate()
}
