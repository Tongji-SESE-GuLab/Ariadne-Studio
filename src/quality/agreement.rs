//! Work reflections on the observation scale. Keep the frozen weights of the
//! accepted iteration separate from weights evaluated afterwards on a model.
use crate::{
    crystal::*,
    edit::State,
    reflections::{self, Data, Reflection},
    scattering,
    weighting::Scheme,
};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    borrow::Cow,
    io::{BufRead, BufReader},
    path::Path,
};

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
struct Row {
    h: H,
    i: f64,
    sigma: f64,
    ic: f64,
    weight: f64,
}
impl Row {
    fn weighted(self) -> f64 {
        (self.i - self.ic) * self.weight.sqrt()
    }
    fn standard(self) -> f64 {
        (self.i - self.ic) / self.sigma
    }
    fn same(self, r: &Reflection) -> bool {
        let eq = |a: f64, b: f64| (a - b).abs() <= 1e-10 * a.abs().max(1.);
        self.h == r.h && eq(self.i, r.i) && eq(self.sigma, r.sig)
    }
}
#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct Table {
    source: String,
    rows: Vec<Row>,
    merged: bool,
    overlap: bool,
}

#[derive(Default)]
struct Totals {
    n: usize,
    gt: usize,
    neg: usize,
    over3: usize,
    over5: usize,
    sum_i: f64,
    sum_ic: f64,
    sum_fo: f64,
    sum_df: f64,
    gt_fo: f64,
    gt_df: f64,
    chi: f64,
    norm: f64,
    weighted: f64,
    max: f64,
    std_sq: f64,
    low: f64,
    high: f64,
}
fn ratio(a: f64, b: f64) -> Option<f64> {
    (b > 0.).then(|| a / b)
}
impl Totals {
    fn add(&mut self, r: Row, x: f64) {
        let fo = r.i.max(0.).sqrt();
        let df = (fo - r.ic.sqrt()).abs();
        let v = r.weighted();
        if self.n == 0 {
            self.low = x;
            self.high = x
        }
        self.low = self.low.min(x);
        self.high = self.high.max(x);
        self.sum_i += r.i;
        self.sum_ic += r.ic;
        self.sum_fo += fo;
        self.sum_df += df;
        self.n += 1;
        if r.i > 2. * r.sigma {
            self.gt += 1;
            self.gt_fo += fo;
            self.gt_df += df
        }
        if r.i < 0. {
            self.neg += 1
        }
        if v.abs() > 3. {
            self.over3 += 1
        }
        if v.abs() > 5. {
            self.over5 += 1
        }
        self.max = self.max.max(v.abs());
        self.chi += v * v;
        self.norm += r.weight * r.i * r.i;
        self.weighted += v;
        self.std_sq += r.standard().powi(2);
    }
    fn summary(&self, all: f64) -> Value {
        let n = self.n as f64;
        json!({"n":self.n,"gt":self.gt,"negative":self.neg,"over_3":self.over3,"over_5":self.over5,
            "low":self.low,"high":self.high,"ratio":ratio(self.sum_i,self.sum_ic),
            "r1_all":ratio(self.sum_df,self.sum_fo),"r1":ratio(self.gt_df,self.gt_fo),
            "wr2":ratio(self.chi,self.norm).map(f64::sqrt),"chi_squared":self.chi,
            "share":ratio(self.chi,all),"mean":ratio(self.weighted,n),"max_abs":self.max,
            "rms":ratio(self.chi,n).map(f64::sqrt),"sigma_rmse":ratio(self.std_sq,n).map(f64::sqrt)})
    }
}

impl Table {
    fn new(m: &Model, d: &Data, source: &str, rows: Vec<Row>) -> Self {
        let overlap = d.format == 5;
        let merged = !overlap
            && reflections::merge_mode(m) >= 2
            && !m.cards.iter().any(|l| crate::io::shelx::key(l) == "TWIN");
        Self {
            rows,
            source: source.into(),
            merged,
            overlap,
        }
    }
    /// Both Studio LS and the Pro adapter write this format. Never use a
    /// table from another step in a multi-stage solution.
    pub fn read(path: &Path, source: &str, m: &Model, d: &Data) -> Result<Self> {
        let mut lines = BufReader::new(std::fs::File::open(path)?).lines();
        let head = lines.next().context("缺少逐反射数据")??;
        ensure!(
            head == "h,k,l,I_observed,sigma,I_calc,weight,weighted_residual",
            "强度记录的列名无效"
        );
        let mut rows = vec![];
        for l in lines {
            let l = l?;
            let mut t = l.split(',');
            let mut next = || t.next().context("逐反射数据缺列");
            let h = [next()?.parse()?, next()?.parse()?, next()?.parse()?];
            let row = Row {
                h,
                i: next()?.parse()?,
                sigma: next()?.parse()?,
                ic: next()?.parse()?,
                weight: next()?.parse()?,
            };
            let z = next()?.parse::<f64>()?;
            ensure!(
                (row.weighted() - z).abs() <= 1e-8 * z.abs().max(1.),
                "加权残差不符合该行的强度与权重"
            );
            rows.push(row);
        }
        let t = Self::new(m, d, source, rows);
        t.validate(m, d)?;
        Ok(t)
    }
    pub(crate) fn validate(&self, m: &Model, d: &Data) -> Result<()> {
        ensure!(
            self.overlap == (d.format == 5)
                && !self.rows.is_empty()
                && self.rows.len() <= d.rows.len()
                && self.source.len() <= 80
                && m.metrics.reflections == Some(self.rows.len()),
            "精修反射数不匹配"
        );
        let mut t = Totals::default();
        for &r in &self.rows {
            ensure!(
                Reflection::new(r.h, r.i, r.sigma).valid()
                    && r.sigma > 0.
                    && r.ic >= 0.
                    && r.weight >= 0.
                    && r.ic.is_finite()
                    && r.weight.is_finite()
                    && r.standard().is_finite(),
                "逐反射记录无效"
            );
            t.add(r, 0.);
        }
        let close =
            |x: Option<f64>, y: f64| x.is_none_or(|a| (a - y).abs() < 1e-7 * a.abs().max(1.));
        ensure!(
            t.chi.is_finite()
                && t.norm > 0.
                && close(m.metrics.wr2, (t.chi / t.norm).sqrt())
                && close(m.metrics.chi_squared, t.chi)
                && close(m.metrics.r1_all, t.sum_df / t.sum_fo),
            "逐反射记录与精修终值不一致"
        );
        Ok(())
    }
    fn recalculate(s: &State) -> Result<Self> {
        let m = &s.model;
        let d = s.data()?;
        if s.data.is_none() && !m.atoms.iter().any(|a| !a.is_q()) {
            let rows = d
                .rows
                .iter()
                .filter(|r| r.sig > 0. && !r.excluded)
                .filter_map(|r| {
                    Some(Row {
                        h: r.h,
                        i: r.i,
                        sigma: r.sig,
                        ic: r.fc?.powi(2),
                        weight: 1. / r.sig.powi(2),
                    })
                })
                .collect::<Vec<_>>();
            ensure!(!rows.is_empty(), "请先载入结构模型或带计算强度的 FCF");
            return Ok(Self {
                source: "FCF · 1/σ²".into(),
                rows,
                merged: false,
                overlap: false,
            });
        }
        let q = scattering::evaluate(m, d, true, s.fab.as_deref().map(String::as_str))?;
        let scheme = Scheme::active(m)?;
        let rows = q
            .rows
            .into_iter()
            .map(|(r, c)| {
                let ic = q.scale * c.norm_sqr();
                Row {
                    h: r.h,
                    i: r.i,
                    sigma: r.sig,
                    ic,
                    weight: scheme.weight(&m.cell, &r, ic),
                }
            })
            .collect();
        Ok(Self::new(m, d, "当前模型 · 重算", rows))
    }
    fn original_rows(&self, m: &Model, d: &Data, index: usize) -> Result<Value> {
        let target = *self.rows.get(index).context("无效的精修记录编号")?;
        let mut matched = vec![];
        let method = reflections::shelx_merge(m, &Value::Null)?;
        if self.overlap {
            let (mut valid, mut start, mut excluded) = (0, 0, false);
            for (k, r) in d.rows.iter().enumerate() {
                excluded |= r.excluded || m.omit.contains(&r.h);
                if r.batch > 0 {
                    if !excluded && r.sig > 0. {
                        if valid == index && target.same(r) {
                            matched.extend(start..=k);
                            break;
                        }
                        valid += 1;
                    }
                    start = k + 1;
                    excluded = false;
                }
            }
        } else if self.merged {
            let friedel = super::friedel(m);
            let orbit = |h| reflections::canonical(&m.ops, h, friedel);
            let h = orbit(target.h);
            matched.extend(
                d.usable_indices(m, method)
                    .filter(|(_, r)| orbit(r.h) == h)
                    .map(|(k, _)| k),
            );
            let raw = matched.iter().map(|&k| d.rows[k]).collect::<Vec<_>>();
            let group = reflections::merge_by(m, &raw, friedel, method);
            let mut merged = *group.rows.first().context("没有找到合并组")?;
            if friedel {
                merged.h = reflections::shelx_index(m, merged.h, reflections::merge_mode(m))
            }
            ensure!(target.same(&merged), "合并观测与目标强度不符");
        } else {
            let mode = reflections::merge_mode(m);
            let reindex = mode == 1 && !m.cards.iter().any(|l| crate::io::shelx::key(l) == "TWIN");
            // MERG 0, MERG 1 and explicitly twinned data retain observation order.
            let mut valid = 0;
            for (k, r) in d.usable_indices(m, method) {
                let mut row = *r;
                if reindex {
                    row.h = reflections::shelx_index(m, row.h, mode)
                }
                if self.source.starts_with("FCF") && row.fc.is_none() {
                    continue;
                }
                if valid == index && target.same(&row) {
                    matched.push(k);
                    break;
                }
                if m.is_absent(r.h)
                    && !self.source.starts_with("FCF")
                    && !m.cards.iter().any(|l| crate::io::shelx::key(l) == "TWIN")
                {
                    continue;
                }
                valid += 1;
            }
            if matched.is_empty() {
                let exact = d
                    .usable_indices(m, method)
                    .filter(|(_, r)| target.same(r))
                    .map(|(k, _)| k)
                    .take(2)
                    .collect::<Vec<_>>();
                if exact.len() == 1 {
                    matched = exact
                }
            }
        }
        ensure!(!matched.is_empty(), "未能与原始观测逐条对应");
        let rows=matched.into_iter().map(|k|{
            let r=d.rows[k];
            json!({"index":k+1,"source_row":r.source_row,"hkl":r.h,"i":r.i,"sigma":r.sig,"batch":r.batch,"d":m.cell.d(r.h)})
        }).collect::<Vec<_>>();
        Ok(json!(rows))
    }
}

/// Equal-volume reciprocal shells and equal-width calculated-amplitude
/// intervals have independent counts and share the same work observations.
pub fn readout(s: &State, p: &Value) -> Result<Value> {
    let m = &s.model;
    let t = match s.agreement.as_deref().filter(|_| p["calculate"] != true) {
        Some(t) => Cow::Borrowed(t),
        None => Cow::Owned(Table::recalculate(s)?),
    };
    let exact = matches!(t, Cow::Borrowed(_));
    let n = t.rows.len();
    ensure!(n > 0, "没有精修反射");
    let lo = t
        .rows
        .iter()
        .map(|r| m.cell.d(r.h))
        .fold(f64::INFINITY, f64::min);
    let max_fc = t.rows.iter().map(|r| r.ic.sqrt()).fold(0., f64::max);
    let by = |key: &str| -> Result<Option<usize>> {
        if p[key].is_null() {
            return Ok(None);
        }
        Ok(Some(
            p[key]
                .as_u64()
                .filter(|k| (1..=10).contains(k))
                .context("分组应为 1 到 10")? as usize
                - 1,
        ))
    };
    let (shell, amplitude) = (by("shell")?, by("amplitude")?);
    let min_abs = p["min_abs"].as_f64().unwrap_or(0.);
    ensure!(min_abs >= 0., "残差阈值需为非负数");
    let order = p["order"].as_str().unwrap_or("weighted");
    ensure!(
        matches!(order, "weighted" | "sigma" | "d" | "intensity" | "index"),
        "请按加权残差、标准化偏差、分辨率、强度或原序排列"
    );
    let mut groups: [Totals; 10] = Default::default();
    let mut amps: [Totals; 10] = Default::default();
    let mut total = Totals::default();
    let mut selected = Totals::default();
    let mut matches = vec![];
    let mut bins = Vec::with_capacity(n);
    for (i, &r) in t.rows.iter().enumerate() {
        let d = m.cell.d(r.h);
        let f = if max_fc > 0. {
            r.ic.sqrt() / max_fc
        } else {
            0.
        };
        let j = reflections::shells::index(lo, d);
        let k = ((f * 10.) as usize).min(9);
        bins.push((d, j, k));
        groups[j].add(r, d);
        amps[k].add(r, f);
        total.add(r, d);
        if shell.is_some_and(|x| j != x) || amplitude.is_some_and(|x| k != x) {
            continue;
        }
        let v = match order {
            "weighted" => r.weighted().abs(),
            "sigma" => r.standard().abs(),
            "intensity" => r.i,
            "d" => -d,
            _ => -(i as f64),
        };
        if r.weighted().abs() >= min_abs {
            selected.add(r, d);
            matches.push((i, v));
        }
    }
    ensure!(
        total.chi.is_finite() && total.std_sq.is_finite(),
        "计算偏差时数值溢出"
    );
    let report = |i: usize| {
        let r = t.rows[i];
        let (d, j, k) = bins[i];
        let mode = if t.overlap {
            0
        } else {
            reflections::merge_mode(m)
        };
        json!({"index":i+1,"hkl":r.h,"omit_hkl":reflections::shelx_index(m,r.h,mode),"d":d,
            "i":r.i,"sigma":r.sigma,"ic":r.ic,"weight":r.weight,
            "weighted":r.weighted(),"standard":r.standard(),"share":ratio(r.weighted().powi(2),total.chi),
            "shell":j+1,"amplitude":k+1})
    };
    let mut answer = json!({"kind":"refinement-residuals","source":t.source,"exact":exact,
        "preview_id":p["preview_id"],"overlap":t.overlap,"merged":t.merged,
        "calculate":p["calculate"]==true,"order":order,"min_abs":min_abs,"name":s.data()?.name});
    if !p["index"].is_null() {
        let i = p["index"]
            .as_u64()
            .filter(|&j| j > 0 && j <= n as u64)
            .context("无效的精修反射序号")? as usize
            - 1;
        answer["row"] = report(i);
        answer["originals"] = t.original_rows(m, s.data()?, i)?;
        return Ok(answer);
    }
    let size = p["size"].as_u64().unwrap_or(50).clamp(1, 5000) as usize;
    let start = (p["start"].as_u64().unwrap_or(0) as usize).min(matches.len());
    if order != "index" {
        matches.sort_by(|a, b| b.1.total_cmp(&a.1))
    }
    let list = matches
        .iter()
        .skip(start)
        .take(size)
        .map(|&(i, _)| report(i))
        .collect::<Vec<_>>();
    answer["rows"] = json!(list);
    answer["start"] = json!(start);
    answer["total"] = total.summary(total.chi);
    answer["selected"] = selected.summary(total.chi);
    answer["shell"] = p["shell"].clone();
    answer["amplitude"] = p["amplitude"].clone();
    if p["points"] == true {
        // A deterministic backdrop plus the strongest discrepancies. Do
        // not sample numerical summaries or reflection/CSV pages.
        let stride = (matches.len().saturating_sub(100)).div_ceil(11900).max(1);
        let points = matches
            .iter()
            .enumerate()
            .filter(|(j, _)| *j < 100 || (*j - 100) % stride == 0)
            .map(|(_, &(i, _))| {
                let r = t.rows[i];
                json!([
                    i + 1,
                    0.5 / bins[i].0,
                    r.i,
                    r.ic,
                    r.weighted(),
                    r.standard(),
                    r.h
                ])
            })
            .collect::<Vec<_>>();
        answer["points"] = json!(points);
    }
    for (label, array) in [("shells", groups), ("amplitudes", amps)] {
        answer[label] = Value::Array(
            array
                .iter()
                .enumerate()
                .filter(|(_, g)| g.n > 0)
                .map(|(i, g)| {
                    let mut a = g.summary(total.chi);
                    a["bin"] = json!(i + 1);
                    a
                })
                .collect(),
        );
    }
    Ok(answer)
}
