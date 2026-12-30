//! Unmerged observations remain immutable. Merging, omission, sorting, and
//! resolution cuts are explicit views so the original measurements survive.
use crate::{crystal::*, io::cif};
pub(crate) mod shells;
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct Reflection {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_row: Option<usize>,
    pub h: H,
    pub i: f64,
    pub sig: f64,
    #[serde(default)]
    pub batch: i32,
    #[serde(default)]
    pub fc: Option<f64>,
    #[serde(default)]
    pub phase: Option<f64>,
    #[serde(default)]
    pub excluded: bool,
}
impl Reflection {
    pub fn new(h: H, i: f64, sig: f64) -> Self {
        Self {
            source_row: None,
            h,
            i,
            sig,
            batch: 0,
            fc: None,
            phase: None,
            excluded: false,
        }
    }
    pub fn valid(&self) -> bool {
        self.i.is_finite()
            && self.sig.is_finite()
            && self.h.iter().all(|x| x.unsigned_abs() < 1_000_000)
            && self.h != [0; 3]
    }
}
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Data {
    pub rows: Vec<Reflection>,
    pub format: u8,
    pub name: String,
    pub notes: Vec<String>,
}
fn parse_line(line: &str, fixed: bool) -> Option<Reflection> {
    let cols = if fixed {
        if line.len() < 28 || !line.is_ascii() {
            return None;
        }
        vec![
            &line[..4],
            &line[4..8],
            &line[8..12],
            &line[12..20],
            &line[20..28],
            &line[28..line.len().min(32)],
        ]
    } else {
        line.split(|c: char| c.is_whitespace() || c == ',')
            .filter(|x| !x.is_empty())
            .collect::<Vec<_>>()
    };
    if cols.len() < 5 {
        return None;
    }
    let mut row = Reflection::new(
        [
            cols[0].trim().parse().ok()?,
            cols[1].trim().parse().ok()?,
            cols[2].trim().parse().ok()?,
        ],
        cols[3].trim().parse().ok()?,
        cols[4].trim().parse().ok()?,
    );
    row.batch = cols.get(5).and_then(|x| x.trim().parse().ok()).unwrap_or(0);
    Some(row)
}
impl Data {
    pub fn parse(name: &str, txt: &str, format: u8) -> Result<Self> {
        let lower = name.to_ascii_lowercase();
        if lower.ends_with(".fcf")
            || lower.ends_with(".cif")
            || txt.trim_start().starts_with("data_")
        {
            for block in cif::blocks(txt)? {
                if let Some(d) = Self::from_cif(name, &block)? {
                    return Ok(d);
                }
            }
            bail!("CIF/FCF 中没有含强度的反射表")
        }
        if lower.ends_with(".sca") {
            return Self::sca(name, txt);
        }
        if lower.ends_with(".csv") || txt.contains("!FORMAT=XDS_ASCII") {
            return Self::indexed(name, txt);
        }
        let mut rows = vec![];
        let mut notes = vec![];
        let mut ignored = vec![];
        let mut after_end = false;
        for (idx, l) in txt.trim_start_matches('\u{feff}').lines().enumerate() {
            if after_end {
                // SHELX and Olex2 put excluded observations immediately after
                // the 000 record. Stop at a blank line or instrument footer.
                if !matches!(l.trim_end().len(), 28 | 32) {
                    break;
                }
                let Some(mut r) = parse_line(l, true) else {
                    break;
                };
                if !r.valid() {
                    break;
                }
                if format == 3 {
                    r.sig *= 2. * r.i.abs();
                    r.i = r.i.powi(2)
                }
                r.source_row = Some(idx + 1);
                r.excluded = true;
                rows.push(r);
                continue;
            }
            if l.trim().is_empty() || l.trim_start().starts_with(['!', '#', ';']) {
                continue;
            }
            let Some(mut r) = parse_line(l, true).or_else(|| parse_line(l, false)) else {
                if l.trim_start()
                    .starts_with(|c: char| c.is_ascii_digit() || c == '-')
                {
                    ignored.push(idx + 1)
                }
                continue;
            };
            if r.h == [0; 3] {
                after_end = true;
                continue;
            }
            ensure!(r.valid(), "第 {} 行的 HKL 或强度无效", idx + 1);
            r.source_row = Some(idx + 1);
            if format == 3 {
                r.sig *= 2. * r.i.abs();
                r.i = r.i.powi(2)
            }
            rows.push(r);
        }
        ensure!(!rows.is_empty(), "{} 没有可用的反射", name);
        ensure!(
            ignored.is_empty(),
            "{} 行反射记录无法读取，第一处在第 {} 行",
            ignored.len(),
            ignored.first().copied().unwrap_or_default()
        );
        let n = rows.iter().filter(|x| x.sig <= 0.).count();
        if n > 0 {
            notes.push(format!("{n} 条记录 σ ≤ 0，计算时排除"))
        }
        let format = if format == 5 || lower.ends_with(".hkl5") || rows.iter().any(|r| r.batch < 0)
        {
            5
        } else {
            4
        };
        if format == 5 {
            ensure!(
                rows.last().is_some_and(|r| r.batch > 0)
                    && rows
                        .iter()
                        .all(|r| (1..=128).contains(&r.batch.unsigned_abs())),
                "HKLF 5 需要非零畴号与正的结束分量"
            )
        }
        Ok(Self {
            name: name.into(),
            format,
            rows,
            notes,
        })
    }
    pub fn from_cif(name: &str, b: &cif::Block) -> Result<Option<Self>> {
        let text = b.val(&["shelx_hkl_file", "iucr_refine_reflections_details"]);
        if !text.is_empty() {
            let format = crate::io::records::instructions(b)
                .lines()
                .find_map(|line| {
                    let mut args = line.split_whitespace();
                    if args.next()?.eq_ignore_ascii_case("HKLF") {
                        args.next()?.parse().ok()
                    } else {
                        None
                    }
                })
                .unwrap_or(4);
            match Self::parse("embedded.hkl", text, format) {
                Ok(d) => return Ok(Some(d)),
                Err(e) if !b.val(&["shelx_hkl_file"]).is_empty() => return Err(e),
                _ => (),
            }
        }
        for prefix in ["diffrn_refln", "refln"] {
            let hkey = format!("{prefix}_index_h");
            if b.col(&hkey).is_empty() {
                continue;
            }
            let mut rows = vec![];
            let mut notes = vec![];
            let mut missing = 0;
            for j in 0..b.col(&hkey).len() {
                let get = |s: &str| b.row(&[&format!("{prefix}_{s}")], j);
                let n = |s: &str| number(get(s)).ok();
                let h = [
                    get("index_h").parse()?,
                    get("index_k").parse()?,
                    get("index_l").parse()?,
                ];
                if h == [0; 3] {
                    continue;
                }
                let intensity = n("f_squared_meas")
                    .or_else(|| n("intensity_net"))
                    .or_else(|| n("intensity_meas"))
                    .or_else(|| n("f_meas_au").or_else(|| n("f_meas")).map(|f| f * f));
                let Some(intensity) = intensity else {
                    missing += 1;
                    continue;
                };
                let sigma = n("f_squared_sigma")
                    .or_else(|| n("intensity_sigma"))
                    .or_else(|| n("intensity_u"))
                    .or_else(|| {
                        n("f_meas_sigma_au").or_else(|| n("f_sigma")).map(|su| {
                            let first = 2. * intensity.abs().sqrt() * su;
                            if b.val(&["shelx_refln_list_code"]) == "3" {
                                first + su * su
                            } else {
                                first
                            }
                        })
                    });
                let mut row = Reflection::new(h, intensity, sigma.unwrap_or(0.));
                row.source_row = Some(j + 1);
                row.batch = get("scale_group_code").parse().unwrap_or(0);
                row.fc = n("f_calc")
                    .or_else(|| n("f_calc_au"))
                    .or_else(|| n("f_squared_calc").map(|q| q.max(0.).sqrt()));
                row.phase = n("phase_calc");
                if let (Some(a), Some(b)) = (n("a_calc"), n("b_calc")) {
                    row.fc = Some(a.hypot(b));
                    row.phase = Some(b.atan2(a).to_degrees())
                }
                row.excluded = matches!(get("observed_status"), "x" | "X")
                    || matches!(get("status"), "x" | "X");
                ensure!(row.valid(), "反射表第 {} 行的数据无效", j + 1);
                rows.push(row)
            }
            if !rows.is_empty() {
                if missing > 0 {
                    notes.push(format!("{missing} 条反射缺少强度"))
                }
                return Ok(Some(Self {
                    rows,
                    name: name.into(),
                    format: 4,
                    notes,
                }));
            }
        }
        let embedded = b.val(&["iucr_refine_fcf_details", "shelx_fcf_file"]);
        if !embedded.is_empty() && embedded.trim_start().starts_with("data_") {
            return Ok(Some(Self::parse("embedded.fcf", embedded, 4)?));
        }
        Ok(None)
    }
    pub fn usable(&self, m: &Model) -> Vec<Reflection> {
        self.usable_for(m, false)
    }
    pub fn usable_for(&self, m: &Model, shelx: bool) -> Vec<Reflection> {
        self.usable_indices(m, shelx).map(|(_, r)| *r).collect()
    }
    /// Apply the refinement settings after excluding source rows. MERG 1
    /// standardises indices but retains separate measured intensities.
    pub fn fit_rows(&self, m: &Model, shelx: bool, merge: bool) -> Vec<Reflection> {
        let mode = merge_mode(m);
        let rows = self.usable_for(m, shelx);
        if !merge {
            return rows;
        }
        let mut rows = if mode >= 2 {
            merge_by(m, &rows, mode >= 3, shelx).rows
        } else {
            rows
        };
        if mode == 1 || mode >= 3 {
            for row in &mut rows {
                row.h = shelx_index(m, row.h, mode)
            }
        }
        rows
    }
    pub(crate) fn usable_indices<'a>(
        &'a self,
        m: &'a Model,
        shelx: bool,
    ) -> impl Iterator<Item = (usize, &'a Reflection)> + 'a {
        let mut lo = 0.;
        let mut hi = f64::INFINITY;
        let mut cutoff = f64::NEG_INFINITY;
        let mut angle_cut = 180.;
        for l in &m.cards {
            let x = l.split_whitespace().collect::<Vec<_>>();
            if x.len() >= 3 && x[0].eq_ignore_ascii_case("SHEL") {
                hi = number(x[1]).unwrap_or(hi);
                lo = number(x[2]).unwrap_or(lo);
                if hi <= 0. {
                    hi = f64::INFINITY
                }
            }
            if x.len() == 3 && x[0].eq_ignore_ascii_case("OMIT") {
                cutoff = number(x[1]).unwrap_or(cutoff);
                angle_cut = number(x[2]).unwrap_or(180.);
                if angle_cut <= 0. {
                    angle_cut = 180.
                }
            }
        }
        let mode = if self.format == 5 { 0 } else { merge_mode(m) };
        if shelx {
            cutoff = if cutoff > 0. {
                0.5 * cutoff
            } else {
                f64::NEG_INFINITY
            }
        }
        let effective = if angle_cut < 180. {
            m.wavelength / 2. / (angle_cut * 0.5).to_radians().sin()
        } else {
            0.
        };
        self.rows.iter().enumerate().filter(move |(_, r)| {
            if r.excluded || r.sig <= 0. || omitted(m, r.h, mode) || r.i < cutoff * r.sig {
                return false;
            }
            let d = m.cell.d(r.h);
            d >= lo.max(effective) && d <= hi
        })
    }
    pub fn hkl(&self) -> Result<String> {
        to_hkl(&self.rows)
    }
    pub fn archive_hkl(&self) -> Result<String> {
        let mut data = to_hkl(&self.rows)?;
        if self.rows.iter().any(|q| q.excluded) {
            let batch = self.rows.iter().any(|q| q.batch != 0);
            for r in self.rows.iter().filter(|r| r.excluded) {
                append_hkl(&mut data, r, batch)?
            }
        }
        Ok(data)
    }
    pub fn csv(&self) -> String {
        let mut s = String::from("h,k,l,I,sigma,batch,excluded\n");
        for r in &self.rows {
            let [h, k, l] = r.h;
            writeln!(
                s,
                "{h},{k},{l},{},{},{},{}",
                r.i, r.sig, r.batch, r.excluded
            )
            .unwrap()
        }
        s
    }
    pub fn stats(&self, m: &Model, friedel: bool) -> Result<Value> {
        let shelx = shelx_merge(m, &Value::Null)?;
        let rows = self.usable_for(m, shelx);
        ensure!(
            !rows.is_empty(),
            "正 σ 的反射数为零，请检查数据和 OMIT 条件"
        );
        let lo = rows
            .iter()
            .map(|r| m.cell.d(r.h))
            .fold(f64::INFINITY, f64::min);
        let hi = rows.iter().map(|r| m.cell.d(r.h)).fold(0., f64::max);
        let mut ranges = [[i32::MAX, i32::MIN]; 3];
        let mut shell = vec![[0.; 4]; 10];
        let mut absent = 0;
        let mut bad_absent = 0;
        let mut batches = BTreeMap::<i32, usize>::new();
        for r in &rows {
            for (j, n) in r.h.iter().enumerate() {
                ranges[j][0] = ranges[j][0].min(*n);
                ranges[j][1] = ranges[j][1].max(*n);
            }
            let d = m.cell.d(r.h);
            let s = &mut shell[shells::index(lo, d)];
            s[0] += 1.;
            s[1] += r.i / r.sig;
            s[2] += if r.i > 2. * r.sig { 1. } else { 0. };
            s[3] += r.i;
            if m.is_absent(r.h) {
                absent += 1;
                if r.i > 3. * r.sig {
                    bad_absent += 1
                }
            }
            *batches.entry(r.batch).or_default() += 1;
        }
        let shells:Vec<_>=shell.iter().enumerate().map(|(j,s)|json!({"d_min":lo/(0.1*(j+1)as f64).cbrt(),"count":s[0],"mean_i_sigma":s[1]/s[0].max(1.),"observed":s[2],"mean_i":s[3]/s[0].max(1.)})).collect();
        let out = json!({"name":self.name,"format":self.format,"all":self.rows.len(),"used":rows.len(),"excluded":self.rows.len()-rows.len(),"negative":rows.iter().filter(|r|r.i<0.).count(),"observed":rows.iter().filter(|r|r.i>2.*r.sig).count(),"limits":ranges,"d_min":lo,"d_max":hi,"mean_i_sigma":rows.iter().map(|r|r.i/r.sig).sum::<f64>()/rows.len() as f64,"shells":shells,"systematic_absences":absent,"strong_absences":bad_absent,"batches":batches,"notes":self.notes});
        let mut out = out;
        if self.format != 5 {
            let keep = rows
                .iter()
                .copied()
                .filter(|r| !m.is_absent(r.h))
                .collect::<Vec<_>>();
            let mut bins = shells::Shells::new(lo);
            let merged = merge_groups(m, &keep, friedel, shelx, Some(&mut bins));
            let n = merged.rows.len();
            out["unique"] = json!(n);
            out["redundancy"] = json!(keep.len() as f64 / n.max(1) as f64);
            out["r_int"] = json!(merged.rint);
            out["r_sigma"] = json!(merged.r_sigma);
            out["r_meas"] = json!(merged.r_meas);
            out["r_pim"] = json!(merged.r_pim);
            out["merge_method"] = json!(if shelx { "shelx" } else { "variance" });
            out["multiple"] = json!(merged.multiple);
            out["unique_gt"] = json!(merged.rows.iter().filter(|q| q.i > 2. * q.sig).count());
            out["merge_friedel"] = json!(friedel);
            if let Ok(all) = sphere(m, lo, false, 4_000_000) {
                let measured = rows
                    .iter()
                    .map(|r| canonical(&m.ops, r.h, false))
                    .collect::<BTreeSet<_>>();
                let obs = all.intersection(&measured).copied().collect::<Vec<_>>();
                let joined = |h: &H| (*h).max(canonical(&m.ops, h.map(|x| -x), false));
                let laue = all.iter().map(joined).collect::<BTreeSet<_>>();
                let pair = obs.iter().map(joined).collect::<BTreeSet<_>>();
                bins.coverage(&m.cell, &laue, &pair);
                let point_coverage = obs.len() as f64 / all.len().max(1) as f64;
                let laue_coverage = pair.len() as f64 / laue.len().max(1) as f64;
                out["possible"] = json!(if friedel { laue.len() } else { all.len() });
                out["found"] = json!(if friedel { pair.len() } else { obs.len() });
                out["completeness"] = json!(if friedel {
                    laue_coverage
                } else {
                    point_coverage
                });
                out["point_completeness"] = json!(point_coverage);
                out["laue_completeness"] = json!(laue_coverage);
                out["point_counts"] = json!([obs.len(), all.len()]);
                out["laue_counts"] = json!([pair.len(), laue.len()]);
                let acentric = all.len() - laue.len();
                if acentric > 0 {
                    let pairs = obs.len() - pair.len();
                    out["friedel_pairs"] = json!(pairs);
                    out["possible_pairs"] = json!(acentric);
                    out["friedel_coverage"] = json!(pairs as f64 / acentric as f64);
                }
            }
            bins.write(&mut out);
        } else {
            out["overlap_groups"] = json!(self.rows.iter().filter(|r| r.batch >= 0).count());
            out["overlap_components"] = json!(self.rows.iter().filter(|r| r.batch < 0).count());
        }
        Ok(out)
    }
}
/// SHELXL uses the largest *l, k, h* triple when standardising an
/// observation. The internal grouping key below uses a different order.
pub fn merge_mode(m: &Model) -> u8 {
    m.cards
        .iter()
        .rev()
        .find(|l| crate::io::shelx::key(l) == "MERG")
        .and_then(|l| l.split_whitespace().nth(1)?.parse::<u8>().ok())
        .filter(|n| *n <= 4)
        .unwrap_or(2)
}
pub fn shelx_index(m: &Model, h: H, mode: u8) -> H {
    if mode == 0 {
        return h;
    }
    let order = |[a, b, c]: H| [c, b, a];
    let mut best = order(h);
    for op in &m.ops {
        let p = order(op.reciprocal(h));
        best = best.max(p);
        if mode >= 3 {
            best = best.max(p.map(|v| -v))
        }
    }
    order(best)
}
pub fn omitted(m: &Model, h: H, mode: u8) -> bool {
    !m.omit.is_empty() && m.omit.contains(&shelx_index(m, h, mode))
}
pub fn canonical(ops: &[Op], h: H, friedel: bool) -> H {
    let mut best = h;
    for op in ops {
        let k = op.reciprocal(h);
        best = best.max(k);
        if friedel {
            best = best.max(k.map(|x| -x))
        }
    }
    best
}
pub fn sphere(m: &Model, d_min: f64, friedel: bool, limit: usize) -> Result<BTreeSet<H>> {
    ensure!(d_min > 0., "分辨率必须大于零");
    let [x, y, z] = [0, 1, 2].map(|k| (m.cell.params[k] / d_min + 1e-7).floor().min(1e6) as i32);
    ensure!(
        [x, y, z]
            .iter()
            .map(|&v| (2 * v + 1) as u128)
            .product::<u128>()
            <= limit as u128,
        "反射球过大，请调低分辨率或减小衍射范围"
    );
    let mut set = BTreeSet::new();
    let cutoff = 1. / d_min.powi(2) + 1e-8;
    for a in -x..=x {
        for b in -y..=y {
            for c in -z..=z {
                let h = [a, b, c];
                if h == [0; 3] || m.cell.reciprocal(h).norm_squared() > cutoff {
                    continue;
                }
                if h != canonical(&m.ops, h, friedel) || m.is_absent(h) {
                    continue;
                }
                set.insert(h);
            }
        }
    }
    Ok(set)
}
pub struct Merged {
    pub rows: Vec<Reflection>,
    pub rint: Option<f64>,
    pub r_sigma: Option<f64>,
    pub r_meas: Option<f64>,
    pub r_pim: Option<f64>,
    pub multiple: usize,
}
pub fn merge(m: &Model, rows: &[Reflection], friedel: bool) -> Merged {
    merge_by(m, rows, friedel, false)
}
pub fn shelx_merge(m: &Model, o: &Value) -> Result<bool> {
    let method = o["merge_method"]
        .as_str()
        .or_else(|| m.metadata.get("studio.merge_method").map(String::as_str))
        .unwrap_or("variance");
    ensure!(
        matches!(method, "shelx" | "variance"),
        "合并方法应为 shelx 或 variance"
    );
    Ok(method == "shelx")
}
/// SHELX merging gives greater weight to strong intensities. For n > 1 use
/// the larger of propagated uncertainty and internal scatter of equivalents.
/// Reference implementation: OlexSys RefMerger::ShelxMerger, see licenses/.
pub fn merge_by(m: &Model, rows: &[Reflection], friedel: bool, shelx: bool) -> Merged {
    merge_groups(m, rows, friedel, shelx, None)
}
fn merge_groups(
    m: &Model,
    rows: &[Reflection],
    friedel: bool,
    shelx: bool,
    mut bins: Option<&mut shells::Shells>,
) -> Merged {
    let floor = m
        .cards
        .iter()
        .rev()
        .find_map(|line| {
            let mut it = line.split_whitespace();
            if !it.next()?.eq_ignore_ascii_case("OMIT") {
                return None;
            }
            let v = number(it.next()?).ok()?;
            (it.count() == 1).then_some(v * 0.5)
        })
        .unwrap_or(-1.);
    let mut groups = BTreeMap::<H, Vec<&Reflection>>::new();
    for r in rows {
        if !r.excluded && r.sig > 0. {
            groups
                .entry(canonical(&m.ops, r.h, friedel))
                .or_default()
                .push(r)
        }
    }
    let mut num = 0.;
    let mut den = 0.;
    let mut out = Vec::with_capacity(groups.len());
    let (mut meas, mut pim, mut multiple) = (0., 0., 0);
    for (h, r) in groups {
        let (mut yi, mut wt, mut precision, mut sum) = (0., 0., 0., 0.);
        for q in &r {
            let inv = 1. / q.sig.powi(2);
            let w = if shelx {
                q.i.max(3. * q.sig) * inv
            } else {
                inv
            };
            yi += q.i * w;
            wt += w;
            precision += inv;
            sum += q.i
        }
        let value = yi / wt;
        let mut sigma = (1. / precision).sqrt();
        let mean = if shelx { value } else { sum / r.len() as f64 };
        let (mut residual, mut denominator) = (0., 0.);
        if r.len() > 1 {
            let n = r.len() as f64;
            residual = r.iter().map(|q| (q.i - mean).abs()).sum::<f64>();
            num += residual;
            meas += residual * (n / (n - 1.)).sqrt();
            pim += residual / (n - 1.).sqrt();
            multiple += 1;
            if shelx {
                sigma = sigma.max(residual / (n * (n - 1.).sqrt()));
                denominator = sum;
            } else {
                denominator = r.iter().map(|q| q.i.abs()).sum::<f64>()
            }
            den += denominator;
        }
        let intensity = if shelx {
            value.max(sigma * floor)
        } else {
            value
        };
        let merged = Reflection::new(h, intensity, sigma);
        if let Some(series) = bins.as_deref_mut() {
            series.observe(&r, m.cell.d(h), &merged, mean, residual, denominator)
        }
        out.push(merged);
    }
    let total = out.iter().map(|q| q.i).sum::<f64>();
    let r_sigma = (total > 0.).then(|| out.iter().map(|q| q.sig).sum::<f64>() / total);
    let ratio = |v: f64| (den > 0.).then(|| v / den);
    Merged {
        rows: out,
        rint: ratio(num),
        r_sigma,
        r_meas: ratio(meas),
        r_pim: ratio(pim),
        multiple,
    }
}
fn f8(x: f64) -> Result<String> {
    for p in (0..=5).rev() {
        let s = format!("{x:8.p$}");
        if s.len() == 8 && !s.contains("inf") {
            return Ok(s);
        }
    }
    bail!("强度 {x} 超过 HKL 八字符字段，请先缩放")
}
pub fn to_hkl(rows: &[Reflection]) -> Result<String> {
    let mut s = String::new();
    let batch = rows.iter().any(|r| r.batch != 0);
    for x in rows.iter().filter(|r| !r.excluded) {
        append_hkl(&mut s, x, batch)?
    }
    s += "   0   0   0    0.00    0.00";
    if batch {
        s += "   0"
    }
    s += "\n";
    Ok(s)
}
fn append_hkl(s: &mut String, x: &Reflection, batch: bool) -> Result<()> {
    ensure!(
        x.h.iter().all(|v| (-999..=9999).contains(v)) && (-999..=9999).contains(&x.batch),
        "HKL 或批次超出四列整数范围"
    );
    let [h, k, l] = x.h;
    let b = if batch {
        format!("{:4}", x.batch)
    } else {
        String::new()
    };
    writeln!(s, "{h:4}{k:4}{l:4}{}{}{b}", f8(x.i)?, f8(x.sig)?)?;
    Ok(())
}
pub fn reindex(data: &Data, mat: M) -> Result<Data> {
    ensure!(mat.determinant().abs() > 1e-9, "重指标矩阵必须可逆");
    let mut d = data.clone();
    for r in &mut d.rows {
        let h = mat * v(r.h);
        ensure!(
            h.iter()
                .all(|x| x.abs() < 1e6 && (x - x.round()).abs() < 1e-6),
            "{} {} {} 映射为非整数指数",
            r.h[0],
            r.h[1],
            r.h[2]
        );
        r.h = h.map(|x| x.round() as i32).into();
    }
    Ok(d)
}
pub fn import(text: &str, name: &str, model: &Model) -> Result<Data> {
    let hklf = model
        .hklf
        .split_whitespace()
        .nth(1)
        .and_then(|s| s.parse::<u8>().ok())
        .unwrap_or(4);
    Data::parse(name, text, hklf).with_context(|| format!("读取 {name} 失败"))
}

impl Data {
    fn sca(name: &str, txt: &str) -> Result<Self> {
        let mut rows = vec![];
        for (n, line) in txt.lines().enumerate().skip(3) {
            if line.trim().is_empty() {
                continue;
            }
            let mut t = line.split_whitespace().collect::<Vec<_>>();
            if !matches!(t.len(), 5 | 7) && line.is_ascii() && line.len() >= 28 {
                t = vec![
                    &line[0..4],
                    &line[4..8],
                    &line[8..12],
                    &line[12..20],
                    &line[20..28],
                ];
                if line.len() >= 44 {
                    t.extend([&line[28..36], &line[36..44]])
                }
            }
            ensure!(
                matches!(t.len(), 5 | 7),
                "SCALEPACK 第 {} 行需要 h k l I σ 或正负两对强度",
                n + 1
            );
            let h = [
                t[0].trim().parse()?,
                t[1].trim().parse()?,
                t[2].trim().parse()?,
            ];
            if h == [0; 3] {
                continue;
            }
            for (j, cols) in t[3..].chunks(2).enumerate() {
                let i = number(cols[0])?;
                let sigma = number(cols[1])?;
                if i == -999. && sigma <= 0. {
                    continue;
                }
                let mut r = Reflection::new(if j == 0 { h } else { h.map(|x| -x) }, i, sigma);
                r.source_row = Some(n + 1);
                ensure!(r.valid(), "SCALEPACK 第 {} 行无效", n + 1);
                rows.push(r)
            }
        }
        ensure!(!rows.is_empty(), "未读到 SCALEPACK 反射");
        Ok(Self {
            name: name.into(),
            format: 4,
            rows,
            notes: vec![],
        })
    }
    fn indexed(name: &str, txt: &str) -> Result<Self> {
        let xds = txt.contains("!FORMAT=XDS_ASCII");
        let mut indices = [0, 1, 2, 3, 4];
        let mut batch = None;
        let mut excluded = None;
        let mut notes = vec![];
        if xds {
            let header = txt
                .lines()
                .take_while(|l| l.starts_with('!'))
                .collect::<Vec<_>>()
                .join(" ");
            for (i, label) in ["H", "K", "L", "IOBS", "SIGMA(IOBS)"].iter().enumerate() {
                if let Some((_, rest)) = header.split_once(&format!("!ITEM_{label}=")) {
                    indices[i] = rest
                        .split_whitespace()
                        .next()
                        .context("XDS 列号缺失")?
                        .parse::<usize>()?
                        .checked_sub(1)
                        .context("XDS 列号从 1 开始")?
                }
            }
            if header.contains("FRIEDEL'S_LAW=TRUE") && header.contains("MERGE=TRUE") {
                notes.push("XDS 已合并 Friedel 对".into())
            }
        }
        let mut rows = vec![];
        let mut header = false;
        for (line, raw) in txt.lines().enumerate() {
            let q = raw.trim().trim_start_matches('\u{feff}');
            if q.starts_with("!END_OF_DATA") {
                break;
            }
            if q.is_empty() || q.starts_with(['!', '#']) {
                continue;
            }
            let cols = q
                .split(|c: char| c.is_ascii_whitespace() || c == ',' || c == ';')
                .filter(|s| !s.is_empty())
                .map(|s| s.trim_matches('"'))
                .collect::<Vec<_>>();
            if !xds
                && rows.is_empty()
                && !header
                && cols.iter().any(|s| s.eq_ignore_ascii_case("h"))
            {
                let labels = cols
                    .iter()
                    .map(|s| s.to_ascii_lowercase())
                    .collect::<Vec<_>>();
                let col = |names: &[&str]| labels.iter().position(|s| names.contains(&s.as_str()));
                for (i, names) in [
                    &["h"][..],
                    &["k"],
                    &["l"],
                    &["i", "intensity", "fo2", "f2", "iobs"],
                    &["sigma", "sigma(i)", "sig", "sigi", "sigfo2"],
                ]
                .iter()
                .enumerate()
                {
                    indices[i] = col(names).with_context(|| format!("CSV 缺少 {} 列", names[0]))?;
                }
                batch = col(&["batch", "domain"]);
                excluded = col(&["excluded", "omit"]);
                header = true;
                continue;
            }
            let at = |n: usize| {
                cols.get(n)
                    .copied()
                    .with_context(|| format!("第 {} 行缺少列 {}", line + 1, n + 1))
            };
            let h = [
                at(indices[0])?.parse()?,
                at(indices[1])?.parse()?,
                at(indices[2])?.parse()?,
            ];
            if h == [0; 3] {
                continue;
            }
            let mut r = Reflection::new(h, number(at(indices[3])?)?, number(at(indices[4])?)?);
            r.source_row = Some(line + 1);
            if let Some(i) = batch {
                r.batch = at(i)?.parse()?
            }
            if let Some(i) = excluded {
                r.excluded = matches!(
                    at(i)?.to_ascii_lowercase().as_str(),
                    "true" | "1" | "y" | "yes"
                )
            }
            ensure!(r.valid(), "第 {} 行强度或指数无效", line + 1);
            rows.push(r)
        }
        ensure!(!rows.is_empty(), "没有找到强度记录");
        let bad = rows.iter().filter(|x| x.sig <= 0.).count();
        if bad > 0 {
            notes.push(format!("{bad} 条记录 σ ≤ 0，计算时排除"))
        }
        let format = if rows.iter().any(|r| r.batch < 0) {
            5
        } else {
            4
        };
        let data = Self {
            name: name.into(),
            format,
            rows,
            notes,
        };
        if format == 5 {
            crate::twins::component_count(&data)?;
        }
        Ok(data)
    }
}
