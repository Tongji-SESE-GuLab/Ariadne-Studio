//! Use the native geometric parameterization in a Pro refinement when the
//! input contains rigid groups, non-crystallographic copies, riding geometry,
//! or SHELX-coded coordinates or ADP components. Pro still owns refinement,
//! diffraction derivatives and the positive parameterization of ordinary ADPs.
use crate::{
    crystal::*,
    io::{scoped, shelx},
    native::{
        ls,
        params::{Point, Vars},
    },
};
use anyhow::{Context, Result, ensure};
use nalgebra::DVector;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, PartialEq)]
enum Field {
    Xyz,
    Tensor,
    Occ,
}
struct Entry {
    site: usize,
    field: Field,
    cols: Vec<usize>,
}
impl Entry {
    fn pack(&self, p: &Point, out: &mut Vec<f64>) {
        match self.field {
            Field::Xyz => out.extend_from_slice(p.positions[self.site].as_slice()),
            Field::Tensor => out.extend(six(p.thermal[self.site])),
            Field::Occ => out.push(p.occupancy[self.site]),
        }
    }
}
pub(super) struct Motion {
    base: Point,
    vars: Vars,
    fields: Vec<Entry>,
    columns: Vec<usize>,
    start: Vec<f64>,
}
fn kind_needs_motion(a: &Atom, riding: bool) -> bool {
    let ring = matches!(
        a.afix,
        6 | 9 | 56 | 59 | 66 | 69 | 76 | 79 | 106 | 109 | 116 | 119
    ) && !a.is_h();
    ring || a.coord_code.iter().chain(&a.u_code).any(Option::is_some)
        || (riding
            && a.is_h()
            && (matches!(a.afix % 10, 4 | 7 | 8) || matches!(a.afix, 13 | 23 | 43 | 163)))
}
impl Motion {
    pub fn new(
        model: &Model,
        o: &Value,
        structure: &mut Value,
        control: &mut Value,
        notes: &mut Vec<String>,
    ) -> Result<Option<Self>> {
        let riding = o["hydrogens"] == "riding";
        if o["controls"] == false
            || !control.is_object()
            || (!model.atoms.iter().any(|a| kind_needs_motion(a, riding))
                && !model
                    .cards
                    .iter()
                    .any(|l| matches!(shelx::key(l).as_str(), "RIGID" | "SAMEGROUP")))
        {
            return Ok(None);
        }
        let mut m = ls::clean(model);
        m.cards = scoped::cards(&m)?;
        // The Pro adapter supplies rotations and intensity corrections.
        m.cards
            .retain(|l| !matches!(shelx::key(l).as_str(), "RADP" | "SWAT" | "EXTI"));
        if let Some(items) = o["constraints"].as_array() {
            for c in items {
                let kind = match c["type"].as_str() {
                    Some("equal_xyz") => "EXYZ",
                    Some("equal_adp") => "EADP",
                    _ => continue,
                };
                let atoms = c["atoms"]
                    .as_array()
                    .context("关联约束缺少位点")?
                    .iter()
                    .map(|v| v.as_str().context("关联位点名称无效"))
                    .collect::<Result<Vec<_>>>()?;
                m.cards.push(format!("{kind} {}", atoms.join(" ")))
            }
        }
        let mut options = o.clone();
        if options["hydrogens"].is_null() {
            options["hydrogens"] = json!("fixed")
        }
        let mut base = Point::new(&m, vec![1.]);
        let mut native_notes = vec![];
        let vars = Vars::new(&m, &mut base, &options, &mut native_notes)?;
        let complex = !vars.bodies.is_empty()
            || !vars.copies.is_empty()
            || !vars.rotors.is_empty()
            || !vars.geometries.is_empty();
        let coded = m
            .atoms
            .iter()
            .any(|a| a.coord_code.iter().chain(&a.u_code).any(Option::is_some));
        if !complex && !coded {
            return Ok(None);
        }
        let mut tensors: BTreeSet<usize> = m
            .atoms
            .iter()
            .enumerate()
            .filter_map(|(i, a)| a.u_code.iter().any(Option::is_some).then_some(i))
            .collect();
        let lookup = crate::native::params::lookup(&m);
        let ties = m
            .cards
            .iter()
            .filter(|l| shelx::key(l) == "EADP")
            .filter_map(|l| {
                crate::native::params::atom_tokens(
                    &m,
                    &lookup,
                    &l.split_whitespace().skip(1).collect::<Vec<_>>(),
                )
            })
            .collect::<Vec<_>>();
        loop {
            let before = tensors.len();
            for g in &ties {
                if g.iter().any(|i| tensors.contains(i)) {
                    tensors.extend(g)
                }
            }
            if before == tensors.len() {
                break;
            }
        }
        let mut held = BTreeSet::new();
        for a in &m.atoms {
            for (f, off) in [
                (
                    &a.coord_code[..],
                    o["xyz"] == false || a.is_h() && o["hydrogens"] != "free",
                ),
                (
                    &a.u_code[..],
                    o["adp"] == false || a.is_h() && o["hydrogens"] != "free",
                ),
            ] {
                if off {
                    for raw in f.iter().flatten().filter(|r| r.abs() >= 20.) {
                        held.insert((raw.abs() / 10.) as usize - 1);
                    }
                }
            }
        }
        let locked = vars
            .fvars
            .iter()
            .filter_map(|(k, n)| held.contains(n).then_some(*k))
            .collect::<BTreeSet<_>>();
        let mut fields = vec![];
        let mut used = BTreeSet::new();
        let mut add = |site: usize, field: Field, cols: Vec<usize>| {
            let mut cols = cols;
            cols.retain(|c| !locked.contains(c));
            cols.sort_unstable();
            cols.dedup();
            used.extend(cols.iter().copied());
            fields.push(Entry { site, field, cols });
        };
        let sites = structure["atoms"].as_array_mut().context("缺少精修位点")?;
        for (i, a) in m.atoms.iter().enumerate() {
            let terms = &vars.sites[i];
            // All Cartesian poses depend on the same fractional origin gauge.
            if !terms.xyz.is_empty() || (base.positions[i] - a.p).norm() > 1e-12 {
                add(i, Field::Xyz, terms.xyz.iter().map(|p| p.0).collect());
            }
            sites[i]["refine_xyz"] = json!(false);
            sites[i]["frac"] = json!(base.positions[i]);
            if tensors.contains(&i) {
                add(i, Field::Tensor, terms.adp.iter().map(|p| p.0).collect());
                sites[i]["refine_u"] = json!(false);
                sites[i]["u_iso"] = json!(base.thermal[i].trace() / 3.);
                if a.aniso.is_some() {
                    sites[i]["u_aniso"] = json!(super::pro::matrix(base.thermal[i]))
                }
            }
            if a.sof.is_some_and(|f| f.abs() >= 20.) {
                add(i, Field::Occ, terms.occ.iter().map(|p| p.0).collect());
                sites[i]["refine_occupancy"] = json!(false)
            }
        }
        let columns = used.into_iter().collect::<Vec<_>>();
        let index = columns
            .iter()
            .enumerate()
            .map(|(i, &k)| (k, i))
            .collect::<BTreeMap<_, _>>();
        let names = columns
            .iter()
            .map(|&j| vars.names[j].clone())
            .collect::<Vec<_>>();
        let mut start = vec![0.; columns.len()];
        let mut lower = vec![None; columns.len()];
        let mut upper = vec![None; columns.len()];
        let mut fvars = vec![];
        for &(j, id) in &vars.fvars {
            let Some(&k) = index.get(&j) else { continue };
            let f = base.fvar[id];
            start[k] = f;
            fvars.push(json!({"number":id+1,"column":k}));
            let mut bounds = (f64::NEG_INFINITY, f64::INFINITY);
            for (i, t) in vars.sites.iter().enumerate() {
                for &(col, ratio) in &t.occ {
                    if col != j || ratio.abs() < 1e-14 {
                        continue;
                    }
                    let a = f - base.occupancy[i] / ratio;
                    let b = a + 1. / ratio;
                    bounds.0 = bounds.0.max(a.min(b));
                    bounds.1 = bounds.1.min(a.max(b));
                }
                if tensors.contains(&i) && m.atoms[i].aniso.is_none() {
                    for &(col, du) in &t.adp {
                        if col != j {
                            continue;
                        }
                        let slope = du.trace() / 3.;
                        if slope.abs() < 1e-14 {
                            continue;
                        }
                        let zero = f - base.thermal[i].trace() / (3. * slope);
                        if slope > 0. {
                            bounds.0 = bounds.0.max(zero)
                        } else {
                            bounds.1 = bounds.1.min(zero)
                        }
                    }
                }
            }
            ensure!(
                bounds.0 < bounds.1 && f >= bounds.0 - 1e-8 && f <= bounds.1 + 1e-8,
                "FVAR {} 与占位或位移参数冲突",
                id + 1
            );
            if bounds.0.is_finite() {
                lower[k] = Some(bounds.0.min(f))
            }
            if bounds.1.is_finite() {
                upper[k] = Some(bounds.1.max(f))
            }
        }
        let mut site_specs = vec![];
        for entry in &mut fields {
            let field = match entry.field {
                Field::Xyz => "xyz",
                Field::Tensor => "u",
                Field::Occ => "occ",
            };
            for j in &mut entry.cols {
                *j = index[j]
            }
            site_specs.push(json!([entry.site, field, entry.cols]));
        }
        notes.extend(native_notes);
        for id in held {
            notes.push(format!(
                "FVAR {} 与本次固定的坐标或位移参数相连，保持输入值",
                id + 1
            ))
        }
        notes.push(format!(
            "通过 Rust 参数化关联 {} 个几何、占位和位移参数",
            columns.len()
        ));
        control["motion"] = json!({"names":names,"start":start,"lower":lower,"upper":upper,
            "fields":site_specs,"fvars":fvars,"rigid":vars.bodies.len(),"copies":vars.copies.len(),
            "rotors":vars.rotors.len(),"riding_geometry":vars.geometries.len()});
        Ok(Some(Self {
            base,
            vars,
            columns,
            start,
            fields,
        }))
    }
    pub fn count(&self) -> usize {
        self.columns.len()
    }
    pub fn evaluate(&self, values: &[f64], gradient: bool) -> Result<Vec<f64>> {
        ensure!(
            values.len() == self.columns.len() && values.iter().all(|v| v.is_finite()),
            "运动参数无效"
        );
        let mut dx = DVector::zeros(self.vars.names.len());
        for (k, &j) in self.columns.iter().enumerate() {
            dx[j] = values[k] - self.start[k]
        }
        let mut out = vec![];
        if gradient {
            // Differentiate the map from the fixed, initial orientation. The
            // native incremental SO(3) tangent is only valid at zero increment.
            let mut by_column = vec![vec![]; self.columns.len()];
            for entry in &self.fields {
                let len = match entry.field {
                    Field::Xyz => 3,
                    Field::Tensor => 6,
                    Field::Occ => 1,
                };
                for &col in &entry.cols {
                    by_column[col].push((entry, out.len()));
                    out.resize(out.len() + len, 0.);
                }
            }
            let mut a = Vec::with_capacity(6);
            let mut b = Vec::with_capacity(6);
            for (k, &j) in self.columns.iter().enumerate() {
                let h = 1e-6;
                let x = dx[j];
                dx[j] = x + h;
                let plus = self.base.step(&self.vars, &dx, 1.);
                dx[j] = x - h;
                let minus = self.base.step(&self.vars, &dx, 1.);
                dx[j] = x;
                for &(entry, offset) in &by_column[k] {
                    a.clear();
                    b.clear();
                    entry.pack(&plus, &mut a);
                    entry.pack(&minus, &mut b);
                    for i in 0..a.len() {
                        out[offset + i] = (a[i] - b[i]) / (2. * h)
                    }
                }
            }
        } else {
            let p = self.base.step(&self.vars, &dx, 1.);
            for entry in &self.fields {
                entry.pack(&p, &mut out)
            }
        }
        ensure!(out.iter().all(|x| x.is_finite()), "几何参数异常");
        Ok(out)
    }
}
