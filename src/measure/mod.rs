//! Saved geometric variables. Store asymmetric-unit labels and fractional
//! symmetry transforms so every value can be recalculated on the current
//! structure. Cartesian drawing primitives are derived, never persisted as data.
use crate::{
    crystal::*,
    edit::{Answer, State, select},
    geometry,
    io::cif,
    uncertainty::GeometrySu,
};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

mod commands;
mod compute;
mod exchange;
mod olex;
pub use commands::run;
pub(crate) use exchange::{load_cif, write_cif};
pub(crate) use olex::{load_shelx, write_shelx};

type Point = (usize, M, V);
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Site {
    pub label: String,
    pub image: Op,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Object {
    pub kind: String,
    pub sites: Vec<Site>,
    #[serde(default)]
    pub property: String,
    #[serde(default)]
    pub normal: Option<V>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Variable {
    pub name: String,
    pub kind: String,
    pub objects: Vec<Object>,
    #[serde(default)]
    pub publish: bool,
}
impl Site {
    fn point(&self, m: &Model) -> Result<Point> {
        let i = select::atom_id(m, &self.label)?;
        ensure!(
            m.ops.iter().any(|o| o.eq_mod(&self.image)),
            "{} 的等价操作与当前空间群不相符",
            self.label
        );
        let a = &m.atoms[i];
        ensure!(!a.is_q(), "{} 是差值峰，不能作为固定测量位点", a.key());
        Ok((i, self.image.r, self.image.apply(a.p)))
    }
    fn from(m: &Model, p: Point) -> Self {
        let a = &m.atoms[p.0];
        Self {
            label: a.key(),
            image: Op {
                r: p.1,
                t: p.2 - p.1 * a.p,
            },
        }
    }
    fn code(&self, m: &Model) -> String {
        let op = &self.image;
        if (op.r - M::identity()).norm() < 1e-7 && op.t.norm() < 1e-7 {
            return ".".into();
        }
        for (i, o) in m.ops.iter().enumerate() {
            if o.eq_mod(op) {
                let s = (op.t - o.t).map(|x| x.round() as i32 + 5);
                if s.iter().all(|k| (0..10).contains(k)) {
                    return format!("{}_{}{}{}", i + 1, s[0], s[1], s[2]);
                }
            }
        }
        op.xyz()
    }
    fn text(&self, m: &Model) -> String {
        let code = self.code(m);
        if code == "." {
            self.label.clone()
        } else {
            format!("{}@{code}", self.label)
        }
    }
}
impl Object {
    fn new(m: &Model, kind: &str, points: &[Point]) -> Result<Self> {
        let prop = if kind == "normal" { "n" } else { "" };
        let kind = match kind {
            "site" | "cg" | "center" | "centroid" => {
                if points.len() == 1 {
                    "site"
                } else {
                    "centroid"
                }
            }
            "line" => "line",
            "plane" | "normal" => "plane",
            _ => bail!("可用 site、centroid、line、plane 或 normal"),
        };
        ensure!(
            !points.is_empty() && points.len() <= 512,
            "测量对象需包含 1–512 个位点"
        );
        let normal = if matches!(kind, "line" | "plane") {
            let pos = points.iter().map(|p| m.cell.a * p.2).collect::<Vec<_>>();
            Some(compute::axis(&pos, kind == "plane", None)?.1)
        } else {
            None
        };
        Ok(Self {
            kind: kind.into(),
            sites: points.iter().map(|p| Site::from(m, *p)).collect(),
            property: prop.into(),
            normal,
        })
    }
    fn desc(&self) -> &str {
        match (self.kind.as_str(), self.property.as_str()) {
            ("plane", "c") => "plane centroid",
            ("plane", "n") => "plane normal",
            ("line", "c") => "line center",
            _ => &self.kind,
        }
    }
    fn text(&self, m: &Model) -> String {
        let labels = self
            .sites
            .iter()
            .map(|s| s.text(m))
            .collect::<Vec<_>>()
            .join(",");
        if self.kind == "site" {
            labels
        } else {
            let suffix = if self.property.is_empty() {
                String::new()
            } else {
                format!(".{}", self.property)
            };
            format!("{}({labels}){suffix}", self.kind)
        }
    }
}
pub(crate) fn valid_name(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 96
        && !s.eq_ignore_ascii_case("all")
        && !matches!(s, "-" | ".")
        && s.chars().all(|c| c.is_alphanumeric() || "_+-.".contains(c))
}
impl Variable {
    pub fn sites(&self) -> impl Iterator<Item = &Site> {
        self.objects.iter().flat_map(|o| o.sites.iter())
    }
    fn validate(&self) -> Result<()> {
        ensure!(
            valid_name(&self.name),
            "测量名可用字母、数字、点、下划线及加减号，请避开保留字 all、- 和 ."
        );
        ensure!(
            matches!(
                (self.kind.as_str(), self.objects.len()),
                ("distance" | "height" | "shift", 2) | ("angle", 2..=4)
            ),
            "测量类型与对象数目不匹配"
        );
        ensure!(self.sites().count() <= 1024, "单条测量的位点数量过多");
        for o in &self.objects {
            let min = match o.kind.as_str() {
                "site" | "centroid" => 1,
                "line" => 2,
                "plane" => 3,
                _ => bail!("无效的几何对象"),
            };
            ensure!(
                (min..=512).contains(&o.sites.len()) && (o.kind != "site" || o.sites.len() == 1),
                "{} 需要至少 {min} 个位点",
                o.kind
            );
            ensure!(
                matches!(o.property.as_str(), "" | "n" | "c")
                    && o.normal.is_none_or(|n| n.norm().is_finite()),
                "几何对象属性无效"
            );
            for r in &o.sites {
                ensure!(
                    !r.label.is_empty()
                        && r.label.len() < 200
                        && r.image.t.norm() < 1e5
                        && r.image.r.norm() < 100.
                        && (r.image.r.determinant().abs() - 1.).abs() < 1e-6,
                    "测量位点无效"
                );
            }
        }
        Ok(())
    }
    fn description(&self, m: &Model) -> String {
        self.objects
            .iter()
            .map(|o| o.text(m))
            .collect::<Vec<_>>()
            .join(" · ")
    }
}
pub(crate) fn validate(v: &[Variable]) -> Result<()> {
    ensure!(
        v.len() <= 5000 && v.iter().map(|x| x.sites().count()).sum::<usize>() <= 100000,
        "测量记录过多"
    );
    let mut names = BTreeSet::new();
    for x in v {
        x.validate()?;
        ensure!(
            names.insert(x.name.to_ascii_lowercase()),
            "测量记录 {} 重名",
            x.name
        )
    }
    Ok(())
}
pub fn values(m: &Model) -> Vec<Value> {
    if m.measurements.is_empty() {
        return vec![];
    }
    let su = GeometrySu::new(m);
    m.measurements.iter().map(|v|v.evaluate(m,&su).unwrap_or_else(|e|json!({
        "name":v.name,"kind":v.kind,"sites":v.description(m),"error":e.to_string(),"publish":v.publish
    }))).collect()
}
pub(crate) fn rename(m: &mut Model, labels: &BTreeMap<String, String>) {
    for v in &mut m.measurements {
        for object in &mut v.objects {
            for r in &mut object.sites {
                if let Some(new) = labels.get(&r.label.to_ascii_uppercase()) {
                    r.label = new.clone()
                }
            }
        }
    }
}
pub(crate) fn retain(m: &mut Model, removed: &BTreeSet<String>) {
    let n = m.measurements.len();
    m.measurements.retain(|v| {
        !v.sites()
            .any(|s| removed.contains(&s.label.to_ascii_uppercase()))
    });
    if m.measurements.len() != n {
        m.notes.push(format!(
            "已同时移除 {} 项引用所删位点的测量",
            n - m.measurements.len()
        ))
    }
}
/// Transform both the reference frame and its symmetry images, including
/// whole lattice translations, through f' = X f + d.
pub(crate) fn change_frame(m: &mut Model, x: M, inv: M, d: V, q: M) {
    for v in &mut m.measurements {
        for o in &mut v.objects {
            if let Some(n) = o.normal {
                o.normal = Some(q * n)
            }
            for r in &mut o.sites {
                r.image.r = x * r.image.r * inv;
                r.image.t = x * r.image.t + d - r.image.r * d;
            }
        }
    }
}
