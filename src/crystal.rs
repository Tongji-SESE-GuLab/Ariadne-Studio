//! Geometry uses column vectors. Atoms store physical occupancies and CIF Uij
//! (11 22 33 12 13 23). The SHELX scale for special positions is an I/O detail.
use anyhow::{Context, Result, bail, ensure};
use nalgebra::{Matrix3, Vector3};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::LazyLock,
};
pub type V = Vector3<f64>;
pub type M = Matrix3<f64>;
pub type H = [i32; 3];
pub fn v(x: H) -> V {
    V::from(x.map(f64::from))
}
pub fn wrap(x: V) -> V {
    x.map(|t| t.rem_euclid(1.0))
        .map(|t| if t > 1. - 1e-9 { 0. } else { t })
}
pub fn finite(v: f64) -> Result<f64> {
    ensure!(v.is_finite(), "数值必须有限");
    Ok(v)
}
pub fn number(s: &str) -> Result<f64> {
    let s = s.trim().replace('−', "-");
    let x = if let Some((a, b)) = s.split_once('/') {
        ensure!(!b.contains('/'), "分数需要一个分子和一个分母");
        number(a)? / number(b)?
    } else if let Some((a, b)) = s.split_once('(') {
        format!("{}{}", a, b.split_once(')').map(|x| x.1).unwrap_or("")).parse()?
    } else {
        s.parse().with_context(|| format!("无效数值 {s}"))?
    };
    finite(x)
}
pub fn values(x: &[&str]) -> Result<Vec<f64>> {
    x.iter().map(|x| number(x)).collect()
}
pub fn vector(x: &[&str]) -> Result<V> {
    ensure!(x.len() == 3, "需要三个坐标分量");
    Ok(V::from_row_slice(&values(x)?))
}
pub fn tensor(t: [f64; 6]) -> M {
    M::new(t[0], t[3], t[4], t[3], t[1], t[5], t[4], t[5], t[2])
}
pub fn six(t: M) -> [f64; 6] {
    [
        t[(0, 0)],
        t[(1, 1)],
        t[(2, 2)],
        t[(0, 1)],
        t[(0, 2)],
        t[(1, 2)],
    ]
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Cell {
    pub params: [f64; 6],
    pub a: M,
    pub inv: M,
    pub volume: f64,
}
impl Cell {
    pub fn new(params: [f64; 6]) -> Result<Self> {
        let [a, b, c, alpha, beta, gamma] = params;
        ensure!(
            params[..3].iter().all(|x| (0.1..100000.).contains(x))
                && params[3..].iter().all(|x| (0.01..179.99).contains(x)),
            "晶胞参数超出范围"
        );
        let (ca, cb, cg, sg) = (
            alpha.to_radians().cos(),
            beta.to_radians().cos(),
            gamma.to_radians().cos(),
            gamma.to_radians().sin(),
        );
        let y = (ca - cb * cg) / sg;
        let z2 = 1. - cb * cb - y * y;
        ensure!(z2 > 1e-10, "晶胞的度量张量非正定");
        let a = M::new(a, b * cg, c * cb, 0., b * sg, c * y, 0., 0., c * z2.sqrt());
        let inv = a.try_inverse().context("晶胞不可逆")?;
        ensure!(inv.norm() < 28., "晶胞过度倾斜");
        Ok(Self {
            params,
            a,
            inv,
            volume: a.determinant(),
        })
    }
    pub fn from_matrix(a: M) -> Result<Self> {
        let [x, y, z] = [0, 1, 2].map(|i| a.column(i));
        Self::new([
            x.norm(),
            y.norm(),
            z.norm(),
            y.angle(&z).to_degrees(),
            x.angle(&z).to_degrees(),
            x.angle(&y).to_degrees(),
        ])
    }
    pub fn reciprocal(&self, h: H) -> V {
        self.inv.transpose() * v(h)
    }
    pub fn d(&self, h: H) -> f64 {
        1. / self.reciprocal(h).norm()
    }
    pub fn adp_matrix(&self) -> M {
        self.a * M::from_diagonal(&V::from_fn(|i, _| self.inv.row(i).norm()))
    }
    pub fn cart_u(&self, t: [f64; 6]) -> M {
        let a = self.adp_matrix();
        a * tensor(t) * a.transpose()
    }
    pub fn cif_u(&self, t: M) -> [f64; 6] {
        let a = self.adp_matrix().try_inverse().unwrap();
        six(a * t * a.transpose())
    }
    pub fn within(&self, delta: V, r: f64, mut visit: impl FnMut(H, V, f64)) {
        let span = V::from_fn(|k, _| self.inv.row(k).norm() * r + 1e-9);
        let lo = (-delta - span).map(|t| t.ceil() as i32);
        let hi = (-delta + span).map(|t| t.floor() as i32);
        for x in lo.x..=hi.x {
            for y in lo.y..=hi.y {
                for z in lo.z..=hi.z {
                    let h = [x, y, z];
                    let d = self.a * (delta + v(h));
                    let l = d.norm();
                    if l <= r + 1e-9 {
                        visit(h, d, l)
                    }
                }
            }
        }
    }
    /// Exact closest vector in the upper triangular Cartesian cell basis.
    pub fn closest(&self, delta: V) -> (H, V, f64) {
        let a = self.a;
        let mut h = delta.map(|x| -x.round() as i32);
        let mut best = self.a * (delta + h.cast::<f64>());
        let mut norm = best.norm_squared();
        let range = |c: f64, r: f64| (c - r).ceil() as i32..=(c + r).floor() as i32;
        for k in range(-delta.z, norm.sqrt() / a[(2, 2)]) {
            let z = delta.z + k as f64;
            let dz = a[(2, 2)] * z;
            let rem = norm - dz * dz;
            if rem < 0. {
                continue;
            }
            for j in range(-delta.y - a[(1, 2)] * z / a[(1, 1)], rem.sqrt() / a[(1, 1)]) {
                let y = delta.y + j as f64;
                let dy = a[(1, 1)] * y + a[(1, 2)] * z;
                if dz * dz + dy * dy > norm {
                    continue;
                }
                let i = (-delta.x - (a[(0, 1)] * y + a[(0, 2)] * z) / a[(0, 0)]).round() as i32;
                let d = a * (delta + v([i, j, k]));
                if d.norm_squared() < norm {
                    best = d;
                    norm = d.norm_squared();
                    h = Vector3::new(i, j, k);
                }
            }
        }
        (h.into(), best, norm.sqrt())
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Op {
    pub r: M,
    pub t: V,
}
impl Op {
    pub fn identity() -> Self {
        Self {
            r: M::identity(),
            t: V::zeros(),
        }
    }
    pub fn apply(&self, p: V) -> V {
        self.r * p + self.t
    }
    pub fn reciprocal(&self, h: H) -> H {
        (self.r.transpose() * v(h)).map(|x| x.round() as i32).into()
    }
    pub fn parse(txt: &str) -> Result<Self> {
        let s = txt
            .to_ascii_lowercase()
            .replace([' ', '*', '\'', '"'], "")
            .replace('−', "-");
        let rows = s.split(',').collect::<Vec<_>>();
        ensure!(rows.len() == 3, "对称操作需包含 x,y,z 三行，收到 {txt}");
        let mut r = M::zeros();
        let mut t = V::zeros();
        for (i, row) in rows.iter().enumerate() {
            for w in row.replace('-', "+-").split('+').filter(|s| !s.is_empty()) {
                if let Some(k) = ['x', 'y', 'z'].iter().position(|&c| w.ends_with(c)) {
                    let f = &w[..w.len() - 1];
                    let a = match f {
                        "" => 1.,
                        "-" => -1.,
                        _ => number(f)?,
                    };
                    ensure!(a.abs() <= 8. && a.fract() == 0., "无效的旋转系数");
                    r[(i, k)] += a;
                } else {
                    t[i] += number(w)?;
                }
            }
        }
        ensure!(
            (r.determinant().abs() - 1.).abs() < 1e-6 && t.iter().all(|x| x.abs() <= 1e5),
            "无效对称操作 {txt}"
        );
        Ok(Self { r, t })
    }
    pub fn xyz(&self) -> String {
        (0..3)
            .map(|i| {
                let mut s = String::new();
                for (j, c) in ['x', 'y', 'z'].iter().enumerate() {
                    let k = self.r[(i, j)].round() as i32;
                    if k == 0 {
                        continue;
                    }
                    if k < 0 {
                        s.push('-')
                    } else if !s.is_empty() {
                        s.push('+')
                    }
                    if k.abs() != 1 {
                        s.push_str(&k.abs().to_string())
                    }
                    s.push(*c)
                }
                let f = self.t[i];
                if f.abs() > 1e-8 {
                    if f > 0. {
                        s.push('+')
                    } else {
                        s.push('-')
                    }
                    if let Some(d) =
                        (1..=96).find(|&d| ((f * d as f64).round() - f * d as f64).abs() < 1e-6)
                    {
                        s.push_str(&format!("{}", (f.abs() * d as f64).round() as i64));
                        if d != 1 {
                            s.push_str(&format!("/{d}"))
                        }
                    } else {
                        s.push_str(&format!("{:.10}", f.abs()))
                    }
                }
                s
            })
            .collect::<Vec<_>>()
            .join(",")
    }
    pub fn canonical(&self) -> Self {
        Self {
            r: self.r,
            t: wrap(self.t),
        }
    }
    pub fn eq_mod(&self, b: &Self) -> bool {
        (self.r - b.r).norm() < 1e-6 && (self.t - b.t).map(|x| x - x.round()).norm() < 1e-5
    }
    pub fn compose(&self, b: &Self) -> Self {
        Self {
            r: self.r * b.r,
            t: wrap(self.r * b.t + self.t),
        }
    }
    pub fn inv(&self) -> Self {
        let r = self.r.try_inverse().unwrap();
        Self { r, t: -r * self.t }
    }
}
#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct Group {
    pub no: u16,
    pub hm: String,
    pub xhm: String,
    pub short: String,
    pub hall: String,
    pub reference: bool,
    pub system: String,
    pub point: String,
    pub ops: Vec<String>,
}
pub static GROUPS: LazyLock<Vec<Group>> =
    LazyLock::new(|| serde_json::from_str(include_str!("../assets/groups.json")).unwrap());
static OPS: LazyLock<Vec<Vec<Op>>> = LazyLock::new(|| {
    GROUPS
        .iter()
        .map(|g| {
            g.ops
                .iter()
                .map(|x| Op::parse(x).expect("space group table"))
                .collect()
        })
        .collect()
});
pub fn group_ops(g: &Group) -> Vec<Op> {
    g.ops.iter().map(|x| Op::parse(x).unwrap()).collect()
}
pub fn group(name: &str) -> Option<&'static Group> {
    let norm = |x: &str| {
        x.to_ascii_lowercase()
            .replace([' ', '_', '(', ')'], "")
            .replace('−', "-")
            .replace("-3m:", "-3m:")
    };
    let q = norm(name);
    GROUPS
        .iter()
        .find(|g| norm(&g.xhm) == q)
        .or_else(|| {
            GROUPS
                .iter()
                .find(|g| norm(&g.short) == q || norm(&g.hm) == q)
        })
        .or_else(|| GROUPS.iter().find(|g| g.reference && g.no.to_string() == q))
}
pub fn match_group(ops: &[Op]) -> Option<&'static Group> {
    let k = OPS.iter().position(|vec| {
        vec.len() == ops.len() && ops.iter().all(|o| vec.iter().any(|b| o.eq_mod(b)))
    })?;
    Some(&GROUPS[k])
}
pub fn shelx_ops(latt: i32, gens: &[Op]) -> Result<Vec<Op>> {
    let cent: &[[f64; 3]] = match latt.unsigned_abs() {
        1 => &[],
        2 => &[[0.5; 3]],
        3 => &[[2. / 3., 1. / 3., 1. / 3.], [1. / 3., 2. / 3., 2. / 3.]],
        4 => &[[0., 0.5, 0.5], [0.5, 0., 0.5], [0.5, 0.5, 0.]],
        5 => &[[0., 0.5, 0.5]],
        6 => &[[0.5, 0., 0.5]],
        7 => &[[0.5, 0.5, 0.]],
        _ => bail!("不支持的 LATT {latt}"),
    };
    let mut ops = vec![Op::identity()];
    for g in gens {
        if !ops.iter().any(|o| o.eq_mod(g)) {
            ops.push(g.canonical())
        }
    }
    if latt > 0 {
        for k in 0..ops.len() {
            let neg = Op {
                r: -ops[k].r,
                t: wrap(-ops[k].t),
            };
            if !ops.iter().any(|o| o.eq_mod(&neg)) {
                ops.push(neg)
            }
        }
    }
    let base = ops.len();
    for t in cent {
        for k in 0..base {
            let op = Op {
                r: ops[k].r,
                t: wrap(ops[k].t + V::from(*t)),
            };
            if !ops.iter().any(|o| o.eq_mod(&op)) {
                ops.push(op)
            }
        }
    }
    ensure!(ops.len() <= 384, "对称操作过多");
    Ok(ops)
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct Element {
    pub z: u8,
    pub mass: f64,
    pub cov: f64,
    pub vdw: f64,
    pub metal: bool,
    pub f: Option<[f64; 9]>,
}
pub static ELEMENTS: LazyLock<BTreeMap<String, Element>> =
    LazyLock::new(|| serde_json::from_str(include_str!("../assets/elements.json")).unwrap());
pub fn symbol(s: &str) -> Result<String> {
    let mut s = s
        .trim_start_matches(|c: char| !c.is_ascii_alphabetic())
        .chars()
        .take_while(|c| c.is_ascii_alphabetic());
    let a = s.next().context("元素名为空")?.to_ascii_uppercase();
    let b = s.next().map(|c| c.to_ascii_lowercase());
    let mut name = a.to_string();
    if let Some(c) = b {
        let k = format!("{a}{c}");
        if ELEMENTS.contains_key(&k) {
            name = k
        }
    }
    ensure!(
        name == "Q" || ELEMENTS.contains_key(&name),
        "未知元素 {name}"
    );
    Ok(name)
}
pub fn strict_symbol(s: &str) -> Result<String> {
    let el = symbol(s)?;
    ensure!(s.eq_ignore_ascii_case(&el), "未知元素 {s}");
    Ok(el)
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Atom {
    pub label: String,
    pub el: String,
    pub p: V,
    pub occ: f64,
    pub u: f64,
    pub aniso: Option<[f64; 6]>,
    pub part: i32,
    pub resi: String,
    pub afix: i32,
    pub peak: Option<f64>,
    pub sof: Option<f64>,
    pub u_link: Option<f64>,
    pub fixed: [bool; 5],
    pub charge: i32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pdb: Option<Box<crate::io::pdb::Site>>,
    #[serde(default)]
    pub assembly: String,
    #[serde(default)]
    pub coord_code: [Option<f64>; 3],
    /// Partial fixed or FVAR-coded SHELX U11 U22 U33 U12 U13 U23, or Uiso in component 0.
    #[serde(default, skip_serializing_if = "no_displacement_codes")]
    pub u_code: [Option<f64>; 6],
    #[serde(default)]
    pub sigma: Option<V>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub occ_su: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub u_su: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aniso_su: Option<[f64; 6]>,
}
fn no_displacement_codes(t: &[Option<f64>; 6]) -> bool {
    t.iter().all(Option::is_none)
}
impl Atom {
    pub fn new(label: &str, el: &str, p: V) -> Self {
        Self {
            label: label.into(),
            el: el.into(),
            p,
            occ: 1.,
            u: 0.04,
            aniso: None,
            part: 0,
            resi: String::new(),
            afix: 0,
            peak: None,
            sof: None,
            u_link: None,
            fixed: [false, false, false, true, false],
            charge: 0,
            pdb: None,
            assembly: String::new(),
            coord_code: [None; 3],
            u_code: [None; 6],
            sigma: None,
            occ_su: None,
            u_su: None,
            aniso_su: None,
        }
    }
    pub fn key(&self) -> String {
        if self.resi.is_empty() {
            self.label.clone()
        } else {
            format!(
                "{}_{}",
                self.label,
                crate::io::scoped::residue_id(&self.resi)
            )
        }
    }
    pub fn is_h(&self) -> bool {
        self.el == "H" || self.el == "D"
    }
    pub fn is_q(&self) -> bool {
        self.el == "Q"
    }
    pub fn elem(&self) -> Option<&'static Element> {
        ELEMENTS.get(&self.el)
    }
    pub fn cov(&self) -> f64 {
        self.elem().map_or(0.3, |e| e.cov)
    }
    pub fn vdw(&self) -> f64 {
        self.elem().map_or(1.2, |e| e.vdw)
    }
    pub fn z(&self) -> u8 {
        self.elem().map_or(0, |e| e.z)
    }
    pub fn u_cart(&self, c: &Cell) -> M {
        self.aniso
            .map_or_else(|| M::identity() * self.u, |t| c.cart_u(t))
    }
    pub fn exclusive(&self, b: &Atom) -> bool {
        self.part != 0 && b.part != 0 && self.part != b.part && self.assembly == b.assembly
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ResidualSite {
    pub frac: V,
    pub near: String,
    pub distance: f64,
    /// Symmetry equivalent next to the displayed ASU site.
    #[serde(default)]
    pub display_frac: Option<V>,
}
#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct Metrics {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub trace: Option<std::sync::Arc<crate::quality::cycles::Trace>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fit_parameters: Option<std::sync::Arc<crate::quality::parameters::Report>>,
    pub r_int: Option<f64>,
    pub r_sigma: Option<f64>,
    pub r_meas: Option<f64>,
    pub r_pim: Option<f64>,
    pub observed: Option<usize>,
    pub restraints: Option<usize>,
    pub gof_restrained: Option<f64>,
    pub mean_shift: Option<f64>,
    pub residual_rms: Option<f64>,
    pub residual_sites: [Option<ResidualSite>; 2],
    pub residual_source: Option<String>,
    pub data_source: Option<String>,
    pub result_source: Option<String>,
    pub measured: Option<usize>,
    pub unique: Option<usize>,
    pub d_min: Option<f64>,
    pub d_max: Option<f64>,
    pub redundancy: Option<f64>,
    pub mean_i_sigma: Option<f64>,
    pub chi_squared: Option<f64>,
    pub npd: Option<usize>,
    pub shift_parameter: Option<String>,
    pub sigma_rmse: Option<f64>,
    pub rank: Option<usize>,
    pub diffraction_rank: Option<usize>,
    pub dof: Option<i64>,
    pub n_free: Option<usize>,
    pub r1_free: Option<f64>,
    pub wr2_free: Option<f64>,
    pub max_correlation: Option<f64>,
    pub correlated_parameters: Option<String>,
    pub cc_half: Option<f64>,
    pub merged_i_sigma: Option<f64>,
    pub threshold: Option<String>,
    pub wr2_gt: Option<f64>,
    pub completeness_full: Option<f64>,
    pub theta_full: Option<f64>,
    pub friedel_pairs: Option<usize>,
    pub friedel_coverage: Option<f64>,
    pub point_completeness: Option<f64>,
    pub theta_min: Option<f64>,
    pub theta_max: Option<f64>,
    #[serde(default)]
    pub r1_all: Option<f64>,
    pub r1: Option<f64>,
    pub wr2: Option<f64>,
    pub gof: Option<f64>,
    pub residual: [Option<f64>; 2],
    pub completeness: Option<f64>,
    pub reflections: Option<usize>,
    pub parameters: Option<usize>,
    pub shift: Option<f64>,
    pub flack: Option<String>,
}
impl Metrics {
    /// Preserve missing fields from a second representation of the same model.
    pub(crate) fn supplement(&mut self, other: &Self) {
        macro_rules! fill {
            ($($field:ident),+) => { $(if self.$field.is_none(){self.$field=other.$field.clone()})+ };
        }
        self.fit_parameters =
            crate::quality::parameters::supplement(&self.fit_parameters, &other.fit_parameters);
        fill!(
            trace,
            r_int,
            r_sigma,
            r_meas,
            r_pim,
            observed,
            restraints,
            gof_restrained,
            mean_shift,
            residual_rms,
            residual_source,
            data_source,
            result_source,
            measured,
            unique,
            d_min,
            d_max,
            redundancy,
            mean_i_sigma,
            chi_squared,
            npd,
            threshold,
            wr2_gt,
            completeness_full,
            theta_full,
            shift_parameter,
            sigma_rmse,
            rank,
            diffraction_rank,
            dof,
            n_free,
            r1_free,
            wr2_free,
            max_correlation,
            correlated_parameters,
            cc_half,
            merged_i_sigma,
            friedel_pairs,
            friedel_coverage,
            point_completeness,
            theta_min,
            theta_max,
            r1_all,
            r1,
            wr2,
            gof,
            completeness,
            reflections,
            parameters,
            shift,
            flack
        );
        for i in 0..2 {
            if self.residual[i].is_none() {
                self.residual[i] = other.residual[i];
                self.residual_sites[i] = other.residual_sites[i].clone();
            }
        }
    }
}
/// A directed pair in the ASU and the full affine transform applied to its second site.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ImageBond {
    pub a: usize,
    pub b: usize,
    pub image: Op,
    pub enabled: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Model {
    pub title: String,
    pub cell: Cell,
    pub group: String,
    pub ops: Vec<Op>,
    pub wavelength: f64,
    pub z: f64,
    pub atoms: Vec<Atom>,
    pub fvar: Vec<f64>,
    /// Reference labels in SAME instruction order, independent of atom sorting.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub same_refs: Vec<Vec<String>>,
    pub cards: Vec<String>,
    pub sfac: Vec<String>,
    pub unit: Vec<f64>,
    pub bonds: BTreeSet<(usize, usize)>,
    pub exclude: BTreeSet<(usize, usize)>,
    /// Explicit chemical order per ASU pair. 4 denotes aromatic, as in MDL V2000.
    #[serde(default, skip_serializing_if = "BTreeSet::is_empty")]
    pub bond_orders: BTreeSet<(usize, usize, u8)>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub image_bonds: Vec<ImageBond>,
    #[serde(default, skip_serializing_if = "BTreeSet::is_empty")]
    pub imported_bonds: BTreeSet<(usize, usize)>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cif_tables: Vec<crate::io::records::CifTable>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub measurements: Vec<crate::measure::Variable>,
    pub metadata: BTreeMap<String, String>,
    pub metrics: Metrics,
    pub notes: Vec<String>,
    #[serde(default)]
    pub hklf: String,
    #[serde(default)]
    pub extra: Vec<String>,
    #[serde(default)]
    pub omit: BTreeSet<H>,
    /// Packed lower triangle on fractional xyz in the current atom order.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub xyz_cov: Option<std::sync::Arc<Vec<f64>>>,
    /// Tabulated factors are deduplicated in the project archive.
    #[serde(skip)]
    pub tsc: Option<std::sync::Arc<crate::tsc::Table>>,
}
impl Model {
    pub fn new(title: &str, cell: Cell, ops: Vec<Op>) -> Self {
        let group = match_group(&ops)
            .map(|g| g.xhm.clone())
            .unwrap_or_else(|| "Custom".into());
        Self {
            title: title.into(),
            cell,
            group,
            ops,
            wavelength: 0.71073,
            z: 1.,
            atoms: vec![],
            fvar: vec![1.],
            cards: vec![],
            same_refs: vec![],
            sfac: vec![],
            unit: vec![],
            bonds: BTreeSet::new(),
            exclude: BTreeSet::new(),
            bond_orders: Default::default(),
            image_bonds: vec![],
            imported_bonds: BTreeSet::new(),
            metadata: BTreeMap::new(),
            measurements: vec![],
            cif_tables: vec![],
            metrics: Metrics::default(),
            notes: vec![],
            hklf: "HKLF 4".into(),
            extra: vec![],
            omit: BTreeSet::new(),
            xyz_cov: None,
            tsc: None,
        }
    }
    pub fn validate(&self) -> Result<()> {
        ensure!(
            self.z > 0.
                && self.wavelength > 0.
                && self.z.is_finite()
                && self.wavelength.is_finite(),
            "Z 或波长无效"
        );
        ensure!(
            !self.ops.is_empty()
                && self.ops.len() <= 384
                && self.ops.iter().any(|x| x.eq_mod(&Op::identity())),
            "空间群缺少恒等操作或数量无效"
        );
        ensure!(
            self.atoms.len() <= 200_000 && self.ops.len() * self.atoms.len() <= 3_000_000,
            "晶胞原子数过大"
        );
        for op in &self.ops {
            ensure!(
                op.r.iter()
                    .chain(op.t.iter())
                    .all(|x| x.is_finite() && x.abs() < 1e6)
                    && (op.r.determinant().abs() - 1.).abs() < 1e-6,
                "对称操作无效"
            );
        }
        ensure!(
            self.fvar.iter().all(|f| f.is_finite()),
            "自由变量应为有限数值"
        );
        crate::measure::validate(&self.measurements)?;
        for t in &self.cif_tables {
            t.validate()?;
        }
        let mut known = BTreeSet::new();
        for a in &self.atoms {
            ensure!(
                !a.label.is_empty()
                    && a.label.len() < 100
                    && !a.label.chars().any(char::is_whitespace),
                "原子名 {} 无效",
                a.label
            );
            ensure!(a.is_q() || a.elem().is_some(), "未知元素 {}", a.el);
            ensure!(
                a.p.iter().all(|c| c.is_finite() && c.abs() < 1e5)
                    && a.u.is_finite()
                    && a.occ.is_finite()
                    && a.occ.abs() <= 100.,
                "{} 的坐标、占位或热参数无效",
                a.label
            );
            ensure!(
                a.aniso.iter().flatten().all(|x| x.is_finite())
                    && a.u_code.iter().flatten().all(|x| x.is_finite()),
                "{} 的 Uij 无效",
                a.label
            );
            ensure!(
                known.insert(a.key().to_ascii_lowercase()),
                "原子名重复 {}",
                a.key()
            );
        }
        let mut prev = None;
        for &(i, j, n) in &self.bond_orders {
            ensure!(
                i < j && j < self.atoms.len() && (1..=4).contains(&n) && prev != Some((i, j)),
                "键级或引用无效"
            );
            prev = Some((i, j))
        }
        for item in &self.image_bonds {
            ensure!(
                item.a < self.atoms.len() && item.b < self.atoms.len(),
                "对称像连接引用已删除位点"
            )
        }
        for &(a, b) in self
            .bonds
            .iter()
            .chain(self.exclude.iter())
            .chain(&self.imported_bonds)
        {
            ensure!(a < b && b < self.atoms.len(), "键引用的原子已不存在")
        }
        Ok(())
    }
    pub fn order(&self, a: usize, b: usize) -> Option<u8> {
        let (i, j) = pair(a, b);
        self.bond_orders
            .range((i, j, 0)..=(i, j, 4))
            .next()
            .map(|p| p.2)
    }
    pub fn bond_order(&mut self, a: usize, b: usize, n: u8) {
        let (i, j) = pair(a, b);
        if let Some(old) = self.order(i, j) {
            self.bond_orders.remove(&(i, j, old));
        }
        if n > 0 {
            self.bond_orders.insert((i, j, n));
        }
    }
    pub fn cell_su(&self) -> [f64; 6] {
        self.extra
            .iter()
            .find(|l| l.starts_with("ZERR ") || l.to_ascii_uppercase().starts_with("ZERR "))
            .and_then(|l| {
                values(&l.split_whitespace().skip(2).collect::<Vec<_>>())
                    .ok()?
                    .try_into()
                    .ok()
            })
            .unwrap_or([0.; 6])
    }
    pub fn centrosymmetric(&self) -> bool {
        self.ops.iter().any(|o| (o.r + M::identity()).norm() < 1e-8)
    }
    pub fn orbit(&self, p: V) -> Vec<(usize, V)> {
        let mut seen = Vec::new();
        for (i, o) in self.ops.iter().enumerate() {
            let q = wrap(o.apply(p));
            if !seen.iter().any(|&(_, t): &(usize, V)| {
                let d = q - t;
                let x = d.map(|x| x - x.round());
                (self.cell.a * x).norm_squared() < 4e-6
            }) {
                seen.push((i, q))
            }
        }
        seen
    }
    pub fn mult(&self, p: V) -> usize {
        self.orbit(p).len()
    }
    pub fn counts(&self) -> BTreeMap<String, f64> {
        let mut m = BTreeMap::new();
        for a in self.atoms.iter().filter(|a| !a.is_q()) {
            *m.entry(a.el.clone()).or_default() += a.occ * self.mult(a.p) as f64;
        }
        if m.is_empty() {
            for (e, n) in self.sfac.iter().zip(self.unit.iter()) {
                m.insert(e.clone(), *n);
            }
        }
        m
    }
    pub fn formula(&self) -> String {
        let m = self.counts();
        let mut names = m.keys().collect::<Vec<_>>();
        if m.contains_key("C") {
            names.sort_by_key(|s| match s.as_str() {
                "C" => 0,
                "H" => 1,
                _ => 2,
            });
        }
        names
            .into_iter()
            .map(|el| {
                let n = m[el] / self.z;
                let suffix = if (n - 1.).abs() < 1e-5 {
                    String::new()
                } else {
                    format!("{:.4}", n)
                        .trim_end_matches('0')
                        .trim_end_matches('.')
                        .into()
                };
                format!("{el}{suffix}")
            })
            .collect::<Vec<_>>()
            .join(" ")
    }
    pub fn density(&self) -> f64 {
        self.counts()
            .iter()
            .map(|(e, n)| ELEMENTS.get(e).map_or(0., |t| t.mass * n))
            .sum::<f64>()
            / self.cell.volume
            / 0.602214076
    }
    pub fn is_absent(&self, h: H) -> bool {
        self.ops.iter().any(|o| {
            o.reciprocal(h) == h && {
                let ph = v(h).dot(&o.t);
                (ph - ph.round()).abs() > 1e-6
            }
        })
    }
    pub fn new_label(&self, el: &str) -> String {
        let used = self
            .atoms
            .iter()
            .map(|a| a.label.to_ascii_uppercase())
            .collect::<BTreeSet<_>>();
        (1..)
            .map(|i| format!("{el}{i}"))
            .find(|s| !used.contains(&s.to_ascii_uppercase()))
            .unwrap()
    }
    pub fn fix_unit(&mut self) {
        let c = self.counts();
        for e in c.keys() {
            if !self.sfac.contains(e) {
                self.sfac.push(e.clone())
            }
        }
        self.unit = self
            .sfac
            .iter()
            .map(|e| c.get(e).copied().unwrap_or(0.))
            .collect();
    }
}
pub fn pair(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}
