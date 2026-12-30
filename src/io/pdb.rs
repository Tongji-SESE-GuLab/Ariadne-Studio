//! PDB and PDBx/mmCIF store ADPs in an orthogonal frame. Convert both
//! positions and displacement tensors to the common crystal setting.
use super::cif::{Block, quote};
use crate::crystal::*;
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

const B: f64 = 8. * std::f64::consts::PI * std::f64::consts::PI;
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Site {
    pub id: String,
    pub name: String,
    pub alt: String,
    pub comp: String,
    pub chain: String,
    pub seq: String,
    pub ins: String,
    pub polymer: bool,
    #[serde(default)]
    pub label_asym: String,
    #[serde(default)]
    pub label_seq: String,
    #[serde(default)]
    pub label_atom: String,
    #[serde(default)]
    pub label_comp: String,
    #[serde(default)]
    pub entity: String,
}
impl Site {
    pub fn label(&self) -> String {
        let name = self.name.replace(char::is_whitespace, "");
        format!("{name}_{}", self.id)
    }
    pub fn decorate(&self, a: &mut Atom) {
        if !self.alt.is_empty() {
            a.part = self.alt.chars().next().unwrap() as i32;
            a.assembly = format!("{}:{}{}", self.chain, self.seq, self.ins);
        }
        a.pdb = Some(Box::new(self.clone()));
    }
    pub fn from_cif(b: &Block, i: usize) -> Self {
        let field = |key: &str| b.row(&[key], i).to_owned();
        let first = |auth: &str, label: &str| b.row(&[auth, label], i).to_owned();
        let mut site = Self {
            id: field("atom_site_id"),
            name: first("atom_site_auth_atom_id", "atom_site_label_atom_id"),
            alt: first("atom_site_label_alt_id", "atom_site_auth_alt_id"),
            comp: first("atom_site_auth_comp_id", "atom_site_label_comp_id"),
            chain: first("atom_site_auth_asym_id", "atom_site_label_asym_id"),
            seq: first("atom_site_auth_seq_id", "atom_site_label_seq_id"),
            ins: field("atom_site_pdbx_pdb_ins_code"),
            polymer: field("atom_site_group_pdb").eq_ignore_ascii_case("ATOM"),
            label_atom: field("atom_site_label_atom_id"),
            label_comp: field("atom_site_label_comp_id"),
            label_asym: field("atom_site_label_asym_id"),
            label_seq: field("atom_site_label_seq_id"),
            entity: field("atom_site_label_entity_id"),
        };
        if site.id.is_empty() {
            site.id = (i + 1).to_string()
        }
        if site.name.is_empty() {
            site.name = field("atom_site_type_symbol")
        }
        site
    }
    fn for_export(a: &Atom) -> Self {
        let mut s = if let Some(site) = &a.pdb {
            (**site).clone()
        } else {
            Self {
                name: a.label.clone(),
                comp: "MOL".into(),
                chain: "A".into(),
                seq: "1".into(),
                ..Default::default()
            }
        };
        if a.pdb.is_some() && s.label() != a.label {
            s.name = a.label.clone();
            s.label_atom.clear();
        }
        if a.part == 0 {
            s.alt.clear()
        } else if s.alt.chars().next().map(|c| c as i32) != Some(a.part) {
            let n = a.part.unsigned_abs();
            s.alt = if (1..=26).contains(&n) {
                ((b'A' + (n - 1) as u8) as char).to_string()
            } else if (33..=126).contains(&n) {
                (n as u8 as char).to_string()
            } else {
                n.to_string()
            }
        }
        s
    }
    fn record(&self) -> &'static str {
        if self.polymer { "ATOM" } else { "HETATM" }
    }
}

/// Orthogonal transform from file axes to A = [a,b,c] in standard orientation.
/// SCALE rows are rounded to 6 decimals, so project onto the nearest rotation.
pub struct Frame {
    pub rot: M,
    pub offset: V,
}
impl Frame {
    fn new(cell: &Cell, scale: Option<M>, offset: V) -> Result<Self> {
        let mut rot = scale.map(|q| cell.a * q).unwrap_or_else(M::identity);
        ensure!(
            (rot.transpose() * rot - M::identity()).norm() < 0.01 && rot.determinant() > 0.,
            "SCALE 矩阵与晶胞不匹配"
        );
        if (rot - M::identity()).norm() <= cell.a.norm() * 1.6e-6 {
            rot = M::identity()
        } else {
            for _ in 0..4 {
                rot = (rot + rot.try_inverse().context("SCALE 矩阵不可逆")?.transpose()) * 0.5
            }
        }
        Ok(Self { rot, offset })
    }
    pub fn from_cif(b: &Block, cell: &Cell) -> Result<Self> {
        let mut mat = M::zeros();
        let mut shift = V::zeros();
        let mut n = 0;
        for i in 1..=3 {
            for j in 1..=3 {
                if let Some(v) = b.num(&format!("atom_sites_fract_transf_matrix[{i}][{j}]")) {
                    mat[(i - 1, j - 1)] = v;
                    n += 1
                }
            }
            shift[i - 1] = b
                .num(&format!("atom_sites_fract_transf_vector[{i}]"))
                .unwrap_or_default();
        }
        ensure!(n == 0 || n == 9, "mmCIF 坐标变换缺少矩阵分量");
        Self::new(cell, (n == 9).then_some(mat), shift)
    }
    pub fn fractional(&self, cell: &Cell, p: V) -> V {
        cell.inv * (self.rot * p) + self.offset
    }
    pub fn set_cart(&self, cell: &Cell, a: &mut Atom, t: [f64; 6]) {
        let u = self.rot * tensor(t) * self.rot.transpose();
        a.aniso = Some(cell.cif_u(u));
        a.u = u.trace() / 3.;
    }
}

fn field(s: &str, a: usize, b: usize) -> &str {
    s.get(a..b.min(s.len())).unwrap_or("").trim()
}
fn charge(s: &str) -> Result<i32> {
    if s.is_empty() {
        return Ok(0);
    }
    if let Some(x) = s.strip_suffix(['+', '-']) {
        let n = if x.is_empty() { 1 } else { x.parse::<i32>()? };
        ensure!((0..=9).contains(&n), "PDB 电荷格式错误");
        return Ok(if s.ends_with('-') { -n } else { n });
    }
    Ok(s.parse()?)
}
pub fn read(text: &str) -> Result<Model> {
    let mut unit = None;
    let mut title = String::new();
    let mut sym = "P 1".to_owned();
    let mut z = 1.;
    let mut serials = BTreeMap::new();
    let mut atoms = vec![];
    let mut links = vec![];
    let mut aniso = BTreeMap::new();
    let mut matrix = M::zeros();
    let mut shift = V::zeros();
    let mut have = [false; 3];
    let mut in_first = true;
    let mut models = 0;
    let mut notes = vec![];
    for line in text.lines() {
        let tag = field(line, 0, 6);
        let id = field(line, 6, 11);
        match tag {
            "MODEL" => {
                models += 1;
                in_first = models == 1
            }
            "ENDMDL" => in_first = false,
            "TITLE" => {
                if !title.is_empty() {
                    title.push(' ')
                }
                title += field(line, 10, 80)
            }
            "CRYST1" => {
                let mut p = [0.; 6];
                for (i, (x, y)) in [(6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54)]
                    .iter()
                    .enumerate()
                {
                    p[i] = number(field(line, *x, *y))?
                }
                unit = Some(Cell::new(p)?);
                sym = field(line, 55, 66).into();
                z = number(field(line, 66, 70))
                    .ok()
                    .filter(|x| *x > 0.)
                    .unwrap_or(1.)
            }
            "SCALE1" | "SCALE2" | "SCALE3" => {
                let i = (tag.as_bytes()[5] - b'1') as usize;
                for j in 0..3 {
                    matrix[(i, j)] = number(field(line, 10 + 10 * j, 20 + 10 * j))?
                }
                shift[i] = number(field(line, 45, 55)).unwrap_or_default();
                have[i] = true;
            }
            "ATOM" | "HETATM" if in_first => {
                ensure!(
                    !id.is_empty() && serials.insert(id, atoms.len()).is_none(),
                    "PDB 原子序号缺失或重复 {id}"
                );
                let info = Site {
                    id: id.to_string(),
                    name: field(line, 12, 16).into(),
                    alt: field(line, 16, 17).into(),
                    comp: field(line, 17, 20).into(),
                    chain: field(line, 21, 22).into(),
                    seq: field(line, 22, 26).into(),
                    ins: field(line, 26, 27).into(),
                    polymer: tag == "ATOM",
                    ..Default::default()
                };
                let mut el = field(line, 76, 78);
                if el.is_empty() {
                    el = if line
                        .as_bytes()
                        .get(12)
                        .is_some_and(|c| *c == b' ' || c.is_ascii_digit())
                    {
                        field(line, 13, 14)
                    } else {
                        &info.name
                    };
                }
                let mut a = Atom::new(
                    &info.label(),
                    &symbol(el)?,
                    vector(&[
                        field(line, 30, 38),
                        field(line, 38, 46),
                        field(line, 46, 54),
                    ])?,
                );
                if !field(line, 54, 60).is_empty() {
                    a.occ = number(field(line, 54, 60))?
                }
                a.u = if field(line, 60, 66).is_empty() {
                    3. / B
                } else {
                    number(field(line, 60, 66))? / B
                };
                a.charge = charge(field(line, 78, 80))?;
                info.decorate(&mut a);
                atoms.push(a);
            }
            "ANISOU" if in_first => {
                let mut u = [0.; 6];
                for (k, x) in u.iter_mut().enumerate() {
                    *x = field(line, 28 + 7 * k, 35 + 7 * k)
                        .parse::<i32>()
                        .with_context(|| format!("ANISOU {id} 缺少完整的 6 个整数"))?
                        as f64
                        * 1e-4
                }
                ensure!(
                    aniso
                        .insert(id, (field(line, 12, 16), field(line, 16, 17), u))
                        .is_none(),
                    "重复的 ANISOU {id}"
                )
            }
            "CONECT" => {
                for k in (11..line.len().min(31)).step_by(5) {
                    links.push((id, field(line, k, k + 5)))
                }
            }
            _ => (),
        }
    }
    ensure!(!atoms.is_empty(), "PDB 中没有可读原子");
    if models > 1 {
        notes.push(format!("PDB 共 {models} 个模型，已读取第一个模型"))
    }
    if title.is_empty() {
        title = "PDB".into()
    }
    let cell = if let Some(c) = unit {
        c
    } else {
        let mut lo = atoms[0].p;
        let mut hi = lo;
        for a in &atoms {
            lo = lo.inf(&a.p);
            hi = hi.sup(&a.p)
        }
        let d = hi - lo + V::repeat(10.);
        notes.push("PDB 没有晶胞，使用带 10 Å 间隙的 P 1 显示晶胞".into());
        Cell::new([d.x, d.y, d.z, 90., 90., 90.])?
    };
    ensure!(have == [true; 3] || have == [false; 3], "SCALE 矩阵不完整");
    let frame = Frame::new(&cell, have[0].then_some(matrix), shift)?;
    let ops = if sym.is_empty() {
        vec![Op::identity()]
    } else {
        group_ops(group(&sym).with_context(|| format!("未知 PDB 空间群 {sym}"))?)
    };
    for a in &mut atoms {
        a.p = frame.fractional(&cell, a.p)
    }
    for (id, (name, alt, u)) in aniso {
        let idx = *serials
            .get(id)
            .with_context(|| format!("ANISOU {id} 找不到对应的原子"))?;
        let a = &mut atoms[idx];
        let info = a.pdb.as_ref().unwrap();
        ensure!(
            info.name == name && info.alt == alt,
            "ANISOU {id} 的原子名或交替位置与坐标不一致"
        );
        frame.set_cart(&cell, a, u)
    }
    let mut m = Model::new(&title, cell, ops);
    m.atoms = atoms;
    m.notes = notes;
    m.z = z;
    for (s, t) in links {
        if let (Some(&i), Some(&j)) = (serials.get(s), serials.get(t))
            && i != j
        {
            m.bonds.insert(pair(i, j));
        }
    }
    m.imported_bonds = m.bonds.clone();
    m.fix_unit();
    m.validate()?;
    Ok(m)
}

fn sites(m: &Model, pdb: bool) -> Vec<(usize, &Atom, Site)> {
    let mut rows = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| !a.is_q())
        .map(|(i, a)| (i, a, Site::for_export(a)))
        .collect::<Vec<_>>();
    let mut seen = BTreeSet::new();
    if rows.iter().any(|(_, _, s)| {
        s.id.is_empty()
            || !seen.insert(&s.id)
            || (pdb
                && !s
                    .id
                    .parse::<usize>()
                    .is_ok_and(|x| (1..100000).contains(&x)))
    }) {
        for (idx, (_, _, s)) in rows.iter_mut().enumerate() {
            s.id = (idx + 1).to_string()
        }
    }
    rows
}

pub fn write(m: &Model) -> Result<String> {
    let sites = sites(m, true);
    ensure!(sites.len() < 100000, "PDB 原子序号超限，可用 mmCIF");
    let [a, b, c, d, e, f] = m.cell.params;
    let g = match_group(&m.ops).context("PDB 导出需要已知空间群")?;
    let hm = if g.xhm.ends_with(":H") {
        g.hm.replacen('R', "H", 1)
    } else {
        g.hm.clone()
    };
    ensure!(
        hm.len() <= 11 && m.z.round() < 10000.,
        "PDB 晶胞记录宽度超限，可用 mmCIF"
    );
    let mut text = String::new();
    let title = m
        .title
        .chars()
        .filter(|c| c.is_ascii_graphic() || *c == ' ')
        .collect::<String>();
    for (i, part) in title.as_bytes().chunks(70).take(99).enumerate() {
        let n = if i > 0 {
            (i + 1).to_string()
        } else {
            String::new()
        };
        writeln!(text, "TITLE   {n:>2}{}", std::str::from_utf8(part)?)?;
    }
    writeln!(
        text,
        "CRYST1{a:9.3}{b:9.3}{c:9.3}{d:7.2}{e:7.2}{f:7.2} {hm:<11}{:4}",
        m.z.round() as i32
    )?;
    let mut index = BTreeMap::new();
    for (idx, a, s) in &sites {
        let p = m.cell.a * a.p;
        let name = if a.el.len() == 1
            && s.name.len() < 4
            && !s.name.starts_with(|c: char| c.is_ascii_digit())
        {
            format!(" {:<3}", s.name)
        } else {
            format!("{:<4}", s.name)
        };
        let head = format!(
            "{:>5} {name}{:1}{:>3} {:1}{:>4}{:1}",
            s.id, s.alt, s.comp, s.chain, s.seq, s.ins
        );
        ensure!(
            head.len() == 21 && head.bytes().all(|c| c == 32 || c.is_ascii_graphic()),
            "{} 的名称、序号或链标识超出 PDB 列宽，可用 mmCIF",
            a.label
        );
        ensure!(
            a.charge.unsigned_abs() <= 9,
            "{} 电荷超过 PDB 列宽",
            a.label
        );
        let ch = if a.charge == 0 {
            String::new()
        } else {
            format!("{}{}", a.charge.abs(), if a.charge > 0 { '+' } else { '-' })
        };
        let tail = format!("{:>2}{ch:>2}", a.el.to_ascii_uppercase());
        let nums = format!(
            "{:8.3}{:8.3}{:8.3}{:6.2}{:6.2}",
            p.x,
            p.y,
            p.z,
            a.occ,
            a.u_cart(&m.cell).trace() / 3. * B
        );
        ensure!(
            nums.len() == 36,
            "{} 的坐标或 B 因子超出 PDB 列宽，可用 mmCIF",
            a.label
        );
        writeln!(text, "{:<6}{head}   {nums}          {tail}", s.record())?;
        if a.aniso.is_some() {
            let u = six(a.u_cart(&m.cell))
                .map(|v| format!("{:7}", (v * 10000.).round() as i64))
                .join("");
            ensure!(
                u.len() == 42,
                "{} 的 ANISOU 超出 PDB 列宽，可用 mmCIF",
                a.label
            );
            writeln!(text, "ANISOU{head} {u}      {tail}")?;
        }
        index.insert(*idx, &s.id);
    }
    let mut links = BTreeMap::new();
    for &(i, j) in &m.bonds {
        if !m.exclude.contains(&(i, j))
            && let (Some(&a), Some(&b)) = (index.get(&i), index.get(&j))
        {
            links.entry(a).or_insert_with(Vec::new).push(b);
            links.entry(b).or_insert_with(Vec::new).push(a)
        }
    }
    for (i, bonds) in links {
        for row in bonds.chunks(4) {
            write!(text, "CONECT{i:>5}")?;
            for j in row {
                write!(text, "{j:>5}")?
            }
            text.push('\n')
        }
    }
    text += "END\n";
    Ok(text)
}
fn value<'a>(s: &'a str, default: &'a str) -> &'a str {
    if s.is_empty() { default } else { s }
}
pub fn write_cif(m: &Model) -> Result<String> {
    let mut text = String::new();
    let id = m
        .title
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || *c == '_')
        .take(64)
        .collect::<String>();
    let id = value(&id, "structure");
    writeln!(
        text,
        "data_{id}\n_entry.id {id}\n_struct.title {}",
        quote(&m.title)
    )?;
    for (k, x) in [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ]
    .iter()
    .zip(m.cell.params)
    {
        writeln!(text, "_cell.{k} {x:.9}")?
    }
    writeln!(
        text,
        "_cell.Z_PDB {}\n_diffrn_radiation_wavelength.wavelength {:.9}",
        m.z, m.wavelength
    )?;
    if let Some(g) = match_group(&m.ops) {
        writeln!(
            text,
            "_symmetry.space_group_name_H-M {}\n_symmetry.space_group_name_Hall {}\n_symmetry.Int_Tables_number {}",
            quote(&g.hm),
            quote(&g.hall),
            g.no
        )?;
    }
    text += "#\nloop_\n_space_group_symop.id\n_space_group_symop.operation_xyz\n";
    for (i, op) in m.ops.iter().enumerate() {
        writeln!(text, "{} '{}'", i + 1, op.xyz())?
    }
    let sites = sites(m, false);
    if sites.is_empty() {
        return Ok(text);
    }
    text += "#\nloop_\n";
    for k in [
        "group_PDB",
        "id",
        "type_symbol",
        "label_atom_id",
        "label_alt_id",
        "label_comp_id",
        "label_asym_id",
        "label_entity_id",
        "label_seq_id",
        "pdbx_PDB_ins_code",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
        "occupancy",
        "B_iso_or_equiv",
        "pdbx_formal_charge",
        "auth_seq_id",
        "auth_comp_id",
        "auth_asym_id",
        "auth_atom_id",
        "pdbx_PDB_model_num",
    ] {
        writeln!(text, "_atom_site.{k}")?
    }
    for (_, a, s) in &sites {
        let p = m.cell.a * a.p;
        let fields = [
            s.record(),
            &s.id,
            &a.el,
            value(&s.label_atom, &s.name),
            value(&s.alt, "."),
            value(&s.label_comp, &s.comp),
            value(&s.label_asym, &s.chain),
            value(&s.entity, "1"),
            value(&s.label_seq, "."),
            value(&s.ins, "?"),
        ];
        let tail: [&str; 4] = [&s.seq, &s.comp, &s.chain, &s.name];
        let line = |xs: &[&str]| {
            xs.iter()
                .map(|x| quote(value(x, "?")))
                .collect::<Vec<_>>()
                .join(" ")
        };
        let charge = if a.charge == 0 {
            "?".into()
        } else {
            a.charge.to_string()
        };
        writeln!(
            text,
            "{} {:.9} {:.9} {:.9} {:.8} {:.8} {charge} {} 1",
            line(&fields),
            p.x,
            p.y,
            p.z,
            a.occ,
            a.u_cart(&m.cell).trace() / 3. * B,
            line(&tail)
        )?;
    }
    if sites.iter().any(|(_, a, _)| a.aniso.is_some()) {
        text += "#\nloop_\n_atom_site_anisotrop.id\n_atom_site_anisotrop.type_symbol\n";
        for ij in ["1][1", "2][2", "3][3", "1][2", "1][3", "2][3"] {
            writeln!(text, "_atom_site_anisotrop.U[{ij}]")?
        }
        for (_, a, s) in &sites {
            if a.aniso.is_some() {
                writeln!(
                    text,
                    "{} {} {}",
                    quote(&s.id),
                    a.el,
                    six(a.u_cart(&m.cell)).map(|x| format!("{x:.10}")).join(" ")
                )?
            }
        }
    }
    text += "#\n";
    Ok(text)
}

pub fn read_tensors(
    b: &Block,
    m: &mut Model,
    ids: &BTreeMap<String, usize>,
    frame: &Frame,
    multi: bool,
) -> Result<()> {
    let mut found = BTreeSet::new();
    let ids_col = b.col("atom_site_anisotrop_id");
    let mut unseen = 0;
    for (row, id) in ids_col.iter().enumerate() {
        let Some(&idx) = ids.get(id) else {
            unseen += 1;
            continue;
        };
        let model = b.row(&["atom_site_anisotrop_pdbx_pdb_model_num"], row);
        if !model.is_empty() && model != b.val(&["atom_site_pdbx_pdb_model_num"]) {
            continue;
        }
        ensure!(found.insert(idx), "mmCIF 中重复的原子位移张量 {id}");
        let atom = &mut m.atoms[idx];
        let mut t = [0.; 6];
        let mut valid = false;
        for (tag, factor) in [("u", 1.), ("b", 1. / B)] {
            valid = true;
            for (i, (j, k)) in [(1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3)]
                .iter()
                .enumerate()
            {
                let val = b.row(
                    &[
                        &format!("atom_site_anisotrop_{tag}[{j}][{k}]"),
                        &format!("atom_site_anisotrop_{tag}[{k}][{j}]"),
                        &format!("atom_site_anisotrop_{tag}_{j}{k}"),
                    ],
                    row,
                );
                if let Ok(x) = number(val) {
                    t[i] = x * factor
                } else {
                    valid = false;
                    break;
                }
            }
            if valid {
                break;
            }
        }
        if valid {
            frame.set_cart(&m.cell, atom, t)
        } else {
            m.notes.push(format!(
                "{} 缺少完整的各向异性张量，使用各向同性位移",
                atom.key()
            ))
        }
    }
    if unseen > 0 && !multi {
        m.notes
            .push(format!("mmCIF 中 {unseen} 个各向异性张量找不到对应原子"))
    }
    Ok(())
}
