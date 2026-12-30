//! Olex geometric CIF loops with an additional loop preserving custom
//! variable names, the fourth torsion object, properties and normal signs.
use super::*;
use crate::io::cif::{Block, quote};

pub(crate) fn write_cif(m: &Model, rows: &[Value]) -> String {
    let mut groups = BTreeMap::<Vec<(String, String)>, usize>::new();
    let mut objects = BTreeMap::<(usize, String), usize>::new();
    let mut sites = String::new();
    let mut defs = String::new();
    let mut keys = String::new();
    let mut loops = BTreeMap::<&str, Vec<String>>::new();
    for (v, row) in m.measurements.iter().zip(rows) {
        let Some(value) = row["formatted"].as_str() else {
            continue;
        };
        let kind = match v.kind.as_str() {
            "height" => "distance",
            k => k,
        };
        let table = loops.entry(kind).or_default();
        let mut ids = Vec::new();
        for (j, o) in v.objects.iter().enumerate() {
            let atoms = o
                .sites
                .iter()
                .map(|s| (s.label.clone(), s.code(m)))
                .collect::<Vec<_>>();
            let next = groups.len();
            let id = *groups.entry(atoms.clone()).or_insert_with(|| {
                for (label, sym) in atoms {
                    writeln!(sites, "{next} {} {}", quote(&label), quote(&sym)).unwrap()
                }
                next
            });
            let next = objects.len();
            let oid = *objects.entry((id, o.kind.clone())).or_insert_with(|| {
                writeln!(defs, "{next} {id} {}", o.kind).unwrap();
                next
            });
            let normal = o
                .normal
                .map(|v| format!("{:.12} {:.12} {:.12}", v.x, v.y, v.z))
                .unwrap_or(". . .".into());
            let prop = if o.property.is_empty() {
                "."
            } else {
                &o.property
            };
            writeln!(
                keys,
                "{} {} {} {} {} {} {prop} {normal}",
                quote(&v.name),
                kind,
                table.len() + 1,
                v.kind,
                j + 1,
                oid
            )
            .unwrap();
            ids.push(oid.to_string())
        }
        let label = if v.objects.len() == 4 {
            "dihedral angle"
        } else {
            &v.kind
        };
        let detail = format!(
            "{label}:{}",
            v.objects
                .iter()
                .map(Object::desc)
                .collect::<Vec<_>>()
                .join(", ")
        );
        let third = if kind == "angle" {
            format!(" {}", ids.get(2).map(String::as_str).unwrap_or("."))
        } else {
            String::new()
        };
        table.push(format!(
            "{} {}{third} {value} {} {}\n",
            ids[0],
            ids[1],
            quote(&detail),
            if v.publish { "yes" } else { "no" }
        ))
    }
    if sites.is_empty() {
        return String::new();
    }
    let mut out = format!(
        "\nloop_\n_geom_measure_group_id\n_geom_measure_site_label\n_geom_measure_site_symmetry\n{sites}\nloop_\n_geom_object_id\n_geom_object_measure_group_id\n_geom_object_type\n{defs}"
    );
    for kind in ["distance", "shift", "angle"] {
        if let Some(list) = loops.get(kind) {
            let h = format!("_geom_measure_{kind}");
            write!(out, "\nloop_\n{h}_object_1\n{h}_object_2\n").unwrap();
            if kind == "angle" {
                out += &format!("{h}_object_3\n")
            }
            let tail = if kind == "shift" { "_distance" } else { "" };
            out += &format!("{h}{tail}\n{h}_details\n{h}_publ_flag\n");
            for l in list {
                out += l
            }
        }
    }
    out += "\nloop_\n";
    for k in [
        "name", "table", "row", "kind", "position", "object", "property", "normal_x", "normal_y",
        "normal_z",
    ] {
        writeln!(out, "_ariadne_measure_{k}").unwrap()
    }
    out + &keys
}
fn parse(m: &Model, b: &Block) -> Result<Vec<Variable>> {
    let mut groups = BTreeMap::<String, Vec<Site>>::new();
    let mut objects = BTreeMap::<String, Object>::new();
    let mut result = vec![];
    ensure!(
        b.col("geom_measure_group_id").len() <= 100_000,
        "CIF 测量位点过多"
    );
    for (i, k) in b.col("geom_measure_group_id").iter().enumerate() {
        let raw = b.row(&["geom_measure_site_label"], i);
        let label = m.atoms[select::atom_id(m, raw)?].key();
        let sym = b.row(&["geom_measure_site_symmetry"], i);
        let image = if sym.is_empty() {
            Op::identity()
        } else if let Some((op, shift)) = sym.split_once('_') {
            let ids = b.col("space_group_symop_id");
            let index = ids.iter().position(|s| s == op);
            if let Some(j) = index {
                let s = b.row(
                    &[
                        "space_group_symop_operation_xyz",
                        "symmetry_equiv_pos_as_xyz",
                    ],
                    j,
                );
                let mut image = Op::parse(s)?;
                ensure!(
                    shift.len() == 3 && shift.bytes().all(|x| x.is_ascii_digit()),
                    "对称码格式错误"
                );
                for (k, n) in shift.bytes().enumerate() {
                    image.t[k] += n as f64 - 53.
                }
                image
            } else {
                select::image_op(m, sym)?
            }
        } else {
            select::image_op(m, sym)?
        };
        groups
            .entry(k.clone())
            .or_default()
            .push(Site { label, image })
    }
    let mut count = 0;
    for (i, id) in b.col("geom_object_id").iter().enumerate() {
        let k = b.row(&["geom_object_measure_group_id"], i);
        let sites = groups.get(k).context("CIF 中缺少几何位点组")?;
        count += sites.len();
        ensure!(count <= 100_000 && sites.len() <= 512, "测量对象过大");
        let kind = b.row(&["geom_object_type"], i).to_ascii_lowercase();
        objects.insert(
            id.clone(),
            Object {
                kind,
                sites: sites.clone(),
                property: String::new(),
                normal: None,
            },
        );
    }
    let mut metadata = BTreeMap::<(String, usize), Vec<usize>>::new();
    for (j, t) in b.col("ariadne_measure_table").iter().enumerate() {
        let row = b.row(&["ariadne_measure_row"], j).parse::<usize>()?;
        metadata.entry((t.clone(), row)).or_default().push(j);
    }
    let mut total = 0;
    let mut part = |id: &str| -> Result<Object> {
        let obj = objects.get(id).context("CIF 测量对象编号无效")?;
        total += obj.sites.len();
        ensure!(total <= 100000, "测量记录过多");
        Ok(obj.clone())
    };
    for kind in ["distance", "shift", "angle"] {
        let prefix = format!("geom_measure_{kind}");
        for i in 0..b.col(&format!("{prefix}_object_1")).len() {
            ensure!(result.len() < 5000, "测量记录过多");
            let publish = b
                .row(&[&format!("{prefix}_publ_flag")], i)
                .to_ascii_lowercase();
            let mut v = Variable {
                name: format!("{}{}", kind[..1].to_ascii_uppercase(), i + 1),
                kind: kind.into(),
                objects: vec![],
                publish: matches!(publish.as_str(), "yes" | "y" | "1"),
            };
            if let Some(rows) = metadata.get(&(kind.to_owned(), i + 1)) {
                let mut ordered = rows.clone();
                ordered.sort_by_key(|&j| {
                    b.row(&["ariadne_measure_position"], j)
                        .parse::<usize>()
                        .unwrap_or_default()
                });
                for j in ordered {
                    v.name = b.row(&["ariadne_measure_name"], j).into();
                    v.kind = b.row(&["ariadne_measure_kind"], j).into();
                    let mut o = part(b.row(&["ariadne_measure_object"], j))?;
                    o.property = b.row(&["ariadne_measure_property"], j).into();
                    if !b.row(&["ariadne_measure_normal_x"], j).is_empty() {
                        o.normal = Some(vector(
                            &[
                                "ariadne_measure_normal_x",
                                "ariadne_measure_normal_y",
                                "ariadne_measure_normal_z",
                            ]
                            .map(|x| b.row(&[x], j)),
                        )?);
                    }
                    v.objects.push(o)
                }
            } else {
                let desc = b.row(&[&format!("{prefix}_details")], i);
                let (label, details) = desc.split_once(':').unwrap_or(("", ""));
                ensure!(
                    label != "dihedral angle"
                        || !b.row(&[&format!("{prefix}_object_4")], i).is_empty(),
                    "缺少二面角的第四个对象"
                );
                for j in 0..4 {
                    let key = b.row(&[&format!("{prefix}_object_{}", j + 1)], i);
                    if key.is_empty() {
                        break;
                    }
                    let mut o = part(key)?;
                    o.property = match details.split(',').nth(j).unwrap_or("").trim() {
                        "plane centroid" | "line center" => "c",
                        "plane normal" => "n",
                        _ => "",
                    }
                    .into();
                    v.objects.push(o)
                }
            }
            result.push(v);
        }
    }
    validate(&result)?;
    Ok(result)
}
pub(crate) fn load_cif(m: &mut Model, b: &Block) {
    if b.col("geom_object_id").is_empty() {
        return;
    }
    match parse(m, b) {
        Ok(vars) => m.measurements = vars,
        Err(e) => m.notes.push(format!("CIF 几何记录读取失败，{e}")),
    }
}
