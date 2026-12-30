use super::{select::required, *};
use crate::{geometry::*, io::shelx};
use std::collections::BTreeSet;
fn add(s: &mut State, card: String) {
    if !s.model.cards.iter().any(|c| c.eq_ignore_ascii_case(&card)) {
        s.model.cards.push(card)
    }
}
fn name(s: &State, i: usize) -> String {
    s.model.atoms[i].key()
}
fn pairs(s: &State, sel: &[usize]) -> Result<Vec<[usize; 2]>> {
    let mut out = vec![];
    match sel {
        [a] => {
            for (i, j) in direct_bonds(&s.model) {
                if *a == i {
                    out.push([i, j])
                } else if *a == j {
                    out.push([j, i])
                }
            }
        }
        [a, b, c] => out.extend([[*a, *b], [*b, *c]]),
        v => {
            ensure!(v.len() % 2 == 0, "请按成对顺序选择原子");
            out.extend(v.chunks_exact(2).map(|q| [q[0], q[1]]));
        }
    }
    ensure!(!out.is_empty(), "找不到成键原子");
    Ok(out)
}
/// Preserve repeated atom references and the actual image picked in the viewer.
fn labels(s: &mut State, names: &[&str]) -> Result<Vec<String>> {
    let mut labels = vec![];
    if names.is_empty() && !s.picked.is_empty() {
        for r in &s.picked {
            let mut op = s.model.ops[r.op].clone();
            op.t += v(r.shift);
            labels.push(format!(
                "{}{}",
                s.model.atoms[r.site].key(),
                hgroup::eqiv(&mut s.model, &op)
            ))
        }
    } else if names.iter().any(|n| n.contains('@') || n.contains("_$")) {
        for arg in names {
            if let Some((id, code)) = arg.split_once('@') {
                let i = select::atom_id(&s.model, id)?;
                let op = select::image_op(&s.model, code)?;
                ensure!(
                    s.model.ops.iter().any(|x| op.eq_mod(x)),
                    "{code} 不属于当前空间群"
                );
                labels.push(format!(
                    "{}{}",
                    s.model.atoms[i].key(),
                    hgroup::eqiv(&mut s.model, &op)
                ))
            } else if let Some((id, code)) = arg.split_once("_$") {
                let i = select::atom_id(&s.model, id)?;
                let id = format!("${code}");
                ensure!(
                    s.model.cards.iter().any(
                        |l| shelx::key(l) == "EQIV" && l.split_whitespace().nth(1) == Some(&id)
                    ),
                    "找不到 EQIV {id}"
                );
                labels.push(format!("{}_{id}", s.model.atoms[i].key()))
            } else {
                labels.push(s.model.atoms[select::atom_id(&s.model, arg)?].key())
            }
        }
    } else if !names.is_empty() && names.iter().all(|x| select::atom_id(&s.model, x).is_ok()) {
        for x in names {
            labels.push(s.model.atoms[select::atom_id(&s.model, x)?].key())
        }
    } else {
        labels = s.key_list(&select::ids(s, names)?)
    }
    Ok(labels)
}
fn restraint(s: &mut State, cmd: &str, args: &[&str]) -> Result<()> {
    let key = cmd.to_ascii_uppercase();
    let (args, rotation) = if cmd == "radp" {
        let n = args
            .iter()
            .position(|t| t.starts_with('@'))
            .unwrap_or(args.len());
        let (main, options) = args.split_at(n);
        if let Some(idx) = main.first().and_then(|t| t.strip_prefix("-edit=")) {
            ensure!(
                main.len() == 1 && !options.is_empty(),
                "radp -edit=序号 @参数"
            );
            let i = idx
                .parse::<usize>()?
                .checked_sub(1)
                .context("指令序号从 1 开始")?;
            return crate::native::shared::install(&mut s.model, &options.join(" "), Some(i));
        }
        (main, options)
    } else {
        (args, &[][..])
    };
    for &opt in args
        .iter()
        .filter(|s| s.starts_with('-') && number(s).is_err())
    {
        let k = opt.to_ascii_lowercase();
        ensure!(
            matches!(
                (cmd, k.as_str()),
                ("dfix" | "dang" | "sadi", "-d")
                    | ("exyz", "-lo" | "-eadp")
                    | ("afix", "-n")
                    | (
                        "rigid" | "radp" | "xf.rm.shareadp" | "xf.rm.shareadp1",
                        "-s" | "-scale"
                    )
            ),
            "{key} 未识别选项 {opt}"
        );
    }
    let t = args
        .iter()
        .filter(|x| !x.starts_with('-') || number(x).is_ok())
        .copied()
        .collect::<Vec<_>>();
    let n = t.iter().take_while(|x| number(x).is_ok()).count();
    let suffix = t[n..]
        .iter()
        .rev()
        .take_while(|x| number(x).is_ok())
        .count();
    let mut nums = values(&t[..n])?;
    nums.extend(values(&t[t.len() - suffix..])?);
    let names = &t[n..t.len() - suffix];
    let num = nums
        .iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(" ");
    let opts = |name: &str| args.iter().any(|x| x.eq_ignore_ascii_case(name));
    let first = || nums.first().copied().context("需要数值参数");
    match cmd {
        "angle" | "dihedral" | "torsion" => {
            let n = if cmd == "angle" { 3 } else { 4 };
            let target = first()?;
            let esd = nums.get(1).copied().unwrap_or(1.);
            ensure!(
                esd > 0. && (n == 4 || (0.0..=180.).contains(&target)),
                "角度或标准差超出范围"
            );
            let row = labels(s, names)?;
            ensure!(row.len() == n, "请选择 {n} 个原子");
            add(
                s,
                format!(
                    "{} {target} {esd} {}",
                    if n == 3 { "AANGLE" } else { "ATORSION" },
                    row.join(" ")
                ),
            );
        }
        "volume" | "ueq" | "adp" => {
            let row = labels(s, names)?;
            let target = nums.first().copied().unwrap_or_default();
            let esd = nums
                .get(1)
                .copied()
                .unwrap_or(if cmd == "volume" { 0.001 } else { 0.005 });
            ensure!(
                esd > 0. && target >= 0. && row.len() >= if target > 0. { 1 } else { 2 },
                "请给出目标值或至少两个原子"
            );
            add(
                s,
                format!(
                    "{} {target} {esd} {}",
                    if cmd == "volume" { "AVOL" } else { "AUEQ" },
                    row.join(" ")
                ),
            );
        }
        "tria" => {
            ensure!(nums.len() >= 3, "TRIA 需要两条键长和夹角");
            let v = required(s, names)?;
            ensure!(v.len() == 3, "需要依次选择三个原子");
            let d = (nums[0].powi(2) + nums[1].powi(2)
                - 2. * nums[0] * nums[1] * nums[2].to_radians().cos())
            .sqrt();
            let esd = nums.get(3).copied().unwrap_or(0.02);
            let (a, b, c) = (name(s, v[0]), name(s, v[1]), name(s, v[2]));
            add(s, format!("DFIX {} {esd} {a} {b}", nums[0]));
            add(s, format!("DFIX {} {esd} {b} {c}", nums[1]));
            add(s, format!("DANG {d:.6} {} {a} {c}", 2. * esd));
        }
        "dfix" | "dang" | "sadi" => {
            if cmd != "sadi" {
                ensure!(first()? != 0., "请指定目标长度")
            }
            let row = labels(s, names)?;
            if row.len() >= 2 {
                let mut paired = row;
                if paired.len() == 3 {
                    paired.insert(2, paired[1].clone())
                }
                ensure!(
                    paired.len() % 2 == 0 && paired.chunks(2).all(|p| p[0] != p[1]),
                    "请按成对顺序选择不同的原子"
                );
                ensure!(cmd != "sadi" || paired.len() >= 4, "SADI 需要至少两对原子");
                add(
                    s,
                    format!("{key} {num} {}", paired.join(" ")).replace("  ", " "),
                );
                return Ok(());
            }
            let v = if !names.is_empty()
                && names.iter().all(|x| select::atom_id(&s.model, x).is_ok())
            {
                names
                    .iter()
                    .map(|x| select::atom_id(&s.model, x))
                    .collect::<Result<Vec<_>>>()?
            } else {
                required(s, names)?
            };
            let mut p = pairs(s, &v)?;
            ensure!(p.iter().all(|v| v[0] != v[1]), "距离限制需要两个不同位点");
            if (cmd == "sadi" || opts("-d")) && v.len() == 1 {
                let neighbors = p.iter().map(|a| a[1]).collect::<Vec<_>>();
                let mut shells = Vec::<(f64, Vec<String>)>::new();
                for i in 0..neighbors.len() {
                    for &j in &neighbors[..i] {
                        let k = neighbors[i];
                        let d = (s.model.cell.a * (s.model.atoms[k].p - s.model.atoms[j].p)).norm();
                        if cmd == "sadi" {
                            let pair = [name(s, k), name(s, j)];
                            if let Some((_, q)) =
                                shells.iter_mut().find(|(x, _)| (*x - d).abs() < 0.25)
                            {
                                q.extend(pair)
                            } else {
                                shells.push((d, pair.into()))
                            }
                        } else {
                            p.push([j, k])
                        }
                    }
                }
                for (_, q) in shells {
                    if q.len() >= 4 {
                        add(s, format!("SADI {num} {}", q.join(" ")).replace("  ", " "))
                    }
                }
            }
            if cmd == "sadi" {
                ensure!(p.len() >= 2, "SADI 需要至少两对原子")
            }
            let labels = p
                .iter()
                .flat_map(|a| a.iter().map(|&i| name(s, i)))
                .collect::<Vec<_>>();
            add(
                s,
                format!("{key} {num} {}", labels.join(" ")).replace("  ", " "),
            );
        }
        "sump" => {
            if names.is_empty() && nums.len() >= 4 && nums.len() % 2 == 0 {
                add(s, format!("SUMP {num}"));
                return Ok(());
            }
            let sel = required(s, names)?;
            ensure!(sel.len() >= 2, "SUMP 需要至少两个位点");
            let mut card = format!(
                "SUMP {} {}",
                nums.first().unwrap_or(&1.),
                nums.get(1).unwrap_or(&0.01)
            );
            let m = &mut s.model;
            for &i in &sel {
                let index = if let Some(x) = m.atoms[i].sof.filter(|x| *x >= 20.) {
                    (x / 10.) as usize
                } else {
                    let frac = m.mult(m.atoms[i].p) as f64 / m.ops.len() as f64;
                    let a = &mut m.atoms[i];
                    a.occ = 1. / sel.len() as f64;
                    m.fvar.push(a.occ);
                    a.fixed[3] = true;
                    a.sof = Some(10. * m.fvar.len() as f64 + frac);
                    m.fvar.len()
                };
                card += &format!(" 1 {index}");
            }
            add(s, card)
        }
        "afix" => afix::assign(s, first()? as i32, names, nums.get(1).copied(), opts("-n"))?,
        "rigid" => {
            let ids = required(s, names)?;
            ensure!(
                ids.len() >= 3 && ids.iter().all(|&i| !s.model.atoms[i].is_q()),
                "请选择至少三个真实位点"
            );
            let coordinates = ids
                .iter()
                .map(|&i| s.model.cell.a * s.model.atoms[i].p)
                .collect::<Vec<_>>();
            axes(&coordinates, true)?;
            let flag = if opts("-s") || opts("-scale") {
                "SCALE "
            } else {
                ""
            };
            add(s, format!("RIGID {flag}{}", s.key_list(&ids).join(" ")));
        }
        "radp" | "xf.rm.shareadp" | "xf.rm.shareadp1" => {
            let ids = crate::native::shared::order(&s.model, required(s, names)?)?;
            let angle = nums
                .last()
                .copied()
                .filter(|_| cmd == "radp" || nums.len() > 1)
                .unwrap_or(360. / ids.len() as f64);
            let scale = opts("-s") || opts("-scale");
            ensure!(!scale || ids.len() == 2, "只有两个位点时可以联合精修尺度");
            let keys = s.key_list(&ids).join(" ");
            let status = if scale { " @s" } else { "" };
            let init = if cmd.starts_with("xf.") && ids.len() == 2 {
                " @xyz 0 0 0"
            } else {
                ""
            };
            let extra = rotation.join(" ");
            crate::native::shared::install(
                &mut s.model,
                &format!("RADP {angle} {keys}{status}{init} {extra}"),
                None,
            )?;
        }
        "exyz" | "eadp" => {
            let v = if cmd == "exyz"
                && names
                    .iter()
                    .all(|x| !x.is_empty() && strict_symbol(x).is_ok())
                && !names.is_empty()
                && !s.selection.is_empty()
            {
                let mut v = s.selection.clone();
                ensure!(v.len() == 1, "请选取单个位点后增加元素");
                for el in names {
                    let el = strict_symbol(el)?;
                    let mut a = s.model.atoms[v[0]].clone();
                    a.el = el.clone();
                    a.label = s.model.new_label(&el);
                    a.peak = None;
                    v.push(s.model.atoms.len());
                    s.model.atoms.push(a);
                }
                for (j, &i) in v.iter().enumerate() {
                    s.model.atoms[i].part = j as i32 + 1;
                    s.model.atoms[i].occ = 1. / v.len() as f64;
                    s.model.atoms[i].sof = None;
                }
                if opts("-lo") {
                    super::edit_atoms::link(&mut s.model, &v, 0.5)?
                }
                s.set_selection(v.clone());
                v
            } else {
                required(s, names)?
            };
            ensure!(v.len() >= 2, "至少需要两个位点");
            let labels = s.key_list(&v).join(" ");
            let a = s.model.atoms[v[0]].clone();
            let share = cmd != "exyz" || opts("-eadp");
            if share {
                crate::native::shared::check_partners(
                    &s.model,
                    &v.iter().copied().collect(),
                    None,
                    None,
                )?
            }
            for &j in &v[1..] {
                let b = &mut s.model.atoms[j];
                if cmd == "exyz" {
                    b.p = a.p;
                    b.sigma = None;
                    b.coord_code = [None; 3]
                }
                if share {
                    b.u = a.u;
                    b.aniso = a.aniso;
                    b.u_link = None;
                    b.u_code = [None; 6];
                }
            }
            if cmd == "exyz" {
                add(s, format!("EXYZ {labels}"))
            }
            if share {
                add(s, format!("EADP {labels}"))
            }
        }
        "rrings" => {
            let target = nums.first().copied().unwrap_or(1.39);
            let esd = nums.get(1).copied().unwrap_or(0.01);
            let mut found = 0;
            for r in rings(&s.model, 12) {
                if !select::ring_match(&s.model, &r, names.first().copied().unwrap_or("")) {
                    continue;
                }
                if !s.selection.is_empty() && !r.iter().any(|q| s.selection.contains(q)) {
                    continue;
                }
                let flat = s.key_list(&r).join(" ");
                add(s, format!("FLAT 0.1 {flat}"));
                for span in 1..=2 {
                    let mut pairs = vec![];
                    for (a, b) in r.iter().zip(r.iter().cycle().skip(span)) {
                        pairs.extend([name(s, *a), name(s, *b)]);
                    }
                    let kind = if span == 1 && target > 0. {
                        format!("DFIX {target} {esd}")
                    } else {
                        format!("SADI {}", esd * span as f64)
                    };
                    add(s, format!("{kind} {}", pairs.join(" ")))
                }
                found += 1;
            }
            ensure!(found > 0, "选区中没有匹配的环")
        }
        "same" | "samegroup" => {
            let n = first().unwrap_or(2.) as usize;
            let mut v = required(s, names)?;
            if v.len() == 2 && n == 2 {
                let f = crate::matching::pair(
                    &s.model,
                    &v,
                    crate::matching::Options {
                        skip_h: true,
                        ..Default::default()
                    },
                )?;
                v = f.target;
                v.extend(f.source)
            }
            if cmd == "samegroup" {
                ensure!(
                    n >= 2 && v.len() % n == 0 && v.len() / n >= 3,
                    "SAMEGROUP 需要可等分的选区，每组至少三个原子"
                );
                add(s, format!("SAMEGROUP {n} {}", s.key_list(&v).join(" ")));
                return Ok(());
            }
            v.retain(|&i| !s.model.atoms[i].is_h() && !s.model.atoms[i].is_q());
            ensure!(
                n >= 2 && n <= v.len() && v.len() % n == 0 && v.len() / n >= 2,
                "SAME 需要可等分的有序选区"
            );
            let size = v.len() / n;
            for group in v[size..].chunks(size) {
                let card = format!("SAME {}", s.key_list(group).join(" "));
                crate::io::same::append(&mut s.model, &card, &v[..size])?;
            }
        }
        "rtab" => {
            let (code, sites) = t.split_first().context("RTAB 需要表项名称和二至四个位点")?;
            ensure!(
                !code.is_empty()
                    && code.len() <= 4
                    && code.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_'),
                "RTAB 表项名为 1 至 4 个字符"
            );
            let row = labels(s, sites)?;
            ensure!(
                (2..=4).contains(&row.len()),
                "RTAB 表项需要 2、3 或 4 个位点"
            );
            add(s, format!("RTAB {code} {}", row.join(" ")))
        }
        "flat" | "chiv" | "isor" | "simu" | "delu" | "rigu" | "mpla" | "conf" | "hfix" | "bond"
        | "htab" => {
            let sel = labels(s, names)?;
            if cmd == "flat" {
                ensure!(sel.len() >= 4, "FLAT 需要至少四个原子")
            }
            if cmd == "hfix" {
                first()?;
                ensure!(!sel.is_empty(), "请选中需要 HFIX 的位点")
            }
            let num = if cmd == "simu" && nums.first().is_some_and(|&x| x > 0.25) {
                format!(
                    "{} {} {}",
                    nums.get(1).unwrap_or(&0.04),
                    nums.get(2).unwrap_or(&0.08),
                    nums[0]
                )
            } else {
                num
            };
            let card = format!("{key} {num} {}", sel.join(" "))
                .trim()
                .replace("  ", " ");
            add(s, card)
        }
        _ => bail!("未识别的约束类型 {key}"),
    }
    Ok(())
}
pub fn run(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    let k = t.first().copied().unwrap_or("");
    match cmd {
        "radp" if k == "-preview" => {
            let mut trial = s.clone();
            restraint(&mut trial, cmd, &t[1..])?;
            let n = trial.model.cards.len();
            let entries = crate::native::shared::describe(&trial.model)?
                .into_iter()
                .filter(|x| x["card"] == n)
                .collect::<Vec<_>>();
            return Ok(Answer::data("旋转共享预览", json!(entries)));
        }
        "addins" => {
            ensure!(
                !t.is_empty() && t.iter().all(|x| !x.contains(['\n', '\r', '\0'])),
                "指令为空"
            );
            let head = shelx::key(k);
            ensure!(
                shelx::CARDS.split_whitespace().any(|x| x == head)
                    && !matches!(
                        head.as_str(),
                        "CELL"
                            | "ZERR"
                            | "SYMM"
                            | "LATT"
                            | "SFAC"
                            | "UNIT"
                            | "TITL"
                            | "FVAR"
                            | "HKLF"
                            | "AFIX"
                            | "END"
                            | "PART"
                            | "RESI"
                    ),
                "请用结构编辑器编辑 {k}"
            );
            let line = t.join(" ");
            shelx::validate_external(&line)?;
            if crate::io::scoped::scoped(k) {
                return scoped(s, k, &t[1..]);
            }
            if matches!(head.as_str(), "FREE" | "BIND" | "CONN") {
                return connection(s, k, &t[1..]);
            }
            if head == "SAME" {
                crate::io::same::append(&mut s.model, &line, &[])?
            } else {
                add(s, line)
            }
        }
        "delins" => {
            ensure!(!k.is_empty(), "请给出指令或行号");
            let topology = |m: &Model| {
                m.cards
                    .iter()
                    .filter(|l| matches!(shelx::key(l).as_str(), "BIND" | "FREE" | "CONN"))
                    .count()
            };
            let before = topology(&s.model);
            if let Ok(j) = k.trim_start_matches('#').parse::<usize>() {
                ensure!(j > 0 && j <= s.model.cards.len(), "指令序号无效");
                if shelx::key(&s.model.cards[j - 1]) == "SAME" {
                    let k = s.model.cards[..j - 1]
                        .iter()
                        .filter(|c| shelx::key(c) == "SAME")
                        .count();
                    if k < s.model.same_refs.len() {
                        s.model.same_refs.remove(k);
                    }
                }
                s.model.cards.remove(j - 1);
            } else {
                let all = t
                    .iter()
                    .map(|x| x.to_ascii_uppercase())
                    .collect::<BTreeSet<_>>();
                s.model.cards.retain(|l| !all.contains(&shelx::key(l)));
                if all.contains("SAME") {
                    s.model.same_refs.clear()
                }
                if all.contains("OMIT") {
                    s.model.omit.clear()
                }
            }
            if topology(&s.model) != before || !s.model.image_bonds.is_empty() {
                crate::io::scoped::rebuild_topology(&mut s.model)
            }
        }
        "lstins" | "instructions" => {
            return Ok(Answer::data(
                "精修指令",
                s.model
                    .cards
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| k.is_empty() || shelx::key(v) == k.to_ascii_uppercase())
                    .map(|(i, v)| json!({"n":i+1,"instruction":v}))
                    .collect::<Vec<_>>(),
            ));
        }
        "constrain" | "restrain" => {
            ensure!(!t.is_empty(), "请指定限制类型");
            let kind = k.to_ascii_lowercase();
            let mut args = &t[1..];
            let what = match (cmd, kind.as_str()) {
                ("constrain", "same" | "samegroup") => {
                    if args
                        .first()
                        .is_some_and(|q| q.eq_ignore_ascii_case("group"))
                    {
                        args = &args[1..]
                    }
                    "samegroup"
                }
                ("constrain", "u" | "adp") => "eadp",
                ("constrain", "xyz" | "site") => "exyz",
                ("restrain", "bond") => "dfix",
                ("restrain", "adp")
                    if args
                        .first()
                        .is_some_and(|v| v.eq_ignore_ascii_case("volume")) =>
                {
                    args = &args[1..];
                    "volume"
                }
                ("restrain", "adp")
                    if args.first().is_some_and(|v| v.eq_ignore_ascii_case("ueq")) =>
                {
                    args = &args[1..];
                    "ueq"
                }
                _ => kind.as_str(),
            };
            restraint(s, what, args)?
        }
        "shel" | "ls" | "l.s." | "temp" | "size" | "twin" | "basf" | "list" | "acta" | "plan"
        | "merge" | "merg" | "exti" | "bump" | "swat" | "abin" | "fmap" | "damp" | "more"
        | "spec" | "neut" | "hklf" => {
            let kw = match cmd {
                "ls" => "L.S.".into(),
                "merge" => "MERG".into(),
                _ => cmd.to_ascii_uppercase(),
            };
            values(t)?;
            let line = format!("{kw} {}", t.join(" ")).trim().to_owned();
            if kw == "MERG" {
                ensure!(
                    t.len() == 1 && matches!(k, "0" | "1" | "2" | "3" | "4"),
                    "MERG 的值应为 0 至 4 的整数"
                )
            }
            if cmd == "swat" {
                ensure!(
                    t.len() <= 2 && t.get(1).is_none_or(|x| number(x).is_ok_and(|u| u >= 0.)),
                    "SWAT [g [U]]，U ≥ 0"
                )
            }
            if cmd == "hklf" {
                ensure!(matches!(k, "3" | "4" | "5"), "HKLF 类型应为 3、4 或 5");
                s.model.hklf = line
            } else {
                s.model
                    .cards
                    .retain(|l| shelx::key(l) != kw && !(kw == "L.S." && shelx::key(l) == "CGLS"));
                add(s, line)
            }
        }
        _ => restraint(s, cmd, t)?,
    }
    Ok(Answer::mutation(format!(
        "{} 已更新",
        cmd.to_ascii_uppercase()
    )))
}

pub fn connection(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    let kind = cmd.to_ascii_uppercase();
    let mut words = vec![];
    if kind == "CONN" {
        words = t.iter().map(|a| a.to_string()).collect()
    } else if t.is_empty() && s.picked.len() == 2 {
        let op = |i: usize| {
            let r = &s.picked[i];
            let mut o = s.model.ops[r.op].clone();
            o.t += v(r.shift);
            o
        };
        let target = crate::io::scoped::relative(&op(0), &op(1));
        let suffix = hgroup::eqiv(&mut s.model, &target);
        words.push(s.model.atoms[s.picked[0].site].key());
        words.push(format!("{}{suffix}", s.model.atoms[s.picked[1].site].key()));
    } else if t.is_empty() {
        ensure!(s.selection.len() == 2, "请成对指定连接位点");
        words = s.key_list(&s.selection);
    } else if t.iter().any(|x| x.contains('@') || x.contains("_$")) {
        ensure!(t.len() % 2 == 0, "请成对指定连接位点");
        for pair in t.chunks_exact(2) {
            let (a, pa) = crate::io::scoped::site_op(&s.model, pair[0])?;
            let (b, pb) = crate::io::scoped::site_op(&s.model, pair[1])?;
            let suffix = hgroup::eqiv(&mut s.model, &crate::io::scoped::relative(&pa, &pb));
            words.push(s.model.atoms[a].key());
            words.push(format!("{}{suffix}", s.model.atoms[b].key()));
        }
    } else {
        words = t.iter().map(|x| x.to_string()).collect()
    }
    let line = format!("{kind} {}", words.join(" "));
    crate::io::scoped::topology(&mut s.model, &line)?;
    if words.len() == 2 && kind != "CONN" {
        s.model.cards.retain(|row| {
            if !matches!(shelx::key(row).as_str(), "BIND" | "FREE")
                || crate::io::scoped::scoped(row)
            {
                return true;
            }
            let w = row.split_whitespace().skip(1).collect::<Vec<_>>();
            w.len() != 2
                || !((w[0].eq_ignore_ascii_case(&words[0]) && w[1].eq_ignore_ascii_case(&words[1]))
                    || (w[0].eq_ignore_ascii_case(&words[1])
                        && w[1].eq_ignore_ascii_case(&words[0])))
        });
    }
    add(s, line);
    Ok(Answer::mutation(format!("{kind} 已更新连接")))
}
pub fn scoped(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    let line = format!("{} {}", cmd.to_ascii_uppercase(), t.join(" "))
        .trim()
        .to_string();
    let rows = crate::io::scoped::expand(&s.model, &line)?;
    let k = shelx::key(&line);
    for row in &rows {
        let tokens = row.split_whitespace().skip(1).collect::<Vec<_>>();
        if matches!(k.as_str(), "FREE" | "BIND" | "CONN") {
            crate::io::scoped::topology(&mut s.model, row)?;
        } else if matches!(
            k.as_str(),
            "DFIX"
                | "DANG"
                | "FLAT"
                | "CHIV"
                | "RIGU"
                | "SIMU"
                | "ISOR"
                | "DELU"
                | "EADP"
                | "EXYZ"
                | "SADI"
                | "HFIX"
                | "RTAB"
        ) {
            let n = s.model.cards.len();
            restraint(s, &k.to_ascii_lowercase(), &tokens)?;
            s.model.cards.truncate(n);
        }
    }
    if k == "SAME" {
        crate::io::same::append(&mut s.model, &line, &[])?
    } else {
        add(s, line)
    }
    let mut a = Answer::mutation(format!(
        "{} 已应用于 {} 个残基",
        cmd.to_ascii_uppercase(),
        rows.len()
    ));
    a.payload = json!({"expanded":rows});
    Ok(a)
}
pub fn raw(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    let name = cmd.to_ascii_uppercase();
    let line = format!("{name} {}", t.join(" ")).trim().to_string();
    shelx::validate_external(&line)?;
    match cmd {
        "eqiv" => {
            ensure!(
                t.len() >= 2 && t[0].starts_with('$') && t[0][1..].parse::<u32>().is_ok(),
                "EQIV $1 -x,y,-z"
            );
            let op = Op::parse(&t[1..].join(""))?;
            ensure!(
                s.model.ops.iter().any(|o| o.eq_mod(&op)),
                "操作不属于当前空间群"
            );
            s.model
                .cards
                .retain(|q| shelx::key(q) != "EQIV" || q.split_whitespace().nth(1) != Some(t[0]));
        }
        "disp" => {
            ensure!((2..=4).contains(&t.len()), "DISP 元素 f′ [f″ [mu]]");
            strict_symbol(t[0])?;
            values(&t[1..])?;
            s.model.cards.retain(|q| {
                shelx::key(q) != "DISP"
                    || !q
                        .split_whitespace()
                        .nth(1)
                        .is_some_and(|v| v.eq_ignore_ascii_case(t[0]))
            });
        }
        "cgls" | "defs" | "time" | "stir" | "xnpd" | "grid" => {
            values(t)?;
            s.model
                .cards
                .retain(|l| shelx::key(l) != name && !(cmd == "cgls" && shelx::key(l) == "L.S."));
        }
        _ => (),
    }
    add(s, line);
    if cmd == "eqiv" {
        crate::io::scoped::rebuild_topology(&mut s.model)
    }
    Ok(Answer::mutation(format!("{name} 已添加")))
}
