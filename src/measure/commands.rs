use super::*;

fn object(s: &State, token: &str) -> Result<Object> {
    if let Some((kind, args)) = token.split_once('(') {
        let (args, suffix) = args.rsplit_once(')').context("测量对象缺少右括号")?;
        let labels = args.split(',').map(str::trim).collect::<Vec<_>>();
        let mut o = Object::new(
            &s.model,
            &kind.to_ascii_lowercase(),
            &select::points(s, &labels)?,
        )?;
        if !suffix.is_empty() {
            o.property = match suffix {
                ".c" => "c",
                ".n" => "n",
                _ => bail!("属性可用 .c 或 .n"),
            }
            .into()
        }
        return Ok(o);
    }
    if let Some((kind, index)) = token.split_once('.')
        && matches!(kind, "line" | "plane" | "normal" | "centroid" | "cg")
    {
        let k = match kind {
            "normal" => "plane",
            "cg" => "centroid",
            _ => kind,
        };
        let (idx, prop) = index.split_once('.').unwrap_or((index, ""));
        let i = idx
            .parse::<usize>()?
            .checked_sub(1)
            .context("当前视图的几何对象从 1 开始编号")?;
        let obj = s
            .view
            .tools
            .iter()
            .filter(|v| v["type"] == k)
            .nth(i)
            .with_context(|| format!("视图中没有 {token}"))?;
        let pts: Vec<Point> =
            serde_json::from_value(obj["sites"].clone()).context("请重新拟合对象")?;
        ensure!(
            pts.iter().all(|p| p.0 < s.model.atoms.len()),
            "请重新选择测量位点"
        );
        let mut part = Object::new(&s.model, kind, &pts)?;
        if !prop.is_empty() {
            part.property = prop.into()
        }
        if let Ok(n) = serde_json::from_value(obj["normal"].clone()) {
            part.normal = Some(n)
        }
        return Ok(part);
    }
    let pts = select::points(s, &[token])?;
    ensure!(pts.len() == 1, "每个参数对应一个位点或一个几何对象");
    Object::new(&s.model, "site", &pts)
}
fn sites(m: &Model, points: &[Point]) -> Result<Vec<Object>> {
    ensure!((2..=4).contains(&points.len()), "请依次选择 2–4 个位点");
    ensure!(
        points.iter().all(|x| x.0 < m.atoms.len()),
        "已修改模型，请重新测量"
    );
    points
        .iter()
        .map(|p| Object::new(m, "site", &[*p]))
        .collect()
}
fn proposal(s: &State, name: &str, what: &[&str], last: bool) -> Result<Variable> {
    let m = &s.model;
    let key = what.first().copied().unwrap_or("").to_ascii_lowercase();
    let kind = match key.as_str() {
        "distance" | "dist" => "distance",
        "angle" | "torsion" | "dihedral" => "angle",
        "height" => "height",
        "shift" => "shift",
        _ => "",
    };
    let args = &what[(!kind.is_empty()) as usize..];
    let objects = if last {
        let v = s
            .view
            .lines
            .iter()
            .rev()
            .find(|q| q["sources"].is_array())
            .context("请先测量距离、角度或扭转角")?;
        let p = serde_json::from_value::<Vec<Point>>(v["sources"].clone())?;
        // A stale saved view must not bind a measurement to a different atom.
        ensure!(
            p.iter().all(|(i, _, _)| *i < m.atoms.len())
                && v["source_labels"]
                    == json!(p.iter().map(|p| m.atoms[p.0].key()).collect::<Vec<_>>()),
            "测量对象已改变，请重新选取"
        );
        sites(m, &p)?
    } else if args.is_empty() {
        sites(m, &select::points(s, &[])?)?
    } else {
        args.iter()
            .map(|q| object(s, q))
            .collect::<Result<Vec<_>>>()?
    };
    if matches!(key.as_str(), "torsion" | "dihedral") {
        ensure!(objects.len() == 4, "扭转角需要四个测量对象")
    }
    let kind = if kind.is_empty() {
        if objects.len() == 2 {
            "distance"
        } else {
            "angle"
        }
    } else {
        kind
    };
    let name = if name.is_empty() || name == "-" {
        let prefix = match (kind, objects.len()) {
            ("angle", 4) => "T",
            ("angle", _) => "A",
            ("shift", _) => "S",
            ("height", _) => "H",
            _ => "D",
        };
        (1..)
            .map(|i| format!("{prefix}{i}"))
            .find(|name| {
                !m.measurements
                    .iter()
                    .any(|q| q.name.eq_ignore_ascii_case(name))
            })
            .unwrap()
    } else {
        name.to_string()
    };
    let v = Variable {
        name,
        kind: kind.into(),
        objects,
        publish: true,
    };
    v.validate()?;
    v.evaluate(m, &GeometrySu::new(m))?;
    Ok(v)
}

fn show(s: &mut State, items: &[Value]) -> Result<Answer> {
    let add = items.iter().filter(|v| v["points"].is_array()).count();
    ensure!(add > 0, "没有可绘制的记录");
    let labels = items.iter().map(|v| &v["name"]).collect::<Vec<_>>();
    s.view
        .lines
        .retain(|p| !labels.contains(&&p["measurement_id"]));
    ensure!(s.view.lines.len() + add <= 5000, "标注过多，请先清除标注");
    for v in items {
        if let (Some(name), Some(label), Some(unit)) = (
            v["name"].as_str(),
            v["formatted"].as_str(),
            v["unit"].as_str(),
        ) {
            s.view.lines.push(json!({"type":"measurement","measurement_id":name,"references":v["references"],"label":format!("{name}  {label} {unit}"),"points":v["points"],"value":v["value"],"unit":unit,"su":v["su"]}))
        }
    }
    Ok(Answer::say(format!("已标注 {add} 项几何量")))
}
pub fn run(s: &mut State, args: &[&str]) -> Result<Answer> {
    let op = args.first().copied().unwrap_or("").to_ascii_lowercase();
    let name = args.get(1).copied().unwrap_or("");
    let index = |s: &State| {
        s.model
            .measurements
            .iter()
            .position(|q| q.name.eq_ignore_ascii_case(name))
            .with_context(|| format!("未找到测量记录 {name}"))
    };
    let mut edited = false;
    match op.as_str() {
        "add" | "set" | "save" => {
            let last = op == "save";
            ensure!(!last || args.len() <= 2, "calcvars save [名称]");
            let mut v = proposal(s, name, args.get(2..).unwrap_or(&[]), last)?;
            if let Ok(i) = index(s) {
                ensure!(op == "set", "{} 已存在，修改可用 calcvars set", v.name);
                v.publish = s.model.measurements[i].publish;
                s.view
                    .lines
                    .retain(|x| x["measurement_id"] != s.model.measurements[i].name);
                s.model.measurements[i] = v
            } else {
                ensure!(op != "set", "未找到测量记录 {name}，新建可用 calcvars add");
                s.model.measurements.push(v)
            }
            edited = true
        }
        "remove" | "delete" => {
            ensure!(args.len() == 2, "calcvars remove 名称");
            let i = index(s)?;
            let v = s.model.measurements.remove(i);
            s.view.lines.retain(|x| x["measurement_id"] != v.name);
            edited = true
        }
        "rename" => {
            let i = index(s)?;
            ensure!(
                args.len() == 3 && valid_name(args[2]),
                "calcvars rename 原名 新名"
            );
            let v = &mut s.model.measurements[i];
            for x in &mut s.view.lines {
                if x["measurement_id"] == v.name {
                    x["measurement_id"] = json!(args[2]);
                    if let Some(text) = x["label"].as_str() {
                        x["label"] = json!(text.replacen(&v.name, args[2], 1))
                    }
                }
            }
            v.name = args[2].to_owned();
            edited = true
        }
        "publish" => {
            let i = index(s)?;
            ensure!(args.len() == 3, "calcvars publish 名称 on 或 off");
            let on = match args.get(2).copied() {
                Some("yes" | "on" | "1") => true,
                Some("no" | "off" | "0") => false,
                _ => bail!("calcvars publish 名称 on 或 off"),
            };
            s.model.measurements[i].publish = on;
            edited = true
        }
        "show" => {
            ensure!(args.len() <= 2, "calcvars show [名称|all]");
            let rows = values(&s.model);
            return if name.is_empty() || name.eq_ignore_ascii_case("all") {
                show(s, &rows)
            } else {
                let i = index(s)?;
                show(s, &rows[i..i + 1])
            };
        }
        "" | "-cif" | "list" => ensure!(args.len() <= 1, "calcvars [-cif]"),
        _ => bail!("calcvars [add|save|set|publish|rename|remove|show|-cif]"),
    }
    let rows = values(&s.model);
    let mut result = json!({"kind":"measurements","rows":rows});
    if op == "-cif" {
        result["cif"] = json!(write_cif(&s.model, &rows))
    }
    let a = Answer::data(format!("几何测量 · {} 项", rows.len()), result);
    Ok(if edited { a.remember() } else { a })
}
