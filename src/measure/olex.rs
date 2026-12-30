//! Olex2 extras use a nested tag format with a trailing '>' per container.
//! Unknown blocks and unrecognized measurements stay in their original REMs.
use super::*;
use regex::Regex;
use std::sync::LazyLock;

fn body(line: &str) -> Option<&str> {
    let line = line.trim();
    line.get(..3)?
        .eq_ignore_ascii_case("rem")
        .then(|| line[3..].trim())
}
fn parse(m: &Model, raw: &str) -> Result<Vec<Variable>> {
    static RECORD: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"<(centroid|site|plane|line|var)\s+([^<>]*)>").unwrap());
    static ATTRIBUTE: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r#"([a-z_]+)\s*=\s*"([^"]*)""#).unwrap());
    let fields = |row: &str| {
        ATTRIBUTE
            .captures_iter(row)
            .map(|c| (c[1].to_string(), c[2].to_string()))
            .collect::<BTreeMap<_, _>>()
    };
    let header = fields(raw.split("<objects").next().context("缺少对象定义")?);
    let images = header
        .get("equivs")
        .context("缺少等价操作")?
        .split(';')
        .filter(|x| !x.trim().is_empty())
        .map(Op::parse)
        .collect::<Result<Vec<_>>>()?;
    let mut objects = BTreeMap::new();
    let mut result = vec![];
    let mut total = 0;
    for row in RECORD.captures_iter(raw) {
        let kind = &row[1];
        let f = fields(&row[2]);
        let get = |k: &str| {
            f.get(k)
                .map(String::as_str)
                .with_context(|| format!("记录中缺少 {k}"))
        };
        let name = get("name")?.to_string();
        if kind == "var" {
            let mut parts = get("value")?.split_whitespace();
            let kind = parts.next().context("空白测量")?.to_owned();
            let publish = get("publish").map_or(kind == "angle", |s| s == "yes");
            let mut list = vec![];
            for token in parts {
                let (key, prop) = if let Some((a, b)) = token.rsplit_once('.')
                    && matches!(b, "n" | "c")
                    && a.contains('.')
                {
                    (a, b)
                } else {
                    (token, "")
                };
                let part: &Object = objects
                    .get(key)
                    .with_context(|| format!("未定义对象 {key}"))?;
                total += part.sites.len();
                ensure!(total <= 100000, "测量记录过多");
                let mut o = part.clone();
                o.property = prop.into();
                list.push(o)
            }
            result.push(Variable {
                name,
                kind,
                objects: list,
                publish,
            });
        } else {
            let sites = get("atoms")?
                .split(',')
                .map(|a| {
                    let (label, idx) = a.trim().rsplit_once('-').context("对象位点无效")?;
                    let image = images
                        .get(idx.parse::<usize>()?)
                        .context("等价操作序号错误")?
                        .clone();
                    let label = m.atoms[select::atom_id(m, label)?].key();
                    Ok(Site { label, image })
                })
                .collect::<Result<Vec<_>>>()?;
            ensure!((1..=512).contains(&sites.len()), "几何对象位点数量无效");
            let normal = f
                .get("normal")
                .map(|x| vector(&x.split(',').collect::<Vec<_>>()))
                .transpose()?;
            let kind = if kind == "centroid" && sites.len() == 1 {
                "site"
            } else {
                kind
            };
            objects.insert(
                format!("{kind}.{name}"),
                Object {
                    kind: kind.into(),
                    sites,
                    property: String::new(),
                    normal,
                },
            );
        }
    }
    ensure!(
        result.len() == raw.matches("<var ").count() && !result.is_empty(),
        "无法解析全部测量"
    );
    validate(&result)?;
    Ok(result)
}
pub(crate) fn load_shelx(m: &mut Model) {
    let mut remove = BTreeSet::new();
    let mut i = 0;
    while i < m.cards.len() {
        let start = i;
        i += 1;
        let Some(head) = body(&m.cards[start]) else {
            continue;
        };
        if head.starts_with("AS1 CVAR ") {
            let mut raw = head[9..].to_owned();
            while raw.ends_with('~') && i < m.cards.len() {
                let Some(t) = body(&m.cards[i]).and_then(|s| s.strip_prefix("AS1 CVAR+ ")) else {
                    break;
                };
                raw.pop();
                raw += t;
                i += 1
            }
            if let Ok(v) = serde_json::from_str::<Variable>(&raw)
                && v.validate().is_ok()
            {
                m.measurements.push(v);
                remove.extend(start..i);
            } else {
                m.notes.push("保留了未解析的测量注释".into())
            }
        } else if head.starts_with("<to_calculate ") || head == "<to_calculate" {
            let mut raw = head.to_owned();
            let count = |s: &str| s.matches('<').count() as isize - s.matches('>').count() as isize;
            let mut depth = count(head);
            while depth > 0 && i < m.cards.len() && raw.len() < 20_000_000 {
                let Some(s) = body(&m.cards[i]) else { break };
                if s == "</olex2.extras>" {
                    break;
                }
                if s.starts_with('<')
                    || s == ">"
                    || s.contains("=\"")
                    || !raw.ends_with([',', ';', '-'])
                {
                    raw.push(' ')
                }
                raw += s;
                depth += count(s);
                i += 1;
            }
            match parse(m, &raw) {
                Ok(data) if depth == 0 => {
                    m.measurements.extend(data);
                    remove.extend(start..i)
                }
                Err(e) => m.notes.push(format!("已保留未解析的 Olex2 测量定义，{e}")),
                _ => m.notes.push("Olex2 测量定义未闭合".into()),
            }
        }
    }
    if validate(&m.measurements).is_err() {
        m.measurements.clear();
        m.notes.push("测量名称有冲突，已保留原始 REM".into());
        return;
    }
    let mut index = 0;
    m.cards.retain(|_| {
        index += 1;
        !remove.contains(&(index - 1))
    })
}
fn local(lines: &mut Vec<String>, v: &Variable) -> Result<()> {
    // For definitions without a corresponding Olex object, keep the JSON
    // as an independent opaque REM. Escape blanks to survive REM trimming.
    let text = serde_json::to_string(v)?.replace(' ', "\\u0020");
    let mut chunk = String::new();
    let mut prefix = "REM AS1 CVAR ";
    for c in text.chars() {
        if prefix.len() + chunk.len() + c.len_utf8() > 75 {
            lines.push(format!("{prefix}{chunk}~"));
            chunk.clear();
            prefix = "REM AS1 CVAR+ ";
        }
        chunk.push(c)
    }
    lines.push(format!("{prefix}{chunk}"));
    Ok(())
}
fn fold(lines: &mut Vec<String>, row: &str) {
    let mut text = row;
    while text.len() > 72 {
        // Match Olex's whitespace wrapping, splitting long atom lists
        // only after a delimiter. Its parser trims atom labels.
        let mut off = 72;
        while !text.is_char_boundary(off) {
            off -= 1
        }
        let head = &text[..off];
        let k = head
            .rfind(' ')
            .filter(|&i| i > 20)
            .unwrap_or_else(|| head.rfind([',', ';']).map_or(0, |i| i + 1));
        if k == 0 {
            break;
        }
        lines.push(format!("REM {}", &text[..k]));
        text = text[k..].trim_start()
    }
    lines.push(format!("REM {text}"))
}
pub(crate) fn write_shelx(m: &Model, mut cards: Vec<String>) -> Result<Vec<String>> {
    if m.measurements.is_empty() {
        return Ok(cards);
    }
    validate(&m.measurements)?;
    let mut images = Vec::<String>::new();
    let mut objects = vec![];
    let mut vars = vec![];
    let mut lookup = BTreeMap::<String, usize>::new();
    let mut defs = BTreeMap::<String, String>::new();
    let opaque = cards
        .iter()
        .any(|s| body(s).is_some_and(|x| x.starts_with("<to_calculate")));
    for v in &m.measurements {
        let labels = v
            .sites()
            .all(|s| s.label.is_ascii() && !s.label.contains(['-', '"', '<', '>', ',']));
        if opaque || !v.name.is_ascii() || v.name.len() > 36 || v.kind == "height" || !labels {
            local(&mut cards, v)?;
            continue;
        }
        let mut names = vec![];
        for o in &v.objects {
            let atoms = o
                .sites
                .iter()
                .map(|site| {
                    let s = site.image.xyz();
                    let k = lookup.entry(s.clone()).or_insert_with(|| {
                        let k = images.len();
                        images.push(s);
                        k
                    });
                    format!("{}-{k}", site.label)
                })
                .collect::<Vec<_>>()
                .join(",");
            let element = if o.kind == "site" {
                "centroid"
            } else {
                &o.kind
            };
            let normal = if o.kind == "plane" {
                let n = if let Some(n) = o.normal {
                    n
                } else {
                    let points = o
                        .sites
                        .iter()
                        .map(|q| Ok(m.cell.a * q.point(m)?.2))
                        .collect::<Result<Vec<_>>>()?;
                    compute::axis(&points, true, None)?.1
                };
                format!(" normal=\"{:.10},{:.10},{:.10}\"", n.x, n.y, n.z)
            } else {
                String::new()
            };
            let id = defs
                .entry(format!("{} {atoms}{normal}", o.kind))
                .or_insert_with(|| {
                    let name = format!("g{}", objects.len() + 1);
                    objects.push(format!(
                        "  <{element} name=\"{name}\" atoms=\"{atoms}\"{normal}>"
                    ));
                    format!("{}.{name}", o.kind)
                });
            names.push(if o.property.is_empty() {
                id.clone()
            } else {
                format!("{id}.{}", o.property)
            })
        }
        vars.push(format!(
            "  <var name=\"{}\" value=\"{} {}\" publish=\"{}\">",
            v.name,
            v.kind,
            names.join(" "),
            if v.publish { "yes" } else { "no" }
        ));
    }
    if !vars.is_empty() {
        let mut lines = vec![];
        fold(
            &mut lines,
            &format!("<to_calculate equivs=\"{}\"", images.join(";")),
        );
        lines.push("REM  <objects".to_string());
        for item in objects {
            fold(&mut lines, &item)
        }
        lines.push("REM  >".into());
        lines.push("REM  <vars".into());
        for item in vars {
            fold(&mut lines, &item)
        }
        lines.push("REM  >".into());
        lines.push("REM >".into());
        if let Some(start) = cards.iter().position(|l| body(l) == Some("<olex2.extras>")) {
            cards.splice(start + 1..start + 1, lines);
        } else {
            cards.push("REM <olex2.extras>".into());
            cards.extend(lines);
            cards.push("REM </olex2.extras>".into())
        }
    }
    Ok(cards)
}
