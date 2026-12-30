//! Olex stores its model extensions in a folded, REM-prefixed text block.
//! Interpret only recognized ADP entries. Other sections and unknown
//! constraints stay in the model as originally supplied.
use super::spec::{names, number_text, numbers};
use super::*;

#[derive(Debug)]
struct Item {
    lines: std::ops::Range<usize>,
    words: Vec<String>,
}
fn comment(card: &str) -> Option<&str> {
    let trimmed = card.trim_start();
    if !trimmed.get(..3)?.eq_ignore_ascii_case("rem") {
        return None;
    }
    Some(trimmed[3..].trim())
}
fn items(m: &Model) -> Vec<Item> {
    let mut items = vec![];
    let mut in_block = false;
    let mut i = 0;
    while i < m.cards.len() {
        let start = i;
        i += 1;
        let Some(row) = comment(&m.cards[start]) else {
            continue;
        };
        if row == "<olex2.extras>" {
            in_block = true;
            continue;
        }
        if row == "</olex2.extras>" {
            in_block = false;
            continue;
        }
        if !in_block {
            continue;
        }
        let Some(body) = row.strip_prefix("<item \"olex2.") else {
            continue;
        };
        let mut text = body.to_owned();
        while !text.ends_with("\">") && text.len() < 16384 && i < m.cards.len() {
            let Some(cont) = comment(&m.cards[i]).filter(|s| !s.starts_with('<')) else {
                break;
            };
            text.push(' ');
            text += cont;
            i += 1
        }
        if let Some(s) = text.strip_suffix("\">") {
            items.push(Item {
                lines: start..i,
                words: s.split_whitespace().map(str::to_owned).collect(),
            });
        }
    }
    items
}
fn flag(v: &str) -> Result<bool> {
    match v.to_ascii_lowercase().as_str() {
        "true" | "1" => Ok(true),
        "false" | "0" => Ok(false),
        _ => bail!("布尔开关无效"),
    }
}
fn pair(item: &Item) -> Result<String> {
    let w = &item.words;
    ensure!(w.len() == 9, "旋转 ADP 记录应包含两个位点、尺度和旋转参数");
    let mut line = format!(
        "RADP 180 {} {} @size {} @xyz {}",
        w[1],
        w[2],
        w[3],
        w[5..8].join(" ")
    );
    if flag(&w[4])? {
        line += " @s"
    }
    if !flag(&w[8])? {
        line += " @fixed"
    }
    Ok(line)
}
fn axial(dir: &Item, items: &[&Item]) -> Result<String> {
    let d = &dir.words;
    ensure!(
        d.len() >= 5 && matches!(d[1].as_str(), "static" | "vector" | "normal"),
        "无法读取旋转方向"
    );
    let mut left = items[0].words[1].clone();
    let mut angles = vec![];
    let mut vary = vec![];
    for item in items {
        let w = &item.words;
        ensure!(matches!(w.len(), 5 | 6), "无法读取单轴旋转参数");
        left.push(' ');
        left += &w[2];
        angles.push(w[4].as_str());
        vary.push(if w.len() == 6 && flag(&w[5])? {
            "1"
        } else {
            "0"
        })
    }
    let step = 360. / (items.len() + 1) as f64;
    Ok(format!(
        "RADP {step} {left} @{} {} @angles {} @vary {}",
        d[1],
        d[3..].join(" "),
        angles.join(" "),
        vary.join(" ")
    ))
}

pub(crate) fn import_olex(m: &mut Model) {
    // Only our writer emits this marker. A user editing constraints in
    // Olex can remove an entry, while the older REM copy remains intact.
    let mirrored = m
        .cards
        .iter()
        .any(|l| comment(l) == Some("AS1 MIRROR RADP"));
    m.cards.retain(|l| comment(l) != Some("AS1 MIRROR RADP"));
    let items = items(m);
    if items.is_empty() && !mirrored {
        return;
    }
    let mut consumed = BTreeSet::new();
    let mut cards = vec![];
    let mut groups = Vec::<Vec<&Item>>::new();
    let mut warnings = vec![];
    for item in &items {
        let w = &item.words;
        match w.first().map(String::as_str) {
            Some("constraint.rotating_adp") => {
                match pair(item).and_then(|l| Definition::parse(m, &l)) {
                    Ok(def) => {
                        cards.push(def);
                        consumed.extend(item.lines.clone())
                    }
                    Err(e) => warnings.push(e.to_string()),
                }
            }
            Some("constraint.rotated_adp") if w.len() >= 5 => {
                if let Some(group) = groups
                    .iter_mut()
                    .find(|g| g[0].words[1] == w[1] && g[0].words[3] == w[3])
                {
                    group.push(item)
                } else {
                    groups.push(vec![item])
                }
            }
            _ => (),
        }
    }
    for group in groups {
        let label = &group[0].words[3];
        let Some(dir) = items.iter().find(|it| {
            it.words.first().is_some_and(|s| s == "direction") && it.words.get(2) == Some(label)
        }) else {
            warnings.push(format!("未找到轴 {label}"));
            continue;
        };
        match axial(dir, &group).and_then(|l| Definition::parse(m, &l)) {
            Ok(def) => {
                cards.push(def);
                for item in group {
                    consumed.extend(item.lines.clone())
                }
                if !items.iter().any(|it| {
                    it.words
                        .first()
                        .is_some_and(|q| q != "constraint.rotated_adp" && q != "direction")
                        && it.words.contains(label)
                }) {
                    consumed.extend(dir.lines.clone())
                }
            }
            Err(e) => warnings.push(e.to_string()),
        }
    }
    if mirrored && warnings.is_empty() {
        let begin = m.cards.iter().any(|l| comment(l) == Some("<olex2.extras>"));
        let end = m
            .cards
            .iter()
            .any(|l| comment(l) == Some("</olex2.extras>"));
        let count = m
            .cards
            .iter()
            .filter(|l| comment(l).is_some_and(|x| x.starts_with("<item \"olex2.constraint.rotat")))
            .count();
        if begin == end && count == cards.iter().map(|c| c.members.len() - 1).sum::<usize>() {
            for (j, line) in m.cards.iter().enumerate() {
                if shelx::key(line) == "RADP"
                    && !Definition::parse(m, line)
                        .is_ok_and(|old| cards.iter().any(|d| d.members == old.members))
                {
                    consumed.insert(j);
                }
            }
        }
    }
    for err in warnings {
        m.notes
            .push(format!("保留了未解析的 Olex2 ADP 注释，{err}"))
    }
    if consumed.is_empty() {
        return;
    }
    // An AS1 record is our own lossless encoding. A project written by
    // Studio also contains the Olex mirror for external refinement.
    let mut i = 0;
    m.cards.retain(|_| {
        i += 1;
        !consumed.contains(&(i - 1))
    });
    for d in cards {
        let line = d.card(m);
        let found = m.cards.iter().enumerate().find_map(|(i, l)| {
            if shelx::key(l) != "RADP" {
                return None;
            }
            let prev = Definition::parse(m, l).ok()?;
            (prev.members == d.members).then_some((i, prev))
        });
        if let Some((idx, prev)) = found {
            // Keep compact original instructions if the two forms agree.
            // Take externally edited parameters from the Olex block.
            let x = prev.initial(m);
            let y = d.initial(m);
            // Olex2c saves six decimals in this block, while preserving
            // arbitrary precision in REM. Retain that precision on round trips.
            let differs = |a: f64, b: f64| {
                (a - b).abs() > 1e-11 && ((a * 1e6).round() / 1e6 - b).abs() > 1e-11
            };
            let turn = match (prev.euler, d.euler) {
                (Some(a), Some(b)) => a.into_iter().zip(b).any(|(x, y)| differs(x, y)),
                _ => (x.q - y.q).norm() > 1e-9,
            };
            if prev.axis != d.axis
                || turn
                || differs(x.scale, y.scale)
                || x.angles.len() != y.angles.len()
                || prev
                    .angles
                    .iter()
                    .zip(&d.angles)
                    .any(|(&a, &b)| differs(a, b))
                || prev.fit_rotation != d.fit_rotation
                || prev.fit_scale != d.fit_scale
                || prev.vary != d.vary
            {
                m.cards[idx] = line
            }
        } else {
            m.cards.push(line)
        }
    }
}

fn write_item(lines: &mut Vec<String>, text: &str) -> Result<()> {
    ensure!(
        !text.contains(['"', '<', '>', '\n', '\r']),
        "ADP 约束中含有无法写入 Olex 格式的名称"
    );
    let mut line = "REM  <item".to_owned();
    for word in format!("\"olex2.{text}\">").split_whitespace() {
        if line.len() + 1 + word.len() > 78 {
            lines.push(line);
            line = "REM ".into()
        }
        line.push(' ');
        line += word;
    }
    lines.push(line);
    Ok(())
}

pub(crate) fn olex_cards(m: &Model) -> Result<Option<Vec<String>>> {
    if !m.cards.iter().any(|l| shelx::key(l) == "RADP") {
        return Ok(None);
    }
    let mut lines = vec![];
    for (i, line) in m
        .cards
        .iter()
        .filter(|l| shelx::key(l) == "RADP")
        .enumerate()
    {
        let def = Definition::parse(m, line)?;
        let source = m.atoms[def.members[0]].key();
        if matches!(def.axis, Axis::Pair) {
            let angles = def.euler.unwrap_or_else(|| from_rotation(def.initial(m).q));
            write_item(
                &mut lines,
                &format!(
                    "constraint.rotating_adp {source} {} {} {} {} {}",
                    m.atoms[def.members[1]].key(),
                    number_text(def.scale),
                    def.fit_scale,
                    numbers(&angles),
                    def.fit_rotation
                ),
            )?;
        } else {
            let mut key = format!("ASdir{i}");
            while m.cards.iter().any(|c| c.contains(&format!(" {key} "))) {
                key.push('a')
            }
            let dir = match &def.axis {
                Axis::Static(v) => format!("static {key} {}", numbers(v.as_slice())),
                Axis::Normal(ids) => format!("normal {key} {}", names(m, ids)),
                Axis::Vector(ids) => format!("vector {key} {}", names(m, ids)),
                _ => unreachable!(),
            };
            write_item(&mut lines, &format!("direction {dir}"))?;
            for ((&idx, &angle), &vary) in
                def.members.iter().skip(1).zip(&def.angles).zip(&def.vary)
            {
                write_item(
                    &mut lines,
                    &format!(
                        "constraint.rotated_adp {source} {} {key} {} {vary}",
                        m.atoms[idx].key(),
                        number_text(angle)
                    ),
                )?;
            }
        }
    }
    let mut out = m.cards.clone();
    out.push("REM AS1 MIRROR RADP".into());
    let pos = out
        .iter()
        .position(|l| comment(l) == Some("<olex2.extras>"));
    if let Some(start) = pos
        && let Some(idx) = out[start..]
            .iter()
            .position(|l| comment(l) == Some("<constraints"))
    {
        out.splice(start + idx + 1..start + idx + 1, lines);
    } else {
        lines.insert(0, "REM <constraints".into());
        lines.push("REM >".into());
        if let Some(start) = pos {
            out.splice(start + 1..start + 1, lines);
        } else {
            out.push("REM <olex2.extras>".into());
            out.extend(lines);
            out.push("REM </olex2.extras>".into())
        }
    }
    Ok(Some(out))
}
