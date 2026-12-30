//! Reflection diagnostics operate on project files and preserve row identities.
use super::*;
use crate::reflections::{Reflection, canonical};
use std::collections::HashMap;

fn source<'a>(s: &'a Session, name: &str) -> Result<(&'a String, &'a [u8])> {
    let (name, body) = s
        .originals
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(name))
        .with_context(|| format!("项目没有附件 {name}，请将数据作为附件一起打开"))?;
    Ok((name, body.as_slice()))
}
fn data(s: &Session, name: &str) -> Result<Arc<Data>> {
    if matches!(name, "." | "current" | "active") {
        return s
            .state
            .data
            .clone()
            .or_else(|| s.state.fcf.clone())
            .context("请先载入衍射数据");
    }
    let (name, bytes) = source(s, name)?;
    let d = if suffix(name) == "mtz" {
        io::mtz::read(name, bytes)?.1
    } else {
        reflections::import(&String::from_utf8_lossy(bytes), name, &s.state.model)?
    };
    Ok(Arc::new(d))
}
fn brush(s: &mut State, t: &[&str]) -> Result<Answer> {
    let d = s.data()?;
    ensure!(d.format == 4, "请先分离 HKLF 5 重叠组");
    let friedel = t.contains(&"-f");
    let apply = t.contains(&"-a");
    let wanted = t
        .iter()
        .find_map(|s| s.strip_prefix("-rows="))
        .map(|x| {
            x.split(',')
                .map(str::parse::<usize>)
                .collect::<std::result::Result<BTreeSet<_>, _>>()
        })
        .transpose()?;
    let ratio = t
        .iter()
        .find_map(|v| v.strip_prefix("-r="))
        .map(number)
        .transpose()?
        .unwrap_or(2.);
    ensure!(ratio > 1., "σ 之比应大于 1");
    let mut by = BTreeMap::<H, Vec<usize>>::new();
    let m = &s.model;
    let mode = reflections::merge_mode(m);
    for (i, r) in d.rows.iter().enumerate() {
        if !r.excluded && r.sig > 0. && !reflections::omitted(m, r.h, mode) {
            by.entry(canonical(&m.ops, r.h, friedel))
                .or_default()
                .push(i)
        }
    }
    let mut candidates = vec![];
    let mut eligible = 0;
    let mut n = 0;
    for (h, mut ids) in by {
        if ids.len() < 4 {
            continue;
        }
        eligible += 1;
        ids.sort_by(|&a, &b| d.rows[a].sig.total_cmp(&d.rows[b].sig));
        let best = d.rows[ids[0]].sig;
        let mut changed = false;
        for &i in ids.iter().skip(2) {
            let r = &d.rows[i];
            if r.sig > best * ratio && wanted.as_ref().is_none_or(|a| a.contains(&(i + 1))) {
                candidates.push((i,json!({"index":i+1,"source_row":r.source_row,"hkl":r.h,"i":r.i,"sigma":r.sig,"batch":r.batch,
                    "d":m.cell.d(r.h),"equivalent":h,"group_size":ids.len(),"best_sigma":best,"ratio":r.sig/best})));
                changed = true
            }
        }
        n += usize::from(changed)
    }
    candidates.sort_by(|a, b| {
        b.1["ratio"]
            .as_f64()
            .unwrap()
            .total_cmp(&a.1["ratio"].as_f64().unwrap())
    });
    let total = candidates.len();
    ensure!(
        wanted.as_ref().is_none_or(|a| a.len() == total),
        "所选反射不在当前候选表，请重新筛查"
    );
    let mut a = Answer::data(
        if apply {
            format!("已排除 {total} 条反射 · {n} 组等价反射")
        } else {
            format!("反射 σ 筛查 · {n} 组 / {total} 条候选")
        },
        json!({"kind":"hklbrush","group_count":eligible,"flagged_groups":n,"ratio_limit":ratio,"friedel":friedel,
        "applied":apply,"count":total,"candidates":candidates.iter().map(|q|&q.1).collect::<Vec<_>>() }),
    );
    if apply && total > 0 {
        let mut clone = d.clone();
        for (i, _) in candidates {
            clone.rows[i].excluded = true
        }
        s.data = Some(Arc::new(clone));
        a.edit = true;
    }
    Ok(a)
}

fn import(s: &mut Session, t: &[&str]) -> Result<Answer> {
    let arg = t
        .iter()
        .copied()
        .filter(|v| !v.starts_with('-'))
        .collect::<Vec<_>>();
    let Some(name) = arg.first() else {
        return Ok(Answer::event("open", json!({"mode":"attach"})));
    };
    let (name, raw) = source(s, name)?;
    let mut d = match arg.get(1).map(|v| v.to_ascii_lowercase()).as_deref() {
        Some(mode @ ("fixed" | "separator")) => {
            let output = arg.last().copied().unwrap();
            ensure!(
                safe_name(output) && arg.len() >= 4,
                "hklimport 附件 fixed 4 4 4 8 8 输出.hkl，或 hklimport 附件 separator , 输出.hkl"
            );
            let widths = if mode == "fixed" {
                let w = arg[2..arg.len() - 1]
                    .iter()
                    .map(|x| x.parse::<usize>())
                    .collect::<std::result::Result<Vec<_>, _>>()?;
                ensure!(
                    matches!(w.len(), 5 | 6) && w.iter().all(|x| (1..=128).contains(x)),
                    "请按 h k l I σ [batch] 指定列宽"
                );
                w
            } else {
                vec![]
            };
            let skipped = t
                .iter()
                .find_map(|s| s.strip_prefix("-skip="))
                .map(str::parse)
                .transpose()?
                .unwrap_or(0usize);
            let mut rows = vec![];
            for (j, line) in std::str::from_utf8(raw)?.lines().enumerate().skip(skipped) {
                let text = line.trim();
                if text.is_empty() || text.starts_with(['!', '#', ';']) {
                    continue;
                }
                let fields = if widths.is_empty() {
                    let sep = match arg[2] {
                        "space" | "ws" => " ",
                        "\\t" | "tab" => "\t",
                        other => other,
                    };
                    ensure!(!sep.is_empty(), "分隔符不能为空");
                    if sep == " " {
                        text.split_whitespace().collect::<Vec<_>>()
                    } else {
                        text.split(sep).map(str::trim).collect::<Vec<_>>()
                    }
                } else {
                    let mut k = 0;
                    let mut fields = vec![];
                    for w in &widths {
                        let end = k + w;
                        fields.push(
                            line.get(k..end)
                                .with_context(|| format!("第 {} 行列宽不足", j + 1))?
                                .trim(),
                        );
                        k = end
                    }
                    fields
                };
                let read = || -> Result<Reflection> {
                    ensure!(fields.len() >= 5, "需要 h k l I σ");
                    let h = [fields[0].parse()?, fields[1].parse()?, fields[2].parse()?];
                    let mut r = Reflection::new(h, number(fields[3])?, number(fields[4])?);
                    if widths.len() == 6 || t.contains(&"-batch") {
                        r.batch = fields.get(5).context("缺少批次")?.parse()?
                    }
                    r.source_row = Some(j + 1);
                    ensure!(r.valid() || h == [0; 3], "强度或指标无效");
                    Ok(r)
                };
                let r = read().with_context(|| format!("请检查 {name} 第 {} 行", j + 1))?;
                if r.h == [0; 3] {
                    break;
                }
                rows.push(r)
            }
            ensure!(!rows.is_empty(), "未找到可用反射");
            let format = if rows.iter().any(|r| r.batch < 0) {
                5
            } else {
                4
            };
            let d = Data {
                name: output.into(),
                rows,
                format,
                notes: vec![format!("从 {name} 按 {mode} 转换")],
            };
            if format == 5 {
                crate::twins::component_count(&d)?;
            }
            d
        }
        None | Some("auto") => (*data(s, name)?).clone(),
        _ => bail!("列格式支持 fixed、separator 或 auto"),
    };
    let n = d.rows.len();
    let format = d.format;
    d.notes.push(format!("源文件 {name}"));
    s.state.data = Some(Arc::new(d));
    s.state.fcf = None;
    s.state.clear_mask();
    s.state.model.hklf = format!("HKLF {format}");
    s.state.model.omit.clear();
    Ok(Answer::mutation(format!(
        "已载入 {n} 条反射 · HKLF {format}"
    )))
}

fn fingerprint(d: &Data) -> Vec<[f64; 2]> {
    let (lo, hi) = d
        .rows
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), r| {
            (a.min(r.i), b.max(r.i))
        });
    let mut fp = vec![[0.; 2]; 25];
    for q in &d.rows {
        let k = ((q.i - lo) * 624. / (hi - lo).max(f64::MIN_POSITIVE)) as usize;
        let p = &mut fp[k.min(624) / 25];
        p[0] += 1.;
        p[1] += k as f64;
    }
    for b in &mut fp {
        if b[0] > 0. {
            let n = (b[0] * 10000. / d.rows.len() as f64).round();
            b[1] = b[1] * n / b[0];
            b[0] = n
        }
    }
    fp
}
fn correlation(values: impl Iterator<Item = (f64, f64)>) -> Option<f64> {
    let mut n = 0.;
    let mut a = 0.;
    let mut b = 0.;
    let mut xy = 0.;
    let mut xx = 0.;
    let mut yy = 0.;
    for (x, y) in values {
        n += 1.;
        let dx = x - a;
        let dy = y - b;
        a += dx / n;
        b += dy / n;
        xy += dx * (y - b);
        xx += dx * (x - a);
        yy += dy * (y - b)
    }
    if xx > 0. && yy > 0. {
        Some((xy / (xx * yy).sqrt()).clamp(-1., 1.))
    } else {
        None
    }
}
/// Use scale-independent I/sig(I) matches as tentative pairs, then require
/// lattice agreement on all strong reflections before applying the index map.
fn index_map(a: &Data, b: &Data) -> (M, usize, usize) {
    let order = |d: &Data| {
        let mut v = d
            .rows
            .iter()
            .filter(|q| q.sig > 0. && !q.excluded && q.i / q.sig >= 5.)
            .map(|q| (q.i / q.sig, q.h))
            .collect::<Vec<_>>();
        v.sort_by(|x, y| y.0.total_cmp(&x.0));
        v
    };
    let (left, right) = (order(a), order(b));
    let mut pairs = vec![];
    for &(ratio, h) in left.iter().take(1600) {
        let window = (ratio * 0.00015).max(0.01);
        let lo = right.partition_point(|q| q.0 > ratio + window);
        let hi = right.partition_point(|q| q.0 >= ratio - window);
        if hi == lo + 1 {
            pairs.push((v(h), v(right[lo].1)))
        }
    }
    let score = |t: M| {
        pairs
            .iter()
            .filter(|(h, k)| (t * h - k).amax() < 0.01)
            .count()
    };
    let mut best = M::identity();
    let mut n = score(best);
    if pairs.len() >= 5 && n != pairs.len() {
        let max = pairs.len().min(18);
        'outer: for i in 0..max {
            for j in 0..i {
                for k in 0..j {
                    let Some(inv) =
                        M::from_columns(&[pairs[i].0, pairs[j].0, pairs[k].0]).try_inverse()
                    else {
                        continue;
                    };
                    let t = M::from_columns(&[pairs[i].1, pairs[j].1, pairs[k].1]) * inv;
                    if t.determinant().abs() < 0.01 || t.amax() > 48. {
                        continue;
                    }
                    let hits = score(t);
                    if hits > n && hits * 2 > pairs.len() {
                        n = hits;
                        best = t.map(|x| {
                            if (x - x.round()).abs() < 1e-7 {
                                x.round()
                            } else {
                                x
                            }
                        });
                        if n == pairs.len() {
                            break 'outer;
                        }
                    }
                }
            }
        }
    }
    (best, n, pairs.len())
}
fn compare(s: &Session, t: &[&str]) -> Result<Answer> {
    let names = t
        .iter()
        .copied()
        .filter(|v| !v.starts_with('-'))
        .collect::<Vec<_>>();
    let current = s.state.data.as_deref().or(s.state.fcf.as_deref());
    let (l, r) = match names.as_slice() {
        [] => (".", current.context("请提供两组数据")?.name.as_str()),
        [name] => (".", *name),
        [a, b] => (*a, *b),
        _ => bail!("TestHKLF [附件 A] [附件 B]，点号表示活动反射"),
    };
    let a = data(s, l)?;
    let b = data(s, r)?;
    ensure!(
        a.format == 4 && b.format == 4,
        "比较原始指数前请先解开 HKLF 5 重叠组"
    );
    let (mut map, votes, seen) = index_map(&a, &b);
    if t.contains(&"-raw") {
        map = M::identity()
    }
    let key = |r: &Reflection, h: H| (h, if t.contains(&"-batch") { r.batch } else { 0 });
    let make = |d: &Data, op: M| {
        let mut table = HashMap::<_, Vec<usize>>::new();
        for (i, r) in d
            .rows
            .iter()
            .enumerate()
            .filter(|(_, q)| !q.excluded && q.sig > 0.)
        {
            let h = op * v(r.h);
            if (h - h.map(f64::round)).amax() > 1e-6 {
                continue;
            }
            let mut h: H = h.map(|x| x.round() as i32).into();
            if t.contains(&"-f") {
                h = canonical(&s.state.model.ops, h, true)
            }
            table.entry(key(r, h)).or_default().push(i)
        }
        for g in table.values_mut() {
            let ratio = |i: usize| d.rows[i].i / d.rows[i].sig;
            g.sort_by(|&i, &j| ratio(i).total_cmp(&ratio(j)));
        }
        table
    };
    let first = make(&a, map);
    let second = make(&b, M::identity());
    let mut pairs = vec![];
    for (h, j) in &first {
        if let Some(k) = second.get(h) {
            pairs.extend(j.iter().copied().zip(k.iter().copied()))
        }
    }
    pairs.sort_unstable();
    ensure!(!pairs.is_empty(), "没有公共的有效 HKL 指数");
    let (mut aa, mut ab) = (0., 0.);
    let mut strong = vec![];
    for &(i, j) in &pairs {
        let (x, y) = (a.rows[i], b.rows[j]);
        aa += y.i * y.i;
        ab += x.i * y.i;
        if y.i / y.sig >= 9. && (y.i / y.sig - x.i / x.sig).abs() <= 0.01 {
            strong.push(x.i / y.i)
        }
    }
    ensure!(aa > 0., "第二份反射没有非零强度");
    strong.sort_by(f64::total_cmp);
    let scale = if strong.len() >= 3 {
        strong[strong.len() / 2]
    } else {
        ab / aa
    };
    let mut delta = 0.;
    let mut total = 0.;
    let mut chi = 0.;
    let mut worst = vec![];
    for &(i, j) in &pairs {
        let x = a.rows[i];
        let y = b.rows[j];
        let diff = x.i - scale * y.i;
        let z = diff / x.sig.hypot(scale * y.sig);
        delta += diff.abs();
        total += x.i.abs() + (scale * y.i).abs();
        chi += z * z;
        worst.push((z.abs(), i, j, z));
    }
    worst.sort_by(|a, b| b.0.total_cmp(&a.0));
    let worst=worst.iter().filter(|e|e.0>1e-8).take(100).map(|&(_,i,j,z)|{
        let x=a.rows[i];let y=b.rows[j];
        json!({"index":i+1,"source_row":x.source_row,"other_index":j+1,"other_row":y.source_row,"hkl":x.h,"hkl_b":y.h,"i":x.i,"sigma":x.sig,"i_b":y.i,"sigma_b":y.sig,"z":z})
    }).collect::<Vec<_>>();
    let (fa, fb) = (fingerprint(&a), fingerprint(&b));
    let info = json!({"file_a":a.name,"file_b":b.name,"total_a":a.rows.len(),"total_b":b.rows.len(),"matched":pairs.len(),
        "reindex_a_to_b":crate::lattice::rows(map),"index_votes":votes,"index_candidates":seen,"scale_b_to_a":scale,
        "intensity_correlation":correlation(pairs.iter().map(|&(i,j)|(a.rows[i].i,b.rows[j].i))),
        "distribution_correlation":correlation(fa.iter().zip(&fb).map(|(x,y)|(x[1],y[1]))),"profile_a":fa,"profile_b":fb,
        "relative_difference_pct":200.*delta/total.max(f64::MIN_POSITIVE),"sigma_rms":(chi/pairs.len()as f64).sqrt(),"outliers":worst});
    Ok(Answer::data(
        format!("反射比较 · {} 条配对", pairs.len()),
        info,
    ))
}
pub(super) fn run(s: &mut Session, cmd: &str, t: &[&str]) -> Result<Answer> {
    match cmd {
        "hklbrush" => brush(&mut s.state, t),
        "hklimport" => import(s, t),
        "testhklf" => compare(s, t),
        _ => bail!("未知反射操作"),
    }
}
