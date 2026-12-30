use super::*;
use crate::{density, geometry, reflections};
use std::collections::BTreeSet;

fn tokenize(line: &str) -> Result<Vec<String>> {
    let mut out = vec![];
    let mut w = String::new();
    let mut q = None;
    let engine = line
        .split_whitespace()
        .next()
        .is_some_and(|s| s.eq_ignore_ascii_case("engine"));
    for (pos, c) in line.char_indices() {
        // JSON may contain whitespace, embedded quotes and command-like text.
        if engine && out.len() == 3 && q.is_none() && w.is_empty() && c == '{' {
            out.push(line[pos..].to_owned());
            return Ok(out);
        }
        if Some(c) == q {
            q = None;
            continue;
        }
        if q.is_some() {
            w.push(c);
            continue;
        }
        if w.is_empty() && matches!(c, '\'' | '"') {
            q = Some(c);
            continue;
        }
        if c.is_whitespace() {
            if !w.is_empty() {
                out.push(std::mem::take(&mut w))
            }
        } else {
            w.push(c)
        }
    }
    ensure!(q.is_none(), "请闭合引号");
    if !w.is_empty() {
        out.push(w)
    }
    Ok(out)
}
/// Geometry is positional (probe, step, cycles) or named. Never fall back
/// to a different integration volume when a parameter cannot be parsed.
struct VoidSettings {
    probe: f64,
    step: f64,
    shrink: f64,
    cycles: usize,
    swept: bool,
}
fn void_settings(
    args: &[&str],
    mask: bool,
    allow_swept: bool,
    query: bool,
) -> Result<VoidSettings> {
    let mut nums = [None; 3];
    let mut shrink = None;
    let mut swept = false;
    let mut pos = 0;
    for &arg in args {
        let (i, x) = if let Some((key, x)) = arg.split_once('=') {
            match key {
                "-p" | "-probe" => (0, x),
                "-r" | "-d" | "-step" => (1, x),
                "-n" | "-cycles" if mask => (2, x),
                "-shrink" if allow_swept => {
                    ensure!(shrink.is_none(), "回缩半径重复");
                    shrink = Some(number(x)?);
                    swept = true;
                    continue;
                }
                _ => bail!("未知空隙参数 {key}"),
            }
        } else if query && arg == "-swept" {
            swept = true;
            continue;
        } else {
            let i = pos;
            pos += 1;
            (i, arg)
        };
        ensure!(i < 2 || mask && i == 2, "多余的参数 {arg}");
        ensure!(nums[i].is_none(), "重复的参数 {arg}");
        nums[i] = Some(number(x)?);
    }
    let probe = nums[0].unwrap_or(1.2);
    let step = nums[1].unwrap_or(0.25);
    let shrink = shrink.unwrap_or(probe);
    let cycles = nums[2].unwrap_or(10.);
    ensure!(
        cycles.fract() == 0. && (1.0..=50.).contains(&cycles),
        "迭代次数应为 1 到 50 的整数"
    );
    ensure!(
        (0.0..=5.).contains(&probe) && (0.08..=2.).contains(&step),
        "探针半径须为 0–5 Å，网格步长须为 0.08–2 Å"
    );
    ensure!(
        (0.0..=probe).contains(&shrink),
        "回缩半径须在 0 和探针半径之间"
    );
    Ok(VoidSettings {
        probe,
        step,
        shrink,
        cycles: cycles as usize,
        swept,
    })
}
fn void_electrons(session: &Session, args: &[&str]) -> Result<Answer> {
    let mut mode = "";
    let mut v = vec![];
    let mut extra = String::new();
    let mut args = args.iter().copied().peekable();
    while let Some(q) = args.next() {
        if matches!(q, "-fcf" | "-grid" | "-diff" | "-mask" | "-ccp4-e") {
            ensure!(mode.is_empty(), "请只选一种电子密度来源");
            mode = q;
            if q == "-mask" && args.peek().is_some_and(|a| number(a).is_ok()) {
                extra = format!("-cycles={}", args.next().unwrap());
            }
        } else {
            v.push(q)
        }
    }
    if !extra.is_empty() {
        v.push(&extra)
    }
    integrate(session, mode, &v)
}
fn integrate(session: &Session, mode: &str, v: &[&str]) -> Result<Answer> {
    let s = &session.state;
    let m = &s.model;
    let VoidSettings {
        probe,
        step,
        shrink,
        cycles,
        swept,
    } = void_settings(v, mode == "-mask", true, true)?;
    let measure = |g: &density::Grid| -> Result<Value> {
        if swept {
            crate::solvent::integrate(m, g, probe, shrink)
        } else {
            density::integrated(m, &density::voids(m, probe, step)?, g)
        }
    };
    let data = match mode {
        "-mask" => crate::solvent::compute(m, s.data()?, step, probe, shrink, cycles)?
            .0
            .info["integral"]
            .take(),
        "-grid" | "-ccp4-e" => {
            let g = session.grid.as_deref().context("没有当前网格")?;
            ensure!(
                (g.kind == "ccp4") == (mode == "-ccp4-e"),
                "CCP4 文件请先核对单位为 e/Å³，并使用 -ccp4-e"
            );
            if g.kind == "mask" {
                ensure!(
                    v.is_empty(),
                    "当前掩膜的积分区域已固定。使用 voide 半径 步长 -mask 可试算其他区域"
                );
                ensure!(
                    g.info["integral"].is_object(),
                    "此掩膜没有保存分区结果，请重新计算掩膜"
                );
                g.info["integral"].clone()
            } else {
                measure(g)?
            }
        }
        _ => {
            let fcf = mode == "-fcf";
            let source = if fcf {
                s.fcf.as_deref().context("需要附加带相位的 FCF")?
            } else {
                s.data()?
            };
            let map = density::synthesis(
                m,
                source,
                if fcf { "fcf" } else { "difference" },
                step,
                s.fab.as_deref().map(String::as_str),
            )?;
            measure(&map)?
        }
    };
    Ok(Answer::data(
        format!(
            "晶胞空隙 · 电子积分 {:.3} e",
            data["electrons"].as_f64().unwrap_or_default()
        ),
        data,
    ))
}
fn maps(s: &mut Session, cmd: &str, t: &[&str]) -> Result<Answer> {
    let arg = t.first().copied().unwrap_or("");
    if matches!(arg, "off" | "clear" | "hide") {
        s.grid = None;
        return Ok(Answer::event("map", ()));
    }
    let state = &mut s.state;
    if cmd == "qadd" {
        let g = s.grid.as_ref().context("请先计算差值电子密度")?;
        let n = arg.parse::<usize>().unwrap_or(10);
        let remove = state
            .model
            .atoms
            .iter()
            .enumerate()
            .filter_map(|(i, a)| a.is_q().then_some(i))
            .collect::<Vec<_>>();
        edit_atoms::remove(state, &remove);
        let m = &mut state.model;
        let centroid = geometry::centre(&m.atoms.iter().map(|a| a.p).collect::<Vec<_>>())
            .unwrap_or(V::repeat(0.5));
        let mut added = 0;
        for p in g.peaks.iter().filter(|p| p.value > 0.).take(n) {
            let best = m
                .ops
                .iter()
                .map(|o| m.cell.closest(o.apply(p.p) - centroid))
                .min_by(|a, b| a.2.total_cmp(&b.2))
                .context("缺少对称操作")?;
            let mut a = Atom::new(&m.new_label("Q"), "Q", centroid + m.cell.inv * best.1);
            a.peak = Some(p.value);
            m.atoms.push(a);
            added += 1;
        }
        state.view.peaks = true;
        return Ok(Answer::say(format!("已提取 {added} 个正峰")).remember());
    }
    let mut update = false;
    let mut grid = match cmd {
        "calcvoid" | "void" | "voids" => {
            let q = void_settings(t, false, false, false)?;
            density::voids(&state.model, q.probe, q.step)?
        }
        "calcsolv" => {
            let q = void_settings(t, false, true, false)?;
            crate::solvent::geometry(&state.model, q.step, q.probe, q.shrink)?
        }
        "mask" | "squeeze" => {
            let q = void_settings(t, true, true, false)?;
            let (g, fab) = crate::solvent::compute(
                &state.model,
                state.data()?,
                q.step,
                q.probe,
                q.shrink,
                q.cycles,
            )?;
            state.mask = Some(Arc::new(crate::solvent::Record::measured(
                &g.info["integral"],
            )?));
            state.fab = Some(Arc::new(fab));
            update = true;
            g
        }
        _ => {
            let option = |k: &str| {
                t.iter()
                    .find_map(|s| s.strip_prefix(k))
                    .map(number)
                    .transpose()
            };
            let nums = t.iter().filter_map(|a| number(a).ok()).collect::<Vec<_>>();
            let mut kind = if matches!(cmd, "patterson" | "calcpatt") {
                "patterson"
            } else {
                "difference"
            };
            for x in t {
                kind = match *x {
                    "-calc" | "calc" | "fc" => "fc",
                    "-obs" | "obs" | "fo" => "fo",
                    "-tomc" | "tomc" | "2fo-fc" | "2fofc" => "2fo-fc",
                    "pat" | "patterson" => "patterson",
                    "-diff" | "diff" | "fo-fc" | "difference" => "difference",
                    "fcf" | "fcf-fo" | "fcf-2fo" => x,
                    _ if x.starts_with('-') || number(x).is_ok() => kind,
                    _ => bail!("未知电子密度类型 {x}"),
                }
            }
            if t.contains(&"-fcf") {
                kind = match kind {
                    "fo" => "fcf-fo",
                    "2fo-fc" => "fcf-2fo",
                    _ => "fcf",
                }
            }
            let data = if kind.starts_with("fcf") {
                state.fcf.as_deref().context("需要带相位的 FCF 文件")?
            } else {
                state.data()?
            };
            let step = if t.contains(&"-result") {
                crate::quality::map_step(&state.model)
            } else {
                option("-r=")?.or(nums.first().copied()).unwrap_or(0.22)
            };
            density::synthesis(
                &state.model,
                data,
                kind,
                step,
                state.fab.as_deref().map(String::as_str),
            )?
        }
    };
    if matches!(grid.kind.as_str(), "difference" | "fcf") {
        let locations = [false, true].map(|positive| {
            grid.peaks
                .iter()
                .find(|p| (p.value > 0.) == positive)
                .and_then(|p| crate::quality::near(&state.model, p.p))
        });
        grid.info["extrema"] = json!(locations);
    }
    let mut a = Answer::event("map", &grid);
    a.message = format!("{}  σ = {:.4}", grid.kind, grid.sigma);
    s.grid = Some(Arc::new(grid));
    if update {
        a = a.remember();
        a.keep_metrics = !crate::solvent::active(&state.model)
    }
    Ok(a)
}
fn hkl(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    let arg = t.first().copied().unwrap_or("");
    if matches!(cmd, "omit" | "unomit") {
        let mapped = t.first() == Some(&"-g");
        let t = if mapped { &t[1..] } else { t };
        ensure!(!mapped || t.len() == 3, "-g 后需提供 h k l");
        if t.len() == 3 {
            let h: H = [t[0].parse()?, t[1].parse()?, t[2].parse()?];
            ensure!(
                h != [0; 3] && h.iter().all(|v| v.unsigned_abs() <= 1_000_000),
                "请输入有效的米勒指数"
            );
            let mode = if s.data().is_ok_and(|d| d.format == 5) {
                0
            } else {
                reflections::merge_mode(&s.model)
            };
            let index = reflections::shelx_index(&s.model, h, mode);
            let key = if mapped { index } else { h };
            let [i, j, k] = key;
            if cmd == "unomit" {
                if !s.model.omit.remove(&key) {
                    return Ok(Answer::say(format!("OMIT 列表中没有 {i} {j} {k}")));
                }
                return Ok(Answer::mutation(format!("已移除 OMIT {i} {j} {k}")));
            }
            if key != index {
                let [a, b, c] = index;
                bail!(
                    "MERG {mode} 下本组指数为 {a} {b} {c}。请使用 OMIT {a} {b} {c} 或 omit -g {i} {j} {k}"
                )
            }
            if !s.model.omit.insert(key) {
                return Ok(Answer::say(format!("已有 OMIT {i} {j} {k}")));
            }
            let count = s.data().ok().map(|d| {
                d.rows
                    .iter()
                    .filter(|r| !r.excluded && reflections::shelx_index(&s.model, r.h, mode) == key)
                    .count()
            });
            return Ok(Answer::mutation(format!(
                "已加入 OMIT {i} {j} {k}{}",
                count
                    .map(|n| format!(" · 匹配 {n} 条记录"))
                    .unwrap_or_default()
            )));
        } else if t.len() == 1 && matches!(arg, "all" | "clear" | "reset")
            || cmd == "unomit" && t.is_empty()
        {
            s.model.omit.clear();
            s.model.cards.retain(|l| io::shelx::key(l) != "OMIT")
        } else if cmd == "omit" && t.len() == 2 {
            values(t)?;
            s.model
                .cards
                .retain(|l| io::shelx::key(l) != "OMIT" || l.split_whitespace().count() != 3);
            s.model.cards.push(format!("OMIT {}", t.join(" ")))
        } else if t.is_empty() {
            return Ok(Answer::data("OMIT 列表", &s.model.omit));
        } else {
            bail!("omit h k l 或 omit s 2θ")
        }
    } else if cmd == "hklmerge" {
        let d = s.data()?;
        ensure!(d.format == 4, "无法独立合并 HKLF 5 重叠分量");
        ensure!(
            t.iter()
                .all(|w| matches!(*w, "-shelx" | "-f" | "-variance")),
            "hklmerge [-f] [-shelx]"
        );
        ensure!(
            !(t.contains(&"-variance") && t.contains(&"-shelx")),
            "请选择一种合并方法"
        );
        let shelx = t.contains(&"-shelx");
        let friedel = t.contains(&"-f") || crate::quality::friedel(&s.model);
        let mut model = s.model.clone();
        model.metadata.insert(
            "studio.merge_method".into(),
            if shelx { "shelx" } else { "variance" }.into(),
        );
        if friedel && !crate::quality::friedel(&model) {
            model.cards.push("MERG 4".into())
        }
        let keep = d
            .usable_for(&model, shelx)
            .into_iter()
            .filter(|r| !model.is_absent(r.h))
            .collect::<Vec<_>>();
        ensure!(!keep.is_empty(), "没有可合并的反射");
        let r = reflections::merge_by(&model, &keep, friedel, shelx);
        let n = r.rows.len();
        if r.multiple > 0 {
            model.metrics = Metrics::default()
        }
        crate::quality::populate_data(&mut model, d)?;
        let mut q = model.metrics.collection();
        if q.r_int.is_some() {
            let method = q
                .data_source
                .as_deref()
                .unwrap_or("原始记录")
                .trim_end_matches(" · 合并前");
            q.data_source = Some(format!("{method} · 合并前"));
        }
        s.data = Some(Arc::new(Data {
            name: "merged.hkl".into(),
            rows: r.rows,
            format: 4,
            notes: vec![],
        }));
        s.model_changed();
        if s.mask.is_some() || s.fab.is_some() {
            s.clear_mask()
        }
        s.model.metrics = q;
        s.model.hklf = "HKLF 4".into();
        s.model.metadata.insert(
            "studio.merge_method".into(),
            model.metadata["studio.merge_method"].clone(),
        );
        let mut a = Answer::mutation(format!("已将 {} 条观测合并为 {n} 条独立反射", keep.len()));
        a.keep_metrics = true;
        return Ok(a);
    } else if matches!(cmd, "hkledit" | "edithkl") && t.is_empty() {
        return Ok(Answer::event("panel", "reflections"));
    } else {
        let d = s.data.as_mut().context("请先载入 HKL 文件")?;
        let mut data = (**d).clone();
        ensure!(data.format == 4, "请通过 HKLF 5 组编辑器修改重叠分量");
        if matches!(cmd, "hkledit" | "edithkl") {
            ensure!(t.len() == 3, "hkledit 行号 I σ");
            let k = t[0].parse::<usize>()?;
            let r = data
                .rows
                .get_mut(k.wrapping_sub(1))
                .context("反射行号无效")?;
            r.i = number(t[1])?;
            r.sig = number(t[2])?;
            ensure!(r.sig > 0., "σ 应大于零");
        } else {
            let mut criteria = vec![];
            for (k, letter) in ["-h=", "-k=", "-l="].iter().enumerate() {
                if let Some(x) = t.iter().find_map(|a| a.strip_prefix(letter)) {
                    let allowed = x
                        .split([';', ','])
                        .map(|s| s.parse::<i32>())
                        .collect::<std::result::Result<BTreeSet<_>, _>>()?;
                    criteria.push((k, allowed))
                }
            }
            let index: Option<H> = if t.len() == 3 && criteria.is_empty() {
                Some([t[0].parse()?, t[1].parse()?, t[2].parse()?])
            } else {
                None
            };
            let exclude = matches!(cmd, "hklexclude" | "excludehkl");
            ensure!(
                !criteria.is_empty() || index.is_some() || !exclude && arg == "all",
                "需要指定反射或 -h= / -k= / -l= 条件"
            );
            let mut n = 0;
            for r in &mut data.rows {
                if index.is_none_or(|h| h == r.h)
                    && criteria
                        .iter()
                        .all(|(k, allowed)| allowed.contains(&r.h[*k]))
                {
                    r.excluded = exclude;
                    n += 1
                }
            }
            ensure!(n > 0, "没有匹配的 HKL 记录")
        }
        *d = Arc::new(data)
    }
    Ok(Answer::mutation("反射选择已更新"))
}
fn select_items(s: &mut State, t: &[&str]) -> Result<Answer> {
    let arg = t.first().copied().unwrap_or("");
    if arg == "wbox" {
        let p = if s.selection.is_empty() {
            s.model.atoms.iter().map(|a| s.model.cell.a * a.p).collect()
        } else {
            select::positions(s, &[])?
        };
        let min = p
            .iter()
            .copied()
            .reduce(|a, b| a.inf(&b))
            .context("没有原子")?;
        let max = p.iter().copied().reduce(|a, b| a.sup(&b)).unwrap();
        let v = json!({"type":"box","min":min,"max":max});
        s.view.tools.push(v.clone());
        return Ok(Answer::data("选择框", v));
    }
    if arg == "ofile" {
        return Ok(Answer::event("overlay", t.get(1).copied().unwrap_or("1")));
    }
    if t.len() == 1 && arg.contains('_') && arg.chars().all(|x| x.is_ascii_digit() || x == '_') {
        let op = select::image_op(&s.model, arg)?;
        let scene = geometry::scene(&s.model, &s.view.packing)?;
        let picked = scene
            .atoms
            .into_iter()
            .filter(|a| (op.apply(s.model.atoms[a.site].p) - a.frac).norm() < 1e-5)
            .collect::<Vec<_>>();
        s.selection = select::unique(picked.iter().map(|x| x.site).collect());
        s.picked = picked;
    } else {
        let arithmetic = matches!(arg, "+" | "-" | "-a" | "-u" | "add" | "remove");
        let mut items = if t.is_empty() {
            vec![]
        } else {
            select::ids(s, if arithmetic { &t[1..] } else { t })?
        };
        if arithmetic {
            if matches!(arg, "-" | "-u" | "remove") {
                items = s
                    .selection
                    .iter()
                    .filter(|i| !items.contains(i))
                    .copied()
                    .collect()
            } else {
                let mut c = s.selection.clone();
                c.extend(items);
                items = c
            }
        }
        s.set_selection(items);
    }
    Ok(Answer::say(format!("选中 {} 个位点", s.selection.len())))
}
pub fn execute(session: &mut Session, line: &str, depth: usize) -> Result<Answer> {
    // Run(), Process(), macros and project files all share this budget, even
    // when a nested function re-enters the ordinary command interpreter.
    ensure!(
        depth < 12 && session.runtime.depth < 12 && line.len() < 100_000,
        "宏调用层级过深或脚本过长"
    );
    session.runtime.steps += 1;
    ensure!(
        session.runtime.steps <= 5000,
        "一次操作展开后超过 5000 条命令"
    );
    session.runtime.depth += 1;
    let start = session
        .state
        .preferences
        .profiling
        .then(std::time::Instant::now);
    let answer = execute_inner(session, line, depth);
    session.runtime.depth -= 1;
    let prefs = &session.state.preferences;
    if (session.runtime.depth > 0 || prefs.verbose)
        && prefs.log_level.contains(if line.trim_end().ends_with(')') {
            'f'
        } else {
            'm'
        })
    {
        match &answer {
            Ok(a) => session.runtime.record(line, &a.message, prefs),
            Err(e) => session.runtime.record(line, &format!("{e:#}"), prefs),
        }
    }
    if let Some(start) = start {
        let timings = &mut session.runtime.times;
        if timings.len() >= 2000 {
            timings.drain(0..500);
        }
        timings.push((
            line.split_whitespace()
                .next()
                .unwrap_or("")
                .chars()
                .take(100)
                .collect(),
            start.elapsed().as_micros(),
        ));
    }
    answer
}
fn execute_inner(session: &mut Session, line: &str, depth: usize) -> Result<Answer> {
    let line = line.trim().trim_start_matches(">>").trim();
    let head = line
        .split_whitespace()
        .next()
        .unwrap_or_default()
        .to_ascii_lowercase();
    if head == "workflow" {
        let tail = line[head.len()..].trim();
        if tail.is_empty() {
            return Ok(Answer::event("panel", "script"));
        }
        let options = if tail.starts_with("-f ") {
            let args = tokenize(tail)?;
            let path = args.get(1).context("workflow -f 需要脚本文件名")?;
            let raw = session.project_file(path)?;
            let source = std::str::from_utf8(raw).context("请提供 UTF-8 脚本文件")?;
            json!({"source":source,"label":path,"args":args[2..]})
        } else {
            json!({"source":tail,"label":"精修流程"})
        };
        script::workflow_input(&options)?;
        return Ok(Answer::event(
            "engine",
            json!({"action":"workflow","engine":"studio","options":options}),
        ));
    }
    if !matches!(head.as_str(), "def" | "macro" | "alias")
        && (line.contains('\n') || language::delimiter(line).is_some())
    {
        let mut last = Answer::default();
        let mut mutated = false;
        let steps = language::parts(line);
        ensure!(steps.len() <= 500, "每段脚本最多 500 步");
        for (i, item) in steps.iter().enumerate() {
            let collection = crate::quality::Collection::snapshot(&session.state);
            let a = execute(session, item, depth + 1)
                .with_context(|| format!("第 {} 步 {item}", i + 1))?;
            if a.edit {
                mutated = true;
                session.invalidate(&a, collection)?
            }
            if i + 1 < steps.len() {
                ensure!(
                    !matches!(
                        a.kind.as_str(),
                        "engine"
                            | "open"
                            | "export"
                            | "panel"
                            | "client"
                            | "cancel"
                            | "wait"
                            | "schedule"
                    ),
                    "外部计算或文件操作应在脚本最后一步"
                )
            }
            last = a;
        }
        last.edit = mutated;
        last.keep_metrics = true;
        last.keep_map = true;
        return Ok(last);
    }
    let line = language::clean_card(line);
    if let Some(plan) = language::parse(&session.state, line)? {
        let mut a = execute(session, &plan.command, depth + 1)?;
        if a.kind == "message" {
            a.message = format!("{} · {}", plan.action, a.message)
        }
        return Ok(a);
    }
    let expanded = regex::Regex::new(r"\$\{([a-zA-Z_][a-zA-Z0-9_]*)\}")
        .unwrap()
        .replace_all(line, |m: &regex::Captures| {
            session
                .state
                .variables
                .get(&m[1])
                .cloned()
                .unwrap_or_else(|| m[0].to_owned())
        });
    ensure!(expanded.len() < 100000, "变量展开过长");
    let mut expanded = expanded.into_owned();
    if !matches!(head.as_str(), "macro" | "alias" | "def") {
        if let Some(answer) = expression::expression(session, &expanded)? {
            return Ok(answer);
        }
        if let Some(body) = expression::expand(session, &expanded)? {
            expanded = body
        }
    }
    let words = tokenize(&expanded)?;
    let cmd = head.as_str();
    let t0 = words.iter().skip(1).map(String::as_str).collect::<Vec<_>>();
    if matches!(cmd, "do" | "ariadne-do") {
        return crate::engine::ariadne_do::command(&t0);
    }
    if cmd == "@export" {
        return crate::publication::export_set(session, &t0);
    }
    if script::supports(cmd) {
        return script::call(session, cmd, &t0);
    }
    if application::supports(cmd) {
        return application::call(session, cmd, &t0);
    }
    if files::supports(cmd) || cmd.starts_with("file.") || cmd.starts_with("time.") {
        return expression::call(session, cmd, &t0);
    }
    if matches!(cmd, "fcfcreate" | "hklcreate") {
        return io::fcf::command(cmd, &t0);
    }
    if matches!(cmd, "har" | "nosphera2") {
        let mut o = json!({});
        let mut wf = false;
        for a in &t0 {
            let lower = a.to_ascii_lowercase();
            if matches!(lower.as_str(), "iam" | "pyscf") {
                ensure!(!wf, "请只指定一种波函数来源");
                o["mode"] = json!(lower);
                wf = true;
            } else if let Some((key, val)) = a.trim_start_matches('-').split_once('=') {
                match key {
                    "method" | "basis" | "hydrogens" => o[key] = json!(val),
                    "charge" | "multiplicity" | "threads" | "rounds" | "cycles" | "accuracy"
                    | "grid" | "memory_mb" => {
                        o[key] = json!(val.parse::<i64>().context("需要整数")?)
                    }
                    "threshold" | "d_min" => o[key] = json!(number(val)?),
                    _ => bail!("未知 HAR 参数 {key}"),
                }
            } else if matches!(
                suffix(&lower).as_str(),
                "wfn" | "wfx" | "gbw" | "molden" | "fchk"
            ) {
                ensure!(!wf, "请只指定一种波函数来源");
                o["mode"] = json!("wavefunction");
                o["file"] = json!(a);
                wf = true;
            } else if let Some((method, basis)) = a.split_once('/') {
                o["method"] = json!(method);
                o["basis"] = json!(basis);
            } else if let Ok(n) = a.parse::<u64>() {
                o["rounds"] = json!(n)
            } else {
                bail!("har [HF/def2-svp] [轮数] 或 har 文件.wfn 或 har iam")
            }
        }
        return Ok(Answer::event(
            "engine",
            json!({"engine":"nosphera2","action":"har","options":o}),
        ));
    }
    if cmd == "cifcreate_4nosphera2" || cmd == "xyzcluster_4nosphera2" {
        let cif = cmd.starts_with("cif");
        let mut radius = 12.;
        let mut name = if cif { "input.cif" } else { "cluster.xyz" };
        let mut atoms = vec![];
        for &a in &t0 {
            if suffix(a) == if cif { "cif" } else { "xyz" } {
                name = a
            } else if !cif {
                if let Ok(v) = number(a) {
                    radius = v
                } else {
                    atoms.push(a)
                }
            } else {
                bail!("请提供 .cif 输出文件名")
            }
        }
        ensure!(radius > 0. && radius <= 60., "簇半径应在 0–60 Å 之间");
        let s = &session.state;
        let ids = if atoms.is_empty() {
            s.selection.clone()
        } else {
            select::required(s, &atoms)?
        };
        return Ok(Answer::event(
            "export",
            json!({"format":if cif{"har-cif"}else{"cluster-xyz"},"name":name,"sites":ids,"radius":radius}),
        ));
    }
    if matches!(cmd, "faces" | "morph" | "faceangle") {
        return crate::morphology::command(&mut session.state.model, cmd, &t0);
    }
    if matches!(cmd, "lst" | "listing") {
        return io::listing::query(
            session,
            if cmd == "lst" {
                t0.first().copied().unwrap_or("")
            } else {
                ""
            },
            t0.get(usize::from(cmd == "lst")).copied(),
        );
    }
    if cmd == "tsc" {
        if t0.is_empty() {
            let tab = session.state.model.tsc.as_ref();
            return Ok(Answer::data(
                if let Some(t) = tab {
                    format!("{} · {} 个指标", t.name, t.count())
                } else {
                    "使用独立原子散射因子".into()
                },
                tab.map(|t| t.describe()),
            ));
        }
        if t0[0].eq_ignore_ascii_case("off") {
            session.state.model.tsc = None;
            return Ok(Answer::mutation("已停用散射表"));
        }
        if t0[0].eq_ignore_ascii_case("save") {
            let name = t0.get(1).copied().unwrap_or("scatterers.tscb");
            ensure!(
                matches!(suffix(name).as_str(), "tsc" | "tscb"),
                "请选择 .tsc 或 .tscb"
            );
            return Ok(Answer::event(
                "export",
                json!({"format":suffix(name),"name":name}),
            ));
        }
        let (n, b) = session
            .originals
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(t0[0]))
            .context("请附加 .tsc 或 .tscb 文件")?;
        let table = crate::tsc::Table::read(&session.state.model, n, b)?;
        let count = table.count();
        session.state.model.tsc = Some(table);
        return Ok(Answer::mutation(format!("已启用 {n} · {count} 个指标")));
    }
    if cmd == "refhistory" || cmd == "refstats" && t0.as_slice() == ["-history"] {
        return session.history_command(if cmd == "refstats" { &[] } else { &t0 });
    }
    if matches!(cmd, "@update" | "updatejson") {
        return update::command(session, cmd, &t0);
    }
    if cmd.starts_with("sponge.") {
        return sponge::run(session, cmd, &t0);
    }
    if typing::supports(cmd) {
        return typing::run(session, cmd, &t0);
    }
    if cmd == "cifmerge" {
        return crate::publication::merge(session, &t0);
    }
    if matches!(cmd, "cifcheck" | "pubcheck") {
        return Ok(Answer::data(
            "CIF 归档检查",
            crate::publication::summary(session)?,
        ));
    }
    if matches!(
        cmd,
        "cifextract" | "cif2doc" | "cif2tab" | "deposit" | "metacif" | "xf.savesolution"
    ) {
        let format = match cmd {
            "cifextract" if t0.contains(&"-i=metacif") => "metacif",
            "xf.savesolution" => "res",
            _ => cmd,
        };
        let args = t0
            .iter()
            .filter(|x| !x.starts_with('-'))
            .copied()
            .collect::<Vec<_>>();
        let name = args.first().copied().unwrap_or_default();
        let source = t0.iter().find_map(|x| x.strip_prefix("-from="));
        let block = t0.iter().find_map(|x| x.strip_prefix("-dn="));
        return Ok(Answer::event(
            "export",
            json!({"format":format,"name":name,"args":t0,"source":source,"block":block}),
        ));
    }
    if matches!(cmd, "hklbrush" | "hklimport" | "testhklf") {
        return hkl_tools::run(session, cmd, &t0);
    }
    if cmd.starts_with("xf.")
        || cmd.starts_with("ostr.")
        || matches!(
            cmd,
            "lsm"
                | "ssm"
                | "env"
                | "removese"
                | "unsetvar"
                | "isvar"
                | "cif"
                | "filename"
                | "fileext"
                | "title"
                | "crd"
                | "ccrd"
                | "calcabs"
        )
    {
        return expression::call(session, cmd, &t0);
    }
    let s = &mut session.state;
    let t = t0.as_slice();
    let arg = t.first().copied().unwrap_or_default();
    if let Some(expand) = s.macros.get(cmd).or_else(|| s.aliases.get(cmd)) {
        let mut q = expand.clone();
        let alias = s.aliases.contains_key(cmd);
        for (i, value) in t.iter().enumerate().rev() {
            q = q.replace(&format!("\u{24}{}", i + 1), value);
            ensure!(q.len() < 100000, "展开的宏过长")
        }
        if alias && !t.is_empty() {
            q.push(' ');
            q += &t.join(" ")
        }
        return execute(session, &q, depth + 1);
    }
    if io::scoped::scoped(cmd) {
        return restraints::scoped(s, cmd, t);
    }
    if cmd == "bind"
        || cmd == "conn" && !t.is_empty() && s.selection.is_empty()
        || cmd == "free"
            && !matches!(
                arg.to_ascii_lowercase().trim_start_matches('-'),
                "" | "xyz"
                    | "x"
                    | "y"
                    | "z"
                    | "u"
                    | "uiso"
                    | "adp"
                    | "occ"
                    | "occu"
                    | "occupancy"
                    | "sof"
            )
    {
        return restraints::connection(s, cmd, t);
    }
    if matches!(
        cmd,
        "cgls"
            | "defs"
            | "eqiv"
            | "disp"
            | "grid"
            | "laue"
            | "ansc"
            | "ansr"
            | "time"
            | "twst"
            | "xnpd"
            | "stir"
            | "lone"
            | "bede"
            | "prig"
            | "bloc"
            | "rem"
            | "dens"
            | "hope"
            | "wpdb"
            | "ncsy"
    ) {
        return restraints::raw(s, cmd, t);
    }
    match cmd {
        "outliers" | "fitresiduals" => {
            ensure!(
                t.iter().all(|a| matches!(*a, "-calc" | "-sigma")
                    || a.parse::<f64>().is_ok_and(f64::is_finite))
                    && t.iter().filter(|a| a.parse::<f64>().is_ok()).count() <= 1,
                "outliers [最小加权偏差] [-sigma] [-calc]"
            );
            let p = json!({"min_abs":t.iter().find_map(|v|v.parse::<f64>().ok().filter(|a|a.is_finite())).unwrap_or_default(),"calculate":t.contains(&"-calc"),"order":if t.contains(&"-sigma"){"sigma"}else{"weighted"}});
            Ok(Answer::data(
                "逐反射偏差",
                crate::quality::agreement::readout(s, &p)?,
            ))
        }
        "refparams" | "refstats" if cmd == "refparams" || t == ["-params"] => {
            ensure!(t.is_empty() || t == ["-params"], "refparams");
            let mut v = crate::quality::readout(s, false)?;
            ensure!(
                v["metrics"]["fit_parameters"].is_object(),
                "请先运行精修或打开带有参数记录的文件"
            );
            v["view"] = json!("parameters");
            Ok(Answer::data("精修参数与不确定度", v))
        }
        "refcycles" | "convergence" | "refstats" if cmd != "refstats" || t == ["-cycles"] => {
            ensure!(t.is_empty() || t == ["-cycles"], "refcycles");
            ensure!(
                s.model.metrics.trace.is_some(),
                "请先运行精修，或载入相配套的 RES 和 SHELXL 日志"
            );
            let mut v = crate::quality::readout(s, false)?;
            v["view"] = json!("cycles");
            Ok(Answer::data("精修收敛过程", v))
        }
        "refstats" | "refinementstats" | "rint" | "rmerge" | "maxpeak" | "minhole" => {
            ensure!(
                t.iter()
                    .all(|a| matches!(*a, "-calc" | "-shells" | "-groups"))
                    && !(t.contains(&"-shells") && t.contains(&"-groups")),
                "refstats [-calc] [-shells|-groups]"
            );
            let mut v = crate::quality::readout(s, t.contains(&"-calc"))?;
            if t.contains(&"-shells") || t.contains(&"-groups") {
                ensure!(
                    v["stats"]["merge_count"].is_number(),
                    "请先打开含可合并反射的 HKL"
                );
                v["view"] = json!(if t.contains(&"-shells") {
                    "shells"
                } else {
                    "groups"
                });
            }
            Ok(Answer::data("精修结果", v))
        }
        "wght" | "updatewght" | "suggestwght" | "graphsr" | "asr" => {
            crate::weighting::command(s, cmd, t)
        }
        "disorder" | "splitcheck" => {
            let ids = if t.is_empty() && s.selection.is_empty() {
                vec![]
            } else {
                select::required(s, t)?
            };
            let rows = crate::native::disorder::survey(&s.model, s.data().ok(), &ids)?;
            Ok(Answer::data("无序检查 · 主轴和差值密度", rows))
        }
        "setval" => language::setval(s, t),
        "wigl" | "perturb" => perturb::run(s, t),
        "degen" | "sainfo" | "standardise" | "standardize" | "addse" | "delta" | "deltai" => {
            symmetry_tools::run(s, cmd, t)
        }
        "probe" | "scattering" => {
            let change = !arg.is_empty() && number(arg).is_err();
            if change {
                let p = crate::radiation::Probe::from_name(arg)?;
                if t.contains(&"-reset") {
                    s.model.extra.retain(|l| crate::io::shelx::key(l) != "SFAC");
                    s.model.cards.retain(|l| crate::io::shelx::key(l) != "DISP");
                }
                ensure!(
                    p == s.model.probe() || !s.model.nonstandard_sfac(),
                    "已有自定义 SFAC，指定 -reset 可重置"
                );
                p.set(&mut s.model);
                if let Some(w) = t.get(1).filter(|w| !w.starts_with('-')) {
                    s.model.wavelength = number(w)?;
                }
            }
            let x = if change || arg.is_empty() {
                0.
            } else {
                number(arg)?
            };
            ensure!(x >= 0., "s² 必须为非负数");
            Ok(Answer {
                edit: change,
                ..Answer::data("散射参数", crate::radiation::describe(&s.model, x)?)
            })
        }
        "gendisp" => {
            let lines = crate::radiation::generate(&mut s.model, t)?;
            Ok(Answer {
                edit: !lines.is_empty(),
                ..Answer::data(format!("已生成 {} 条散射参数", lines.len()), lines)
            })
        }
        "importmetadata" => {
            let entry = if arg.is_empty() || arg.starts_with('-') {
                session
                    .originals
                    .iter()
                    .find(|(k, _)| matches!(suffix(k).as_str(), "p4p" | "cif" | "mcif" | "mmcif"))
            } else {
                session.originals.get_key_value(arg)
            }
            .context("请从项目中选取 P4P 或 CIF 附件")?;
            let source = io::read(entry.0, &String::from_utf8_lossy(entry.1))?;
            let count = io::instrument::import_metadata(&mut s.model, &source, t.contains(&"-f"))?;
            Ok(Answer::say(format!("已更新 {count} 项实验信息")).remember())
        }
        "testr" | "partialtwin" => {
            let mut opt = json!({});
            for &x in t {
                if let Some(v) = x.strip_prefix("-n=") {
                    opt["max_index"] = json!(v.parse::<i64>()?)
                }
                if let Some(v) = x.strip_prefix("-t=") {
                    opt["index_tolerance"] = json!(number(v)?)
                }
                if let Some(v) = x.strip_prefix("-d=") {
                    opt["tolerance"] = json!(number(v)?)
                }
                if let Some(v) = x.strip_prefix("-min=") {
                    opt["min_overlaps"] = json!(v.parse::<u64>()?)
                }
                if x == "-s" {
                    opt["sigma_only"] = json!(true)
                }
            }
            if cmd == "testr" {
                return Ok(Answer::event(
                    "engine",
                    json!({"engine":"rust","action":"testr","options":opt}),
                ));
            }
            let args = t
                .iter()
                .copied()
                .filter(|x| !x.contains('='))
                .collect::<Vec<_>>();
            ensure!(
                args.len() == 10,
                "partialtwin BASF 矩阵的九个元素 [-t=] [-d=]"
            );
            opt["matrix"] = json!(crate::lattice::rows(M::from_row_slice(&values(
                &args[1..]
            )?)));
            opt["fraction"] = json!(number(args[0])?);
            let d = s.data.clone().context("请载入 HKLF 4 观测")?;
            let data = crate::nonmero::convert(&mut s.model, &d, &opt)?;
            let msg = data.notes.join(" ");
            s.data = Some(Arc::new(data));
            Ok(Answer::mutation(msg))
        }
        "twinsearch" | "testtwin" | "twinscreen" => {
            let tol = t.first().map_or(Ok(0.00001), |v| number(v))?;
            let data = crate::twins::screen(
                &s.model,
                s.data()?,
                &json!({"tolerance":tol}),
                &std::sync::atomic::AtomicBool::new(false),
            )?;
            Ok(Answer::data("孪晶筛查", data))
        }
        "ltest" => {
            let d = s.data()?;
            ensure!(d.format == 4, "请选择 HKLF 4 数据");
            Ok(Answer::data(
                "L 检验",
                crate::twins::l_test(&s.model, &d.usable(&s.model)),
            ))
        }
        "hklf5" | "hklsplit" | "detwin" => {
            let d = s.data()?;
            let data = if cmd == "hklf5" {
                let o = if t.is_empty() {
                    json!({})
                } else {
                    ensure!(t.len() == 9, "hklf5 可指定一个 3 × 3 整格矩阵");
                    json!({"twin_laws":[crate::lattice::rows(M::from_row_slice(&values(t)?))]})
                };
                crate::twins::overlap(&s.model, d, &o)?
            } else if d.format == 4 {
                ensure!(cmd == "detwin", "hklsplit 需要 HKLF 5 数据");
                crate::twins::detwin_pairs(&s.model, d)?
            } else {
                crate::twins::separate(
                    &s.model,
                    d,
                    t.first().map_or(Ok(1), |x| x.parse::<usize>())?,
                    cmd == "detwin",
                )?
            };
            let note = data.notes.join(" ");
            s.model.hklf = format!("HKLF {}", data.format);
            s.model.cards.retain(|l| {
                io::shelx::key(l) != "TWIN" && (data.format == 5 || io::shelx::key(l) != "BASF")
            });
            s.data = Some(Arc::new(data));
            s.fcf = None;
            Ok(Answer::mutation(note))
        }
        "absences" | "testabsences" => {
            let group = t
                .iter()
                .filter(|x| !x.starts_with("-s="))
                .copied()
                .collect::<Vec<_>>()
                .join(" ");
            let threshold = t
                .iter()
                .find_map(|x| x.strip_prefix("-s="))
                .map_or(Ok(3.), number)?;
            let result = crate::symmetry::exceptions(
                &s.model,
                s.data()?,
                if group.is_empty() {
                    &s.model.group
                } else {
                    &group
                },
                threshold,
            )?;
            Ok(Answer::data("系统消光例外", result))
        }
        "sge" | "suggestsgandcontent" => {
            let mut options = json!({});
            if let Some(x) = t.iter().find_map(|x| x.strip_prefix("-e=")) {
                options["tolerance"] = json!(number(x)?);
            }
            if !arg.is_empty() && !arg.starts_with('-') {
                options["groups"] = json!(arg.split(';').collect::<Vec<_>>())
            }
            let mut result = crate::symmetry::rank(
                &s.model,
                s.data()?,
                &options,
                &std::sync::atomic::AtomicBool::new(false),
            )?;
            if cmd == "suggestsgandcontent" {
                result["composition"] = analyze::composition(&s.model);
                if let Ok(val) = crate::scattering::wilson(&s.model, s.data()?) {
                    result["wilson"] = val
                }
            }
            Ok(Answer::data("空间群筛选", result))
        }
        "network" | "fragments" | "polymeric" => {
            let list = crate::network::unique_components(&s.model)?;
            Ok(Answer::data(format!("{} 个独立片段", list.len()), list))
        }
        "sel" | "select" => select_items(s, t),
        "deselect" | "unsel" => select_items(s, &[]),
        "name" | "rename" | "element" | "type" | "editatom" | "atom" | "addatom" | "new"
        | "move" | "translate" | "xyz" | "shift" | "anis" | "aniso" | "isot" | "iso" | "fix"
        | "free" | "occu" | "occupancy" | "uiso" | "setcharge" | "bondorder" | "kill"
        | "delete" | "del" | "delatom" | "clean" | "addbond" | "delbond" | "bond+" | "bond-"
        | "conn" | "split" | "part" | "resi" | "fvar" | "sort" | "fixunit" | "sfac" | "unit" => {
            edit_atoms::run(s, cmd, t)
        }
        "hadd" | "addh" | "delh" | "remh" => hydrogen::run(s, cmd, t),
        "describe" | "fixhl" | "refinehdist" | "himp" | "updateafix" => {
            hgroup::run(session, cmd, t)
        }
        "radp" | "rigid" | "samegroup" | "dfix" | "dang" | "chiv" | "tria" | "simu" | "delu"
        | "rigu" | "isor" | "sadi" | "same" | "afix" | "hfix" | "eadp" | "exyz" | "sump"
        | "rrings" | "constrain" | "restrain" | "flat" | "conf" | "mpla" | "bond" | "rtab"
        | "shel" | "ls" | "l.s." | "temp" | "size" | "twin" | "basf" | "list" | "acta" | "plan"
        | "merg" | "exti" | "bump" | "swat" | "abin" | "fmap" | "damp" | "more" | "spec"
        | "neut" | "hklf" | "instructions" | "lstins" | "delins" | "addins" => {
            restraints::run(s, cmd, t)
        }
        "adpaxes" | "adprings" | "finish" | "bondcolor" | "cell" | "hydrogen" | "hydrogens"
        | "h" | "q" | "qpeaks" | "peaks" | "axes" | "basis" | "bonds" | "hlinks" | "pers"
        | "perspective" | "proj" | "stereo" | "poly" | "polyhedra" | "labels" | "label"
        | "showp" | "show" | "hide" | "isolate" | "maskview" | "style" | "ads" | "sfil"
        | "telp" | "sticks" | "lines" | "ball" | "wire" | "ortep" | "spacefill" | "arad"
        | "brad" | "azoom" | "qpeakscale" | "setfont" | "qual" | "grad" | "bg" | "background"
        | "swapbg" | "editmaterial" | "color" | "colour" | "zoom" | "matr" | "along" | "view"
        | "rota" | "rotate" | "direction" | "center" | "centre" | "focus" | "fitview" | "asu"
        | "trim" | "pack" | "grow" | "shell" | "sgen" | "mode" | "clear" | "reset" | "default" => {
            super::view::run(s, cmd, t)
        }
        "rsa" | "chirality" => crate::stereo::analyse(s, t),
        "restcheck" | "restraints" => {
            ensure!(t.is_empty(), "restcheck 检查当前模型的限制残差");
            let q = crate::native::restraint::inspect(&s.model)?;
            Ok(Answer::data(format!("限制检查 · {} 行残差", q["rows"]), q))
        }
        "calcvars" => crate::measure::run(s, t),
        "tolman" | "vbur" | "buried" | "tls" | "info" | "atominfo" | "adpinfo" | "msdsview"
        | "sginfo" | "lstsymm" | "check" | "validate" | "analysemodel" | "molinfo" | "calcmass"
        | "calcchn" | "fitchn" | "calcvol" | "lowdin" | "d2cg" | "formula" | "composition"
        | "stat" | "bang" | "geometry" | "contact" | "contacts" | "envi" | "coordination"
        | "hbond" | "hbonds" | "htab" | "pipi" | "pisig" | "rings" | "dist" | "distance"
        | "measure" | "angle" | "torsion" | "dihedral" | "mpln" | "plane" | "line" | "scalen"
        | "cent" | "centroid" | "pim" | "hklstat" | "reflections" | "calcr" | "factors"
        | "wilson" | "powder" | "pxrd" | "graphpd" => analyze::run(s, cmd, t),
        "push" | "testsymm" | "findsymm" | "symmetrize" | "niggli" | "reducecell" | "primitive"
        | "p1" | "supercell" | "reindex" | "transform" | "sg" | "changesg" | "sgs" | "cellset"
        | "origin" | "inv" | "wrap" | "compaq" | "fuse" | "match" | "fit" | "align"
        | "ofiledel" | "ofiledelete" | "ofileswap" | "adopt" => transform::run(s, cmd, t),
        "maskinfo" | "maskcontent" => {
            let q = s
                .mask
                .as_mut()
                .context("暂无掩膜积分记录。运行 mask 或打开包含空隙表的 CIF")?;
            if cmd == "maskcontent" {
                ensure!(t.len() >= 2, "maskcontent 空隙编号 归属，? 表示待定");
                Arc::make_mut(q).assign(arg.parse()?, &t[1..].join(" "))?;
            }
            let a = Answer::data("溶剂掩膜记录", q.describe(&s.model, s.fab.is_some()));
            Ok(if cmd == "maskcontent" {
                a.remember()
            } else {
                a
            })
        }
        "voide" => void_electrons(session, t),
        "map" | "calcfourier" | "calcpatt" | "patterson" | "calcvoid" | "calcsolv" | "voids"
        | "void" | "mask" | "squeeze" | "qadd" => maps(session, cmd, t),
        "omit" | "unomit" | "hkledit" | "edithkl" | "hklexclude" | "excludehkl" | "hklappend"
        | "appendhkl" | "hklmerge" => hkl(s, cmd, t),
        "save" | "load" if matches!(arg, "view" | "style" | "scene") => {
            let key = t.get(1).unwrap_or(&"default").to_string();
            if cmd == "save" {
                let mut view = s.view.clone();
                view.overlays.clear();
                s.saved_views.insert(key.clone(), view);
            } else {
                let mut view = s.saved_views.get(&key).context("没有该视图")?.clone();
                view.overlays = s.view.overlays.clone();
                s.view = view
            }
            Ok(Answer::say(format!("视图 {key}")).remember())
        }
        "mergefrag" => fragments::merge(s, t),
        "fitmove" | "fitgroup" => fragments::pose(s, cmd, t),
        "importfrag" => {
            let files = t
                .iter()
                .filter(|x| !x.starts_with('-'))
                .copied()
                .collect::<Vec<_>>();
            ensure!(files.len() <= 1, "ImportFrag 每次只导入一个片段");
            let flags = t
                .iter()
                .filter(|x| x.starts_with('-'))
                .copied()
                .collect::<Vec<_>>();
            Ok(Answer::event(
                "open",
                json!({"mode":"importfrag","name":files.first().copied().unwrap_or(""),"options":flags}),
            ))
        }
        "open" | "reap" | "@reap" | "load" | "overlay" | "attach" | "reload" => {
            Ok(Answer::event("open", json!({"mode":cmd,"name":arg})))
        }
        "file" | "save" | "export" | "pict" | "picta" | "pictpr" | "picts" | "pictps" | "svg"
        | "report" | "table" | "cifcreate" => Ok(Answer::event(
            "export",
            json!({"format":cmd,"name":arg,"args":t}),
        )),
        "guest" | "n2o" => {
            let mut o = json!({});
            let positional = t
                .iter()
                .filter(|x| !x.starts_with("-m="))
                .copied()
                .collect::<Vec<_>>();
            if !positional.is_empty() {
                ensure!(
                    matches!(positional.len(), 6 | 7),
                    "guest [x y z dx dy dz [Uiso]] [-m=dual|free|plus|minus]"
                );
                let nums = values(&positional)?;
                o["pose"] = json!({"centre":&nums[..3],"axis":&nums[3..6],"u_iso":nums.get(6).copied().unwrap_or(0.13)});
            }
            if let Some(mode) = t.iter().find_map(|x| x.strip_prefix("-m=")) {
                o["decision"] = json!(mode)
            }
            Ok(Answer::event(
                "engine",
                json!({"engine":"ariadne-pro","action":"guest","options":o}),
            ))
        }
        "solve" | "twin-solve" | "twins" | "refine" | "autosolve" | "joint-refine" | "absolute"
        | "symmetry" | "platon" | "olex2c" | "engine" => {
            let (action, engine) = match cmd {
                "olex2c" => ("reference", "olex2c"),
                "platon" => ("check", "platon"),
                "engine" => (*t.get(1).context("engine 引擎名 操作名")?, arg),
                _ => (
                    cmd,
                    t.iter()
                        .find(|x| number(x).is_err() && !x.starts_with('-'))
                        .copied()
                        .unwrap_or("default"),
                ),
            };
            let engine = if matches!(cmd, "engine" | "olex2c") {
                engine
            } else {
                match engine.to_ascii_lowercase().as_str() {
                    "ariadne-pro" | "ariadnepro" | "pro" => "ariadne-pro",
                    "ariadne"
                        if t.windows(2).any(|p| {
                            p[0].eq_ignore_ascii_case("ariadne") && p[1].eq_ignore_ascii_case("pro")
                        }) =>
                    {
                        "ariadne-pro"
                    }
                    "ariadne"
                        if t.windows(2).any(|p| {
                            p[0].eq_ignore_ascii_case("ariadne") && p[1].eq_ignore_ascii_case("do")
                        }) =>
                    {
                        "ariadne-do"
                    }
                    "do" | "ariadne-do" | "ariadnedo" => "ariadne-do",
                    "rust" => "rust",
                    "shelxl" => "shelxl",
                    "shelxt" => "shelxt",
                    "shelxs" => "shelxs",
                    _ => engine,
                }
            };
            if engine == "ariadne-do" && matches!(cmd, "refine" | "joint-refine") {
                let args = std::iter::once(cmd)
                    .chain(t.iter().copied().filter(|x| {
                        !matches!(
                            x.to_ascii_lowercase().as_str(),
                            "do" | "ariadne-do" | "ariadnedo" | "ariadne"
                        )
                    }))
                    .collect::<Vec<_>>();
                return crate::engine::ariadne_do::command(&args);
            }
            if matches!(cmd, "refine" | "joint-refine") {
                let mut rounds = t.iter().filter(|x| number(x).is_ok());
                if let Some(v) = rounds.next() {
                    ensure!(
                        v.parse::<u64>().is_ok_and(|n| n <= 500) && rounds.next().is_none(),
                        "精修轮数须为 0 至 500 的一个整数"
                    );
                }
            }
            let options = if cmd == "engine" {
                let opts = t.get(2..).unwrap_or_default().join(" ");
                if opts.is_empty() {
                    json!({})
                } else {
                    let o: Value =
                        serde_json::from_str(&opts).context("扩展参数请提供 JSON 对象")?;
                    ensure!(o.is_object(), "扩展参数请提供 JSON 对象");
                    o
                }
            } else if cmd == "olex2c" {
                json!({"command":t.join(" ")})
            } else if action == "autosolve" && matches!(engine, "default" | "ariadne-pro") {
                let p1 = t.contains(&"-p1");
                json!({"cycles":t.iter().find_map(|x|x.parse::<u64>().ok()).unwrap_or(if p1{200}else{12}),"workflow":if p1{"p1"}else{"studio-pro"}})
            } else {
                json!({"cycles":t.iter().find_map(|x|x.parse::<u64>().ok()).unwrap_or(12),"same_phase":t.contains(&"-same")})
            };
            let mut options = options;
            if cmd != "engine" && action == "refine" {
                if t.contains(&"-shelx") {
                    options["merge_method"] = json!("shelx")
                }
                if t.contains(&"-variance") {
                    options["merge_method"] = json!("variance")
                }
                if t.contains(&"-u") {
                    options["merge"] = json!(false)
                }
            }
            Ok(Answer::event(
                "engine",
                json!({"engine":engine,"action":action,"options":options}),
            ))
        }
        "hklview" | "reciprocal" => Ok(Answer::event("workspace", "reciprocal")),
        "structure" | "density" => Ok(Answer::event("workspace", cmd)),
        "edit" | "editins" | "editres" => Ok(Answer::event("panel", "editor")),
        "history" | "undo" | "redo" => Ok(Answer::data("操作历史", &session.history)),
        "def" | "macro" | "alias" => {
            ensure!(
                t.len() >= 2 && arg.chars().all(|c| c.is_ascii_alphanumeric() || c == '_'),
                "macro 名称 命令序列"
            );
            let key = arg.to_ascii_lowercase();
            let map = if cmd == "alias" {
                &mut s.aliases
            } else {
                &mut s.macros
            };
            map.insert(key, t[1..].join(" "));
            Ok(Answer::say(format!("已定义 {arg}")).remember())
        }
        "undef" | "unalias" => {
            s.macros.remove(arg);
            s.aliases.remove(arg);
            Ok(Answer::say("已移除定义").remember())
        }
        "lstmacro" | "macros" => Ok(Answer::data(
            "用户宏",
            json!({"macros":s.macros,"aliases":s.aliases}),
        )),
        "setvar" => {
            ensure!(t.len() > 1, "setvar 名称 值");
            s.variables.insert(arg.into(), t[1..].join(" "));
            Ok(Answer::say("变量已更新").remember())
        }
        "echo" | "getvar" => Ok(Answer::say(
            s.variables.get(arg).cloned().unwrap_or_else(|| t.join(" ")),
        )),
        "help" | "?" | "lstmac" | "lstfun" | "commands" => {
            Ok(Answer::event("help", catalogue::search(&t.join(" "))))
        }
        "stop" | "abort" => Ok(Answer::event("cancel", ())),
        _ => bail!("未识别命令 {cmd}。输入 help 搜索可用命令"),
    }
}
