//! Project-local command files. Every step runs through the ordinary
//! command interpreter and can be rolled back as one edit.
use super::*;
use expression::value;

#[derive(Default, Clone, Debug)]
pub struct Runtime {
    pub(crate) steps: usize,
    pub(crate) depth: usize,
    pub last_error: String,
    pub(crate) progress_hidden: bool,
    pub args: Vec<String>,
    pub plugins: BTreeSet<String>,
    pub instance: String,
    pub config: String,
    pub shared: String,
    pub times: Vec<(String, u128)>,
    pub log_name: String,
    pub log: Vec<String>,
    pub pending: Vec<String>,
}
#[derive(Default, Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct Preferences {
    pub options: BTreeMap<String, String>,
    pub silent: bool,
    pub log_level: String,
    pub profiling: bool,
    pub verbose: bool,
    pub auto_flush: bool,
    pub callbacks: BTreeMap<String, Vec<String>>,
}
impl Preferences {
    pub(super) fn validate(&self) -> Result<()> {
        ensure!(
            self.options.len() <= 512
                && self
                    .options
                    .iter()
                    .all(|(k, v)| valid_key(k) && v.len() <= 8192),
            "脚本选项过多或名称无效"
        );
        ensure!(
            self.callbacks.len() <= 128
                && self
                    .callbacks
                    .iter()
                    .all(|(k, v)| valid_key(k) && v.len() <= 128 && v.iter().all(|n| valid_key(n))),
            "回调名称无效或数量过多"
        );
        Ok(())
    }
}
fn valid_key(k: &str) -> bool {
    !k.is_empty()
        && k.len() <= 160
        && k.chars()
            .all(|c| c.is_alphanumeric() || matches!(c, '_' | '.' | '-'))
}

pub fn lines(source: &str) -> Result<Vec<(usize, String)>> {
    ensure!(
        !source.contains('\0') && source.len() <= 1_000_000,
        "脚本需要 UTF-8 纯文本，至多 1 MB"
    );
    let mut result = vec![];
    let mut line = String::new();
    let mut start = 0;
    for (i, row) in source.trim_start_matches('\u{feff}').lines().enumerate() {
        let row = row.trim();
        if row.is_empty() || row.starts_with('#') || row.starts_with("//") {
            continue;
        }
        if line.is_empty() {
            start = i + 1
        } else {
            line.push(' ')
        }
        line.push_str(row);
        ensure!(line.len() < 100_000, "第 {start} 行过长");
        let trimmed = language::clean_card(&line);
        let first = trimmed
            .split_whitespace()
            .next()
            .unwrap_or("")
            .to_ascii_uppercase();
        if trimmed.ends_with('=')
            && first != "REM"
            && io::shelx::CARDS
                .split_whitespace()
                .any(|k| k == io::shelx::key(&first))
        {
            line.truncate(trimmed.len() - 1);
            continue;
        }
        if let Some(prefix) = line.strip_suffix('\\') {
            line.truncate(prefix.len());
            continue;
        }
        result.push((start, std::mem::take(&mut line)));
        ensure!(result.len() <= 500, "每份脚本最多 500 条逻辑行");
    }
    ensure!(line.is_empty(), "第 {start} 行缺少续行");
    ensure!(!result.is_empty(), "脚本为空");
    Ok(result)
}

fn resolve_args(line: &str, args: &[&str]) -> Result<String> {
    if args.is_empty() {
        return Ok(line.into());
    }
    let mut out = String::with_capacity(line.len());
    let mut p = 0;
    for (at, _) in line.match_indices('$') {
        if at < p {
            continue;
        }
        let rest = &line[at + 1..];
        let n = rest.bytes().take_while(u8::is_ascii_digit).count();
        if n == 0 {
            continue;
        }
        let Ok(index) = rest[..n].parse::<usize>() else {
            continue;
        };
        ensure!(index > 0 && index <= args.len(), "脚本缺少参数 ${index}");
        out.push_str(&line[p..at]);
        out.push_str(args[index - 1]);
        p = at + 1 + n;
        ensure!(out.len() < 100_000, "脚本参数展开过长");
    }
    out.push_str(&line[p..]);
    Ok(out)
}
pub(crate) fn local(a: &Answer) -> bool {
    matches!(
        a.kind.as_str(),
        "result" | "message" | "selection" | "map" | "overlay" | "help" | "copy-result"
    )
}
fn recipe(source: &str, args: &[&str]) -> Result<Vec<(usize, String)>> {
    let mut result = vec![];
    for (number, step) in lines(source)? {
        let line = resolve_args(&step, args)?;
        let head = line
            .split_whitespace()
            .next()
            .unwrap_or_default()
            .to_ascii_lowercase();
        if matches!(head.as_str(), "macro" | "alias" | "def") {
            result.push((number, line))
        } else {
            result.extend(
                language::parts(&line)
                    .into_iter()
                    .map(|line| (number, line.to_owned())),
            )
        }
        ensure!(result.len() <= 500, "计算脚本最多 500 步");
    }
    ensure!(!result.is_empty(), "脚本中没有命令");
    Ok(result)
}
pub(crate) fn workflow_input(p: &Value) -> Result<Vec<(usize, String)>> {
    let (contents, args, _) = arguments(p)?;
    recipe(contents, &args)
}
pub(crate) fn report_line(number: usize, line: &str, a: &Answer) -> Value {
    let mut row = json!({"number":number,"line":line,"changed":a.edit,"message":a.message.chars().take(1600).collect::<String>()});
    match a.payload["kind"].as_str() {
        Some("refinement-summary") => {
            row["metrics"] = a.payload["metrics"].clone();
            if let Some(m) = row["metrics"].as_object_mut() {
                m.remove("trace");
                m.remove("fit_parameters");
            }
        }
        Some("refinement-residuals") => row["selected"] = a.payload["selected"].clone(),
        _ => (),
    }
    row
}
pub fn execute(s: &mut Session, source: &str, args: &[&str]) -> Result<Answer> {
    inspect(s, source, args, false)
}
fn inspect(s: &mut Session, source: &str, args: &[&str], allow_jobs: bool) -> Result<Answer> {
    let input = if allow_jobs {
        recipe(source, args)?
    } else {
        lines(source)?
    };
    let before = s.state.selection.clone();
    let old_cards = s.state.model.cards.clone();
    let mut values = Vec::with_capacity(input.len());
    let mut changed = false;
    let mut deferred = false;
    for (number, step) in input {
        let line = if allow_jobs {
            step
        } else {
            resolve_args(&step, args)?
        };
        if deferred {
            values.push(json!({"number":number,"line":line,"deferred":true,"message":"等待前一步的计算结果"}));
            continue;
        }
        ensure!(
            !matches!(
                line.to_ascii_lowercase().as_str(),
                "undo" | "un" | "redo" | "ctrl+z"
            ),
            "第 {number} 行 · 撤销操作请单独执行"
        );
        let collection = crate::quality::Collection::snapshot(&s.state);
        let a =
            commands::execute(s, &line, 0).with_context(|| format!("第 {number} 行 · {line}"))?;
        if allow_jobs && a.kind == "engine" {
            ensure!(
                a.payload["action"] != "workflow",
                "请直接在脚本中填写计算步骤"
            );
            values.push(json!({"number":number,"line":line,"deferred":true,"run":a.payload,"message":"在结构副本中执行计算"}));
            deferred = true;
            continue;
        }
        ensure!(
            local(&a),
            "第 {number} 行 · 请在脚本外单独执行计算、窗口或外部文件操作"
        );
        if a.edit {
            s.invalidate(&a, collection)
                .with_context(|| format!("第 {number} 行 · {line}"))?;
            s.state
                .validate()
                .with_context(|| format!("第 {number} 行 · {line}"))?;
            changed = true
        }
        values.push(report_line(number, &line, &a));
    }
    let m = &s.state.model;
    changed |= before != s.state.selection;
    let added = m
        .cards
        .iter()
        .filter(|c| !old_cards.contains(c))
        .collect::<Vec<_>>();
    let removed = old_cards
        .iter()
        .filter(|c| !m.cards.contains(c))
        .collect::<Vec<_>>();
    let out = Answer::data(
        format!("已完成 {} 步", values.len()),
        json!({"kind":"script-report","deferred":deferred,"added":added,"removed":removed,"lines":values,"edited":changed,
        "selection":s.state.key_list(&s.state.selection),"sites":m.atoms.iter().filter(|v|!v.is_q()).count(),
        "folder":s.state.workspace.cwd}),
    );
    Ok(if changed { out.remember() } else { out })
}
fn execute_file(s: &mut Session, name: &str, t: &[&str]) -> Result<Answer> {
    let bytes = s.project_file(name)?.clone();
    let src = std::str::from_utf8(&bytes).context("请用 UTF-8 编码保存命令文件")?;
    execute(s, src, t).with_context(|| format!("脚本 {name}"))
}
pub fn supports(key: &str) -> bool {
    matches!(
        key,
        "run"
            | "process"
            | "script"
            | "user"
            | "flush"
            | "silent"
            | "refresh"
            | "quit"
            | "@close"
            | "lasterror"
            | "loglevel"
            | "callback"
            | "on"
            | "off"
            | "profiledata"
            | "setolex2refinementlistener"
            | "setolex2refinementinterrupt"
            | "refprogress"
            | "wait"
            | "waitfor"
    )
}
pub fn call(s: &mut Session, key: &str, t: &[&str]) -> Result<Answer> {
    let a = t.first().copied().unwrap_or_default();
    let b = t.get(1).copied().unwrap_or_default();
    match key {
        "setolex2refinementlistener" => {
            ensure!(t.len() <= 1, "SetOlex2RefinementListener(on/off)");
            if t.is_empty() {
                return Ok(value(!s.runtime.progress_hidden));
            }
            let enabled = boolean(a)?;
            s.runtime.progress_hidden = !enabled;
            Ok(Answer::say(if enabled {
                "已开启精修进度"
            } else {
                "已隐藏计算中的精修指标"
            }))
        }
        "setolex2refinementinterrupt" => {
            ensure!(t.len() <= 1, "SetOlex2RefinementInterrupt([on/off])");
            if t.is_empty() || boolean(a)? {
                return Ok(Answer::event("cancel", json!({"refinement":true})));
            }
            Ok(Answer::say("继续当前精修"))
        }
        "refprogress" => {
            ensure!(t.is_empty(), "refprogress");
            Ok(Answer::event("panel", "jobs"))
        }
        "wait" => {
            let args = t
                .iter()
                .filter(|&&s| !s.eq_ignore_ascii_case("-r"))
                .collect::<Vec<_>>();
            ensure!(args.len() == 1, "wait 毫秒数 [-r]");
            let ms = args[0].parse::<u32>().context("等待时间须为非负的毫秒数")?;
            ensure!(ms <= i32::MAX as u32, "等待时间超出范围");
            Ok(Answer::event("wait", json!({"ms":ms})))
        }
        "waitfor" => {
            ensure!(t.len() == 1, "waitfor process 或 waitfor 任务编号");
            let target = a.to_ascii_lowercase();
            ensure!(
                matches!(
                    target.as_str(),
                    "process" | "refine" | "rota" | "fade" | "xfader"
                ) || target.len() == 32 && target.bytes().all(|b| b.is_ascii_hexdigit()),
                "请指定 process、refine、rota、fade、xfader 或一个任务编号"
            );
            Ok(Answer::event("wait", json!({"target":target})))
        }
        "run" | "process" => {
            ensure!(!a.is_empty(), "{key} 需要命令或表达式");
            if key == "run"
                && s.project_file(a).is_ok()
                && matches!(suffix(a).as_str(), "oxm" | "mac" | "txt" | "ascr" | "olx")
            {
                return execute_file(s, a, &t[1..]);
            }
            let body = t.join(" ");
            if key == "process" {
                ensure!(
                    body.contains('(') && body.ends_with(')'),
                    "Process 需要一个函数表达式"
                )
            }
            commands::execute(s, &body, 0)
        }
        "script" => {
            if t.is_empty() {
                return Ok(Answer::event("panel", "script"));
            }
            execute_file(s, a, &t[1..])
        }
        "user" => files::run(
            s,
            if t.is_empty() {
                "file.curdir"
            } else {
                "file.chdir"
            },
            t,
        ),
        "silent" | "loglevel" => {
            ensure!(t.len() <= 1, "{key} 至多接受一个参数");
            let pref = &mut s.state.preferences;
            if key == "silent" {
                if t.is_empty() {
                    return Ok(value(pref.silent));
                }
                pref.silent = boolean(a)?;
                Ok(value(pref.silent).remember())
            } else {
                if t.is_empty() {
                    return Ok(value(&pref.log_level));
                }
                let code = a.to_ascii_lowercase();
                ensure!(
                    matches!(code.as_str(), "" | "m" | "f" | "mf" | "fm" | "off"),
                    "LogLevel 选 m、f、mf 或 off"
                );
                pref.log_level = if code == "off" { String::new() } else { code };
                Ok(value(&pref.log_level).remember())
            }
        }
        "lasterror" => {
            ensure!(t.is_empty(), "LastError()");
            Ok(value(&s.runtime.last_error))
        }
        "profiledata" => {
            ensure!(t.is_empty(), "ProfileData()");
            Ok(value(&s.runtime.times))
        }
        "flush" => {
            ensure!(t.len() <= 2, "flush [history|output|profile] [文件名]");
            let kind = a.to_ascii_lowercase();
            s.runtime.flush();
            let (default, buffer) = match kind.as_str() {
                "history" => (
                    "history.oxm",
                    s.history
                        .iter()
                        .map(|t| t.command.clone())
                        .collect::<Vec<_>>()
                        .join("\n"),
                ),
                "" | "log" | "output" => (
                    "output.txt",
                    s.runtime
                        .log
                        .iter()
                        .chain(&s.runtime.pending)
                        .cloned()
                        .collect::<Vec<_>>()
                        .join("\n"),
                ),
                "profile" => (
                    "timings.tsv",
                    s.runtime
                        .times
                        .iter()
                        .map(|(cmd, t)| format!("{cmd}\t{t}"))
                        .collect::<Vec<_>>()
                        .join("\n"),
                ),
                _ => bail!("flush [history|output|profile] [文件名]"),
            };
            let path = s.write_product(
                if b.is_empty() { default } else { b },
                Arc::new((buffer + "\n").into_bytes()),
            )?;
            if matches!(kind.as_str(), "" | "output" | "log") {
                s.runtime.log_name = path.clone()
            }
            Ok(Answer::data(format!("已保存 {path}"), json!({"path":path})).remember())
        }
        "refresh" | "quit" | "@close" => {
            ensure!(t.is_empty(), "{key} 不带参数");
            Ok(Answer::event(
                "client",
                match key {
                    "@close" => "close-project",
                    other => other,
                },
            ))
        }
        "on" | "off" => {
            let event = a.to_ascii_lowercase();
            let name = b.to_ascii_lowercase();
            ensure!(valid_key(&event) && t.len() <= 2, "{key} 事件名 宏名");
            if key == "on" {
                ensure!(
                    s.state.macros.contains_key(&name) || s.state.aliases.contains_key(&name),
                    "请先定义宏 {b}"
                );
                let list = s
                    .state
                    .preferences
                    .callbacks
                    .entry(event.clone())
                    .or_default();
                if !list.contains(&name) {
                    list.push(name)
                }
            } else if name.is_empty() {
                s.state.preferences.callbacks.remove(&event);
            } else if let Some(list) = s.state.preferences.callbacks.get_mut(&event) {
                list.retain(|n| n != &name)
            }
            Ok(value(s.state.preferences.callbacks.get(&event)).remember())
        }
        "callback" => {
            if t.is_empty() {
                return Ok(value(&s.state.preferences.callbacks));
            }
            let event = a.to_ascii_lowercase();
            let macros = s
                .state
                .preferences
                .callbacks
                .get(&event)
                .cloned()
                .unwrap_or_default();
            ensure!(
                !macros.is_empty(),
                "事件 {a} 还没有回调。用 on {a} 宏名 注册"
            );
            let mut changed = false;
            let mut replies = vec![];
            for name in macros {
                let def = s
                    .state
                    .macros
                    .get(&name)
                    .or_else(|| s.state.aliases.get(&name))
                    .context("回调引用的用户宏已移除")?;
                let body = resolve_args(def, &t[1..])?;
                let collection = crate::quality::Collection::snapshot(&s.state);
                let answer = commands::execute(s, &body, 0)?;
                ensure!(local(&answer), "回调仅接受当前项目内的命令");
                if answer.edit {
                    changed = true;
                    s.invalidate(&answer, collection)?
                }
                replies.push(json!({"macro":name,"reply":answer}));
            }
            let a = Answer::data(format!("已调用 {} 个回调", replies.len()), replies);
            Ok(if changed { a.remember() } else { a })
        }
        _ => bail!("无法识别 {key}"),
    }
}
pub fn boolean(word: &str) -> Result<bool> {
    match word.to_ascii_lowercase().as_str() {
        "on" | "true" | "yes" | "1" => Ok(true),
        "off" | "false" | "no" | "0" => Ok(false),
        _ => bail!("请选择 on 或 off"),
    }
}

impl Runtime {
    pub(crate) fn flush(&mut self) {
        self.log.append(&mut self.pending);
        if self.log.len() > 2000 {
            self.log.drain(0..self.log.len() - 2000);
        }
    }
    pub(crate) fn record(&mut self, command: &str, message: &str, prefs: &Preferences) {
        let entry = if prefs.verbose {
            format!("{}\t{}\t{}", time::now(), command, message)
        } else {
            format!("{command}\t{message}")
        };
        self.pending.push(entry.chars().take(1640).collect());
        if prefs.auto_flush || self.pending.len() >= 100 {
            self.flush()
        }
    }
}

fn arguments(p: &Value) -> Result<(&str, Vec<&str>, &str)> {
    let contents = p["source"].as_str().context("请提供脚本文本 source")?;
    let args = if p["args"].is_null() {
        Vec::new()
    } else {
        let args = p["args"].as_array().context("脚本参数应为字符串数组")?;
        ensure!(args.len() <= 128, "参数过多");
        args.iter()
            .map(|v| v.as_str().context("脚本参数应为字符串"))
            .collect::<Result<Vec<_>>>()?
    };
    let name = p["label"].as_str().unwrap_or("脚本");
    ensure!(
        name.len() <= 200 && !name.contains(['\r', '\n']),
        "脚本标题无效"
    );
    Ok((contents, args, name))
}
pub fn request(s: &mut Session, p: &Value) -> Result<Answer> {
    let (contents, args, name) = arguments(p)?;
    if p["dry_run"] == true && p["allow_jobs"] == true {
        // If there is no queued engine call, keep the original macro/line
        // boundaries so that preview and commit use identical transactions.
        let mut copy = s.clone();
        let plan = copy.transaction(name, |s| inspect(s, contents, &args, true))?;
        if plan.payload["deferred"] == true {
            *s = copy;
            return Ok(plan);
        }
    }
    s.transaction(name, |s| execute(s, contents, &args))
}
pub fn save(s: &mut Session, p: &Value) -> Result<Answer> {
    let name = crate::service::text(p, "path")?;
    let source = crate::service::text(p, "source")?;
    ensure!(
        matches!(
            suffix(name).as_str(),
            "oxm" | "ascr" | "mac" | "olx" | "txt"
        ) && source.len() <= 1_000_000
            && !source.contains('\0'),
        "请选择 .oxm、.mac、.olx、.ascr 或 .txt 文件，至多 1 MB"
    );
    s.transaction(&format!("save {name}"), |s| {
        let path = s.write_product(name, Arc::new(source.as_bytes().to_vec()))?;
        Ok(Answer::data(format!("已保存脚本 {path}"), json!({"path":path})).remember())
    })
}
