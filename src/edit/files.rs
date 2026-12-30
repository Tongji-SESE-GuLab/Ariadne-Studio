//! Project-local storage for script products. All path resolution stays inside
//! the project. Original inputs never become write targets, even via aliases.
use super::expression::value;
use super::*;
use regex::{RegexSet, RegexSetBuilder};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Entry {
    pub modified: i64,
    #[serde(skip)]
    pub bytes: Arc<Vec<u8>>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Workspace {
    pub cwd: String,
    pub folders: BTreeSet<String>,
    pub files: BTreeMap<String, Entry>,
}
impl Default for Workspace {
    fn default() -> Self {
        Self {
            cwd: "/".into(),
            folders: BTreeSet::from(["/".into()]),
            files: BTreeMap::new(),
        }
    }
}
fn parent(path: &str) -> &str {
    path.rsplit_once('/')
        .map(|p| p.0)
        .filter(|s| !s.is_empty())
        .unwrap_or("/")
}
fn leaf(path: &str) -> &str {
    path.rsplit('/').next().unwrap_or("")
}
fn parts(path: &str) -> Vec<&str> {
    path.split('/').filter(|s| !s.is_empty()).collect()
}
fn resolve(cwd: &str, path: &str) -> Result<String> {
    let path = path.replace('\\', "/");
    let mut p = if path.starts_with('/') {
        vec![]
    } else {
        parts(cwd)
    };
    for word in path.split('/') {
        match word {
            "" | "." => (),
            ".." => {
                ensure!(p.pop().is_some(), "路径越出项目根目录")
            }
            _ => {
                ensure!(
                    safe_name(word) && !word.chars().any(char::is_control),
                    "项目路径包含无效字符"
                );
                p.push(word)
            }
        }
        ensure!(p.len() <= 64, "项目路径层级过多");
    }
    let full = format!("/{}", p.join("/"));
    ensure!(full.len() <= 4096, "项目路径过长");
    Ok(full)
}
fn relative(base: &str, path: &str) -> String {
    let (a, b) = (parts(base), parts(path));
    let n = a.iter().zip(&b).take_while(|(a, b)| a == b).count();
    let mut p = vec![".."; a.len() - n];
    p.extend(&b[n..]);
    if p.is_empty() {
        ".".into()
    } else {
        p.join("/")
    }
}
impl Workspace {
    pub fn validate(&self) -> Result<()> {
        ensure!(
            self.folders.contains("/") && self.folders.contains(&self.cwd),
            "工作目录不存在"
        );
        ensure!(
            self.folders.len() + self.files.len() <= 1000,
            "项目产品和文件夹总数过多"
        );
        for k in self.folders.iter().chain(self.files.keys()) {
            ensure!(
                resolve("/", k)? == *k && self.folders.contains(parent(k)),
                "项目路径无效 {k}"
            );
        }
        let mut total = 0usize;
        for (k, item) in &self.files {
            ensure!(!self.folders.contains(k), "同名的项目文件与文件夹 {k}");
            total = total.saturating_add(item.bytes.len());
        }
        ensure!(
            total <= crate::project::MAX_BYTES,
            "生成文件总计超过 384 MiB"
        );
        Ok(())
    }
    pub fn contains(&self, file: &str) -> bool {
        let k = format!("/{file}");
        self.folders.contains(&k) || self.files.contains_key(&k)
    }
}

fn matches(patterns: &[&str]) -> Result<RegexSet> {
    let mut patterns = patterns
        .iter()
        .flat_map(|q| q.split(';'))
        .filter(|q| !q.is_empty())
        .map(|q| {
            format!(
                "^{}$",
                regex::escape(q).replace(r"\*", ".*").replace(r"\?", ".")
            )
        })
        .collect::<Vec<_>>();
    if patterns.is_empty() {
        patterns.push(".*".to_owned())
    }
    ensure!(patterns.len() <= 256, "最多指定 256 个匹配式");
    Ok(RegexSetBuilder::new(patterns)
        .case_insensitive(true)
        .build()?)
}

impl Session {
    fn absolute(&self, p: &str) -> Result<String> {
        resolve(&self.state.workspace.cwd, p)
    }
    fn original_at(&self, p: &str) -> Option<&Arc<Vec<u8>>> {
        self.originals.get(p.strip_prefix('/')?)
    }
    fn exists(&self, p: &str) -> bool {
        self.original_at(p).is_some()
            || self.state.workspace.files.contains_key(p)
            || self.state.workspace.folders.contains(p)
    }
    pub fn project_file(&self, path: &str) -> Result<&Arc<Vec<u8>>> {
        let p = self.absolute(path)?;
        self.original_at(&p)
            .or_else(|| self.state.workspace.files.get(&p).map(|e| &e.bytes))
            .with_context(|| format!("项目中没有文件 {p}"))
    }
    fn target(&self, path: &str) -> Result<String> {
        ensure!(!path.is_empty(), "缺少目标路径");
        let p = self.absolute(path)?;
        ensure!(!self.exists(&p), "项目中已存在 {p}，请取新名称");
        ensure!(
            self.state.workspace.folders.contains(parent(&p)),
            "请先创建文件夹 {}",
            parent(&p)
        );
        Ok(p)
    }
    pub(crate) fn write_product(&mut self, path: &str, bytes: Arc<Vec<u8>>) -> Result<String> {
        let p = self.target(path)?;
        self.state.workspace.files.insert(
            p.clone(),
            Entry {
                modified: time::now(),
                bytes,
            },
        );
        Ok(p)
    }
    fn modified(&self, path: &str) -> Option<i64> {
        self.state
            .workspace
            .files
            .get(path)
            .map(|e| e.modified)
            .or_else(|| {
                self.original_times
                    .get(path.trim_start_matches('/'))
                    .copied()
            })
    }
    fn index(&self, folder: Option<&str>, patterns: &[&str], kind: &str) -> Result<Vec<Value>> {
        let mask = matches(patterns)?;
        if let Some(base) = folder {
            ensure!(
                self.state.workspace.folders.contains(base),
                "项目中没有这个文件夹"
            )
        }
        let mut result = vec![];
        let mut add = |path: &str, size: usize, ty: &str| {
            if folder.is_some_and(|dir| parent(path) != dir) {
                return;
            }
            let (name, dir) = (leaf(path), ty == "folder");
            if !kind.contains(if dir { 'd' } else { 'f' })
                || !mask.is_match(name)
                    && !mask.is_match(path)
                    && !mask.is_match(path.trim_start_matches('/'))
            {
                return;
            }
            result.push(json!({"path":path,"name":name,"bytes":size,"kind":ty,"modified":self.modified(path)}))
        };
        for (n, b) in &self.originals {
            add(&format!("/{n}"), b.len(), "original")
        }
        for (p, e) in &self.state.workspace.files {
            add(p, e.bytes.len(), "generated")
        }
        for dir in &self.state.workspace.folders {
            if dir != "/" {
                add(dir, 0, "folder")
            }
        }
        result.sort_by_cached_key(|v| v["path"].as_str().unwrap().to_lowercase());
        Ok(result)
    }
    pub fn project_index(&self) -> Result<Value> {
        Ok(json!({"cwd":self.state.workspace.cwd,"entries":self.index(None,&[],"fd")?}))
    }
    fn convert_file(&mut self, t: &[&str]) -> Result<Answer> {
        let guess = t.contains(&"-d");
        let args = t.iter().copied().filter(|&w| w != "-d").collect::<Vec<_>>();
        ensure!(args.len() == 2, "convert 输入 输出 或 copy -d 输入 输出");
        let (src, dst) = (args[0], args[1]);
        let ext = suffix(dst);
        let bytes = if src == "@" {
            // @ is always the current edited model, not a disk copy.
            crate::report::export(self, &ext)?
        } else {
            let b = self.project_file(src)?;
            let model = if suffix(src) == "mtz" && !guess {
                io::mtz::read(src, b)?.0
            } else {
                io::read(
                    if guess { "auto" } else { src },
                    &String::from_utf8_lossy(b),
                )?
            };
            io::write(&model, &ext)?.into_bytes()
        };
        let p = self.write_product(dst, Arc::new(bytes))?;
        Ok(Answer::say(format!("已转换 {src} → {p}")).remember())
    }
}

pub fn supports(cmd: &str) -> bool {
    matches!(
        cmd,
        "dir"
            | "lstvar"
            | "lstfs"
            | "convert"
            | "copy"
            | "filedrive"
            | "file.getdrive"
            | "file.exists"
            | "file.age"
            | "file.absolutepath"
            | "file.relativepath"
            | "file.curdir"
            | "file.chdir"
            | "file.mkdir"
            | "file.copy"
            | "file.rename"
            | "file.delete"
            | "file.which"
            | "file.listdirforgui"
            | "fs.exists"
            | "fs.clear"
            | "fs.dump"
    )
}
pub fn run(s: &mut Session, cmd: &str, t: &[&str]) -> Result<Answer> {
    let a = t.first().copied().unwrap_or("");
    let b = t.get(1).copied().unwrap_or("");
    let exact = |n: usize| -> Result<()> {
        ensure!(t.len() == n, "{cmd} 需要 {n} 个参数");
        Ok(())
    };
    let range = |min: usize, max: usize| -> Result<()> {
        ensure!(
            (min..=max).contains(&t.len()),
            "{cmd} 需要 {min}–{max} 个参数"
        );
        Ok(())
    };
    let cwd = &s.state.workspace.cwd;
    match cmd {
        "lstvar" => {
            let mask = matches(t)?;
            let v = s
                .state
                .variables
                .iter()
                .filter(|(k, _)| mask.is_match(k))
                .collect::<BTreeMap<_, _>>();
            Ok(Answer::data(format!("项目变量 · {} 项", v.len()), v))
        }
        "dir" | "lstfs" => {
            let list = if cmd == "dir" {
                range(0, 1)?;
                let p = s.absolute(a)?;
                let (folder, mask) = if s.state.workspace.folders.contains(&p) {
                    (p.as_str(), "*")
                } else {
                    (parent(&p), leaf(&p))
                };
                s.index(Some(folder), &[mask], "fd")?
            } else {
                s.index(None, t, "f")?
            };
            Ok(Answer::data(
                format!("项目文件 · {} 项", list.len()),
                json!({"kind":"file-index","cwd":cwd,"entries":list}),
            ))
        }
        "file.listdirforgui" => {
            range(2, 3)?;
            let mode = t.get(2).copied().unwrap_or("f").to_ascii_lowercase();
            ensure!(
                matches!(mode.as_str(), "f" | "fd" | "d"),
                "类型为 f、d 或 fd"
            );
            let items = s.index(Some(&s.absolute(a)?), &[b], &mode)?;
            Ok(value(
                items
                    .iter()
                    .map(|v| {
                        format!(
                            "{}<-{}",
                            v["name"].as_str().unwrap(),
                            v["path"].as_str().unwrap()
                        )
                    })
                    .collect::<Vec<_>>()
                    .join(";"),
            ))
        }
        "fs.exists" | "file.exists" => {
            exact(1)?;
            Ok(value(s.exists(&s.absolute(a)?)))
        }
        "file.curdir" => {
            exact(0)?;
            Ok(value(cwd))
        }
        "filedrive" | "file.getdrive" => {
            range(usize::from(cmd == "file.getdrive"), 1)?;
            let drive =
                if a.as_bytes().get(1) == Some(&b':') && a.as_bytes()[0].is_ascii_alphabetic() {
                    &a[..2]
                } else {
                    "/"
                };
            Ok(value(drive))
        }
        "file.absolutepath" | "file.relativepath" => {
            range(1, 2)?;
            let base = s.absolute(b)?;
            if cmd.ends_with("absolutepath") {
                Ok(value(resolve(&base, a)?))
            } else {
                Ok(value(relative(&base, &s.absolute(a)?)))
            }
        }
        "file.age" => {
            range(1, 2)?;
            let p = s.absolute(a)?;
            s.project_file(&p)?;
            let stamp = s.modified(&p).context("该项目未记录文件时间")?;
            Ok(value(time::format(stamp, t.get(1).copied())?))
        }
        "file.which" => {
            ensure!(!t.is_empty(), "file.Which 文件名 [搜索目录…]");
            let mut dirs = vec![cwd.clone(), "/".to_owned()];
            let mut ty = "all";
            let mut current = true;
            let mut root = true;
            for &p in &t[1..] {
                if let Some(v) = p.strip_prefix("-type=") {
                    ensure!(matches!(v, "dir" | "file"), "类型为 dir 或 file");
                    ty = v
                } else if let Some(v) = p.strip_prefix("-current_dir=") {
                    current = !matches!(v, "0" | "false" | "off")
                } else if let Some(v) = p.strip_prefix("-base_dir=") {
                    root = !matches!(v, "0" | "false" | "off")
                } else if !matches!(p, "-current_dir" | "-base_dir") {
                    dirs.push(s.absolute(p)?)
                }
            }
            for (i, dir) in dirs.iter().enumerate() {
                if !a.starts_with('/') && (i == 0 && !current || i == 1 && !root) {
                    continue;
                }
                let file = resolve(dir, a)?;
                let is_dir = s.state.workspace.folders.contains(&file);
                if s.exists(&file) && (ty == "all" || is_dir == (ty == "dir")) {
                    return Ok(value(file));
                }
            }
            Ok(value(""))
        }
        "file.chdir" => {
            exact(1)?;
            let p = s.absolute(a)?;
            ensure!(
                s.state.workspace.folders.contains(&p),
                "找不到项目文件夹 {p}"
            );
            s.state.workspace.cwd = p;
            Ok(value(true).remember())
        }
        "file.mkdir" => {
            exact(1)?;
            let p = s.target(a)?;
            s.state.workspace.folders.insert(p);
            Ok(value(true).remember())
        }
        "file.copy" => {
            exact(2)?;
            let f = s.project_file(a)?.clone();
            s.write_product(b, f)?;
            Ok(value(b).remember())
        }
        "file.rename" | "file.delete" => {
            exact(if cmd == "file.rename" { 2 } else { 1 })?;
            let p = s.absolute(a)?;
            ensure!(
                s.original_at(&p).is_none(),
                "原始附件只读，请使用 file.Copy 创建工作副本"
            );
            let entry = s
                .state
                .workspace
                .files
                .remove(&p)
                .with_context(|| format!("项目中没有生成文件 {p}"))?;
            if cmd == "file.rename" {
                let dest = s.target(b)?;
                s.state.workspace.files.insert(dest, entry);
            }
            Ok(value(true).remember())
        }
        "fs.clear" => {
            range(0, 1)?;
            let pattern = if a.is_empty() {
                "*".to_owned()
            } else {
                s.absolute(a)?
            };
            let re = matches(&[&pattern])?;
            let prev = s.state.workspace.files.len();
            s.state.workspace.files.retain(|name, _| !re.is_match(name));
            let n = prev - s.state.workspace.files.len();
            let a = Answer::say(format!("已移除 {n} 个生成文件"));
            Ok(if n > 0 { a.remember() } else { a })
        }
        "fs.dump" => {
            exact(2)?;
            let source = s.absolute(a)?;
            s.project_file(&source)?;
            ensure!(!b.is_empty(), "请指定导出文件名");
            Ok(Answer::event(
                "export",
                json!({"format":"project-file","source":source,"name":b}),
            ))
        }
        "copy" | "convert" => s.convert_file(t),
        _ => bail!("未知文件命令 {cmd}"),
    }
}
