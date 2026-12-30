//! Olex-style application functions use the active Studio document's
//! preferences and file area. Loading a project never writes host settings.
use super::expression::value;
use super::*;
use std::path::{Path, PathBuf};

pub fn supports(name: &str) -> bool {
    matches!(
        name,
        "basedir"
            | "datadir"
            | "currentlanguageencoding"
            | "iscurrentlanguage"
            | "translatephrase"
            | "isplugininstalled"
            | "app.argcount"
            | "app.getarg"
            | "app.optcount"
            | "app.getopt"
            | "app.setoption"
            | "app.optvalue"
            | "app.saveoptions"
            | "app.basedir"
            | "app.instancedir"
            | "app.configdir"
            | "app.shareddir"
            | "app.isbasedirwritable"
            | "app.getlogname"
            | "app.autoflushlog"
            | "app.profiling"
            | "app.verbose"
            | "app.encode"
            | "app.decode"
    )
}

impl Session {
    pub(crate) fn configure(&mut self, base: &Path, config: &crate::engine::Config) {
        let runtime = &mut self.runtime;
        runtime.instance = base.to_string_lossy().into_owned();
        runtime.config = std::env::var_os("ARIADNE_STUDIO_CONFIG")
            .map(PathBuf::from)
            .and_then(|p| p.parent().map(Path::to_owned))
            .unwrap_or_else(|| base.into())
            .to_string_lossy()
            .into_owned();
        runtime.shared = base.join("engines").to_string_lossy().into_owned();
        runtime.plugins.clear();
        if let Some(entries) = config.list()["engines"].as_array() {
            for item in entries.iter().filter(|v| v["available"] == true) {
                for field in ["id", "title"] {
                    if let Some(name) = item[field].as_str() {
                        runtime.plugins.insert(name.to_ascii_lowercase());
                    }
                }
            }
        }
    }
}

fn base() -> Result<PathBuf> {
    std::env::current_exe()?
        .parent()
        .map(Path::to_owned)
        .context("无法读取应用目录")
}
fn translated<'a>(s: &'a Session, w: &'a str) -> &'a str {
    if let Some(v) = s
        .state
        .preferences
        .options
        .get(&format!("lang.{}", w.to_ascii_lowercase()))
    {
        return v;
    }
    match w.to_ascii_lowercase().as_str() {
        "structure" => "结构",
        "solve" => "求解",
        "refine" => "精修",
        "refinement" => "精修",
        "report" => "报告",
        "work" => "工作台",
        "tools" => "工具",
        "analysis" => "分析",
        "help" => "帮助",
        "settings" => "设置",
        "view" => "视图",
        "open" => "打开",
        "save" => "保存",
        "close" => "关闭",
        "file" => "文件",
        "export" => "导出",
        "atom" => "原子",
        "atoms" => "原子",
        "residue" => "残基",
        "restraints" => "限制",
        "constraints" => "约束",
        "hydrogen" => "氢原子",
        "difference map" => "差值图",
        "thermal ellipsoids" => "热椭球",
        "unit cell" => "晶胞",
        "space group" => "空间群",
        "max peak" => "最高峰",
        "min hole" => "最深谷",
        "yes" => "是",
        "no" => "否",
        "cancel" => "取消",
        "apply" => "应用",
        "select" => "选择",
        "invert" => "反转",
        "undo" => "撤销",
        "redo" => "重做",
        "history" => "历史",
        "run" => "运行",
        _ => w,
    }
}

// Z85 alphabet. Olex saves a final digit for a partial 32-bit word.
const ALPHABET: &[u8; 85] =
    b"0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ.-:+=^!/*?&<>()[]{}@%$#";
fn encode(bytes: &[u8]) -> Result<Vec<u8>> {
    let n = bytes.len().div_ceil(4) * 5;
    ensure!(n < crate::project::MAX_BYTES, "编码文件超过项目容量");
    let mut out = Vec::with_capacity(n + 1);
    for chunk in bytes.chunks(4) {
        let mut buf = [0u8; 4];
        buf[..chunk.len()].copy_from_slice(chunk);
        let mut x = u32::from_be_bytes(buf);
        let mut chars = [0; 5];
        for c in chars.iter_mut().rev() {
            *c = ALPHABET[(x % 85) as usize];
            x /= 85
        }
        out.extend_from_slice(&chars);
        if chunk.len() < 4 {
            out.push(b'0' + chunk.len() as u8)
        }
    }
    Ok(out)
}
fn decode(bytes: &[u8]) -> Result<Vec<u8>> {
    let tail = match bytes.len() % 5 {
        0 => 0,
        1 if bytes.len() > 5 && matches!(bytes.last(), Some(b'1'..=b'3')) => {
            usize::from(b'4' - bytes[bytes.len() - 1])
        }
        _ => bail!("Base85 长度或尾数有误"),
    };
    let mut inverse = [u8::MAX; 256];
    for (i, &c) in ALPHABET.iter().enumerate() {
        inverse[c as usize] = i as u8
    }
    let mut out = Vec::with_capacity(bytes.len() / 5 * 4);
    for chars in bytes.chunks_exact(5) {
        let mut x = 0u64;
        for c in chars {
            let d = inverse[*c as usize];
            ensure!(d < 85, "Base85 字符无效");
            x = x * 85 + u64::from(d);
        }
        out.extend_from_slice(&u32::try_from(x).context("Base85 数值越界")?.to_be_bytes())
    }
    ensure!(
        out[out.len() - tail..].iter().all(|&x| x == 0),
        "Base85 填充错误"
    );
    out.truncate(out.len() - tail);
    Ok(out)
}
pub fn call(s: &mut Session, name: &str, t: &[&str]) -> Result<Answer> {
    let exact = |n| -> Result<()> {
        ensure!(t.len() == n, "{name} 需要 {n} 个参数");
        Ok(())
    };
    let a = t.first().copied().unwrap_or_default();
    let idx = || -> Result<usize> {
        exact(1)?;
        a.parse::<usize>().context("索引从零开始")
    };
    let prefs = &mut s.state.preferences;
    let opts = &mut prefs.options;
    let runtime = &s.runtime;
    match name {
        "app.argcount" => {
            exact(0)?;
            Ok(value(runtime.args.len()))
        }
        "app.getarg" => Ok(value(runtime.args.get(idx()?).map_or("", String::as_str))),
        "app.optcount" => {
            exact(0)?;
            Ok(value(opts.len()))
        }
        "app.getopt" => Ok(value(
            opts.iter()
                .nth(idx()?)
                .map(|(k, v)| {
                    if v.is_empty() {
                        k.clone()
                    } else {
                        format!("{k}={v}")
                    }
                })
                .unwrap_or_default(),
        )),
        "app.optvalue" => {
            ensure!((1..=2).contains(&t.len()), "app.OptValue(选项,默认值)");
            Ok(value(opts.get(&a.to_ascii_lowercase()).map_or_else(
                || t.get(1).copied().unwrap_or(""),
                String::as_str,
            )))
        }
        "app.setoption" => {
            let (key, v) = match t {
                [only] => only.split_once('=').context("app.SetOption(选项=值)")?,
                [k, v] => (*k, *v),
                _ => bail!("app.SetOption(选项,值)"),
            };
            opts.insert(key.trim().to_ascii_lowercase(), v.to_owned());
            prefs.validate()?;
            Ok(value(v).remember())
        }
        "app.saveoptions" => {
            exact(0)?;
            let file = format!("studio-options-v{}.json", s.revision);
            let bytes = serde_json::to_vec_pretty(&prefs)?;
            let path = s.write_product(&file, Arc::new(bytes))?;
            Ok(value(path).remember())
        }
        "app.verbose" | "app.profiling" | "app.autoflushlog" => {
            ensure!(t.len() <= 1, "{name} 可选 on 或 off");
            let flag = match name {
                "app.verbose" => &mut prefs.verbose,
                "app.profiling" => &mut prefs.profiling,
                _ => &mut prefs.auto_flush,
            };
            if t.is_empty() {
                return Ok(value(*flag));
            }
            *flag = script::boolean(a)?;
            Ok(value(*flag).remember())
        }
        "app.getlogname" => {
            exact(0)?;
            Ok(value(&runtime.log_name))
        }
        "app.encode" | "app.decode" => {
            exact(3)?;
            ensure!(t[2] == "85", "编码选 85");
            let input = s.project_file(a)?;
            let bytes = if name == "app.encode" {
                encode(input)?
            } else {
                decode(input)?
            };
            let path = s.write_product(t[1], Arc::new(bytes))?;
            Ok(value(path).remember())
        }
        "basedir" | "app.basedir" => {
            exact(0)?;
            Ok(value(base()?))
        }
        "app.isbasedirwritable" => {
            exact(0)?;
            Ok(value(!base()?.metadata()?.permissions().readonly()))
        }
        "app.configdir" => {
            exact(0)?;
            Ok(value(&runtime.config))
        }
        "datadir" | "app.instancedir" => {
            exact(0)?;
            Ok(value(&runtime.instance))
        }
        "app.shareddir" => {
            exact(0)?;
            Ok(value(&runtime.shared))
        }
        "currentlanguageencoding" => {
            exact(0)?;
            Ok(value("UTF-8"))
        }
        "iscurrentlanguage" => {
            exact(1)?;
            Ok(value(a.split(';').any(|x| {
                matches!(
                    x.trim().to_ascii_lowercase().as_str(),
                    "zh" | "zh-cn" | "zh_cn" | "zh-hans" | "chinese" | "简体中文" | "中文"
                )
            })))
        }
        "translatephrase" => {
            exact(1)?;
            Ok(value(translated(s, a)))
        }
        "isplugininstalled" => {
            exact(1)?;
            Ok(value(
                runtime.plugins.contains(&a.to_ascii_lowercase()) || a.eq_ignore_ascii_case("rust"),
            ))
        }
        _ => bail!("未知应用函数 {name}"),
    }
}
