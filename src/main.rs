use anyhow::{Context, Result, bail, ensure};
use ariadne_studio::{
    api,
    edit::{self, Session},
    engine::{Config, Run, root},
    http, jobs, project, protocol, report,
    service::Studio,
};
use serde_json::{Value, json};
use std::{env, fs, path::PathBuf};

#[cfg(all(target_os = "macos", feature = "mac-window"))]
mod macos;

const USAGE: &str = r#"Ariadne Studio  ·  单晶衍射工作台

  ariadne-studio [serve] [结构.res 数据.hkl] [--port 0] [--no-open | --browser]
  ariadne-studio run 结构.cif -c "pack 0 1" -c "check" -o results.ariadne
  ariadne-studio run 结构.res -c "refine 12" --apply -o model.cif
  ariadne-studio convert 结构.cif -o coordinates.xyz
  ariadne-studio stdio [结构文件] [--workspace DIR]
  ariadne-studio mcp [结构文件] [--workspace DIR]
  ariadne-studio schema
  ariadne-studio engines | commands [搜索词] | help

  -c, --command CMD    顺序执行命令，可重复给出
  -s, --script FILE    逐行读取命令文件
  -o, --out FILE       按扩展名导出。默认保留现有文件
  --format FORMAT      指定格式，例如 full-cif、bundle、visible-xyz
  --block NAME         选择多数据块 CIF 中的 data_NAME
  --apply              采用命令返回的候选模型
  --overwrite          允许覆盖指定的导出文件
  --json               将命令结果作为 JSON 行输出
  --no-open            打印本机网址，适合 WSL 与 SSH 端口转发
  --browser            使用默认浏览器标签
  --port PORT          指定本机监听端口
  --ui-dir DIR         开发时从本地目录读取界面
  --workspace DIR      在 stdio 或 MCP 中开放指定目录的相对路径读写
  --version            显示版本"#;

#[derive(Default)]
struct Args {
    mode: String,
    workspace: Option<PathBuf>,
    files: Vec<PathBuf>,
    commands: Vec<String>,
    output: Option<PathBuf>,
    format: Option<String>,
    block: Option<String>,
    ui: Option<PathBuf>,
    port: u16,
    no_open: bool,
    browser: bool,
    overwrite: bool,
    json: bool,
    apply: bool,
}
fn arguments() -> Result<Args> {
    let mut opts = Args::default();
    let mut args = env::args().skip(1).peekable();
    if let Some(mode) = args.peek()
        && matches!(
            mode.as_str(),
            "serve"
                | "run"
                | "convert"
                | "commands"
                | "engines"
                | "stdio"
                | "help"
                | "--help"
                | "-h"
                | "-V"
                | "--version"
                | "mcp"
                | "schema"
        )
    {
        opts.mode = args.next().unwrap()
    }
    while let Some(x) = args.next() {
        let mut value = || args.next().with_context(|| format!("{x} 需要参数"));
        match x.as_str() {
            "-h" | "--help" => opts.mode = "help".into(),
            "--version" => opts.mode = x,
            "-c" | "--command" => opts.commands.push(value()?),
            "-s" | "--script" => {
                let file = value()?;
                let lines =
                    fs::read_to_string(&file).with_context(|| format!("读取脚本 {file}"))?;
                opts.commands.extend(
                    edit::script::lines(&lines)
                        .with_context(|| format!("读取脚本 {file}"))?
                        .into_iter()
                        .map(|(_, line)| line),
                );
            }
            "-o" | "--out" => opts.output = Some(value()?.into()),
            "--format" => opts.format = Some(value()?),
            "--block" => opts.block = Some(value()?),
            "--workspace" => opts.workspace = Some(value()?.into()),
            "--ui-dir" => opts.ui = Some(value()?.into()),
            "--port" => opts.port = value()?.parse()?,
            "--no-open" | "--headless" => opts.no_open = true,
            "--browser" => opts.browser = true,
            "--json" => opts.json = true,
            "--apply" => opts.apply = true,
            "--overwrite" => opts.overwrite = true,
            "--" => {
                opts.files.extend(args.map(PathBuf::from));
                break;
            }
            _ if x.starts_with("-psn_") => (),
            _ if x.starts_with('-') => bail!("未识别的参数 {x}"),
            _ => opts.files.push(PathBuf::from(x)),
        }
    }
    if opts.mode.is_empty() {
        opts.mode = if opts.commands.is_empty() && opts.output.is_none() {
            "serve"
        } else {
            "run"
        }
        .into()
    }
    Ok(opts)
}
fn run(mut app: Studio, opts: Args) -> Result<()> {
    let print = |msg: &str, v: &Value| {
        if opts.json {
            println!("{v}")
        } else if !msg.is_empty() {
            println!("{msg}")
        }
    };
    let save = |s: &Session, path: &PathBuf, format: Option<&str>| -> Result<()> {
        let ext = path
            .extension()
            .and_then(|x| x.to_str())
            .unwrap_or_default()
            .to_ascii_lowercase();
        let f = format.unwrap_or(if ext == "zip" { "bundle" } else { &ext });
        let data = report::export(s, f)?;
        project::atomic_save(path, &data, opts.overwrite)?;
        print(
            &format!("已写入 {}", path.display()),
            &json!({"file":path,"format":f,"bytes":data.len()}),
        );
        Ok(())
    };
    for line in &opts.commands {
        let ans = app
            .client_command(line)
            .with_context(|| format!("命令 {line}"))?;
        match ans.kind.as_str() {
            "wait" => {
                if let Some(ms) = ans.payload["ms"].as_u64() {
                    std::thread::sleep(std::time::Duration::from_millis(ms));
                }
            }
            "engine" => {
                let req: Run = serde_json::from_value(ans.payload)?;
                let mut job = jobs::Job::start(
                    &app.config,
                    req,
                    &app.session,
                    &app.id,
                    app.base.join("runs"),
                    false,
                )?;
                let candidate = job.outcome()?.model.is_some();
                if opts.apply && candidate {
                    job.apply(&mut app.session, &app.id, None)?;
                }
                let result = job.info(true);
                print(&serde_json::to_string_pretty(&result)?, &result);
            }
            "open" => {
                let mode = ans.payload["mode"].as_str().unwrap_or("open");
                let p = PathBuf::from(ans.payload["name"].as_str().context("需要文件名")?);
                if matches!(
                    mode,
                    "attach" | "overlay" | "importfrag" | "update" | "update-preview"
                ) {
                    let name = p
                        .file_name()
                        .context("请指定文件")?
                        .to_string_lossy()
                        .into_owned();
                    let result = app.load_options(
                        mode,
                        vec![(name, fs::read(&p)?)],
                        None,
                        &ans.payload["options"],
                    )?;
                    if matches!(mode, "update" | "update-preview") {
                        let v = &result["result"];
                        print(&serde_json::to_string_pretty(v)?, v);
                    }
                } else {
                    app.new_document(project::read_paths(&[p], None)?)?
                }
            }
            "export" => {
                let p = PathBuf::from(ans.payload["name"].as_str().context("需要输出文件名")?);
                let cmd = ans.payload["format"].as_str().unwrap_or_default();
                let fmt = match cmd {
                    "tsc" | "tscb" | "har-cif" | "ata" | "cifcreate" | "cif2doc" | "cif2tab"
                    | "metacif" | "deposit" | "cifextract" | "hklcreate" | "fcfcreate" | "res"
                    | "table" | "report" => Some(cmd),
                    _ => None,
                };
                let p = if p.as_os_str().is_empty() {
                    let ext = match cmd {
                        "cifcreate" | "metacif" => "cif",
                        "cif2doc" => "docx",
                        "cif2tab" | "cifextract" | "deposit" | "table" => "zip",
                        "hklcreate" | "simulated-hkl" => "hkl",
                        "fcfcreate" => "fcf",
                        "report" => "html",
                        _ => anyhow::bail!("请指定输出文件名"),
                    };
                    PathBuf::from(format!("{cmd}.{ext}"))
                } else {
                    p
                };
                if matches!(
                    cmd,
                    "project-file" | "cifextract" | "cluster-xyz" | "fcfcreate" | "simulated-hkl"
                ) {
                    let bytes = app.download(&ans.payload)?;
                    project::atomic_save(&p, &bytes, opts.overwrite)?;
                    print(
                        &format!("已写入 {}", p.display()),
                        &json!({"file":p,"format":cmd,"bytes":bytes.len()}),
                    );
                } else {
                    save(&app.session, &p, fmt)?
                }
            }
            _ => {
                let mut msg = ans.message.clone();
                if !ans.payload.is_null() {
                    msg.push('\n');
                    msg += &serde_json::to_string_pretty(&ans.payload)?
                }
                print(&msg, &json!(ans))
            }
        }
    }
    if let Some(path) = &opts.output {
        save(&app.session, path, opts.format.as_deref())?
    } else if opts.commands.is_empty() {
        println!(
            "{}",
            serde_json::to_string_pretty(&app.session.describe()?)?
        )
    }
    Ok(())
}
fn entry() -> Result<()> {
    let opts = arguments()?;
    match opts.mode.as_str() {
        "--help" | "-h" | "help" => {
            println!("{USAGE}");
            return Ok(());
        }
        "--version" | "-V" => {
            println!("Ariadne Studio {}", env!("CARGO_PKG_VERSION"));
            return Ok(());
        }
        "commands" => {
            let query = opts
                .files
                .iter()
                .map(|x| x.to_string_lossy().into_owned())
                .collect::<Vec<_>>()
                .join(" ");
            let result = edit::catalogue::search(&query);
            if opts.json {
                println!("{result}")
            } else {
                for r in result.as_array().unwrap() {
                    println!(
                        "{}\t{}\t{}",
                        r["group"].as_str().unwrap(),
                        r["usage"].as_str().unwrap(),
                        r["help"].as_str().unwrap()
                    )
                }
            }
            return Ok(());
        }
        "schema" => {
            println!("{}", serde_json::to_string_pretty(&api::schema())?);
            return Ok(());
        }
        "engines" => {
            println!("{}", serde_json::to_string_pretty(&Config::load()?.list())?);
            return Ok(());
        }
        "convert" => ensure!(
            !opts.files.is_empty() && opts.output.is_some(),
            "请指定输入文件及 -o 输出文件"
        ),
        _ => (),
    }
    let s = project::read_paths(&opts.files, opts.block.as_deref())?;
    let mut app = Studio::new(s, Config::load()?, root(), opts.files.is_empty())?;
    app.session.runtime.args = opts
        .files
        .iter()
        .map(|x| x.to_string_lossy().into_owned())
        .collect();
    match opts.mode.as_str() {
        #[cfg(all(target_os = "macos", feature = "mac-window"))]
        "serve" if !opts.no_open && !opts.browser => macos::run(app, opts.port, opts.ui),
        "serve" => http::serve(app, opts.port, !opts.no_open, !opts.browser, opts.ui),
        "stdio" | "mcp" => {
            let workspace = opts
                .workspace
                .as_deref()
                .map(api::Workspace::new)
                .transpose()?;
            let mut app = app;
            protocol::serve(&mut app, workspace.as_ref(), opts.mode == "mcp")
        }
        "run" | "convert" => run(app, opts),
        _ => bail!("未识别操作 {}", opts.mode),
    }
}
fn main() {
    if let Err(e) = entry() {
        eprintln!("Ariadne Studio · {e:#}");
        std::process::exit(1)
    }
}
