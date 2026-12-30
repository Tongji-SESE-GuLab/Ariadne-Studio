//! The UI ships in the executable. It talks only to its own loopback server.
//! The random capability is in the URL fragment and never reaches HTTP logs.
use crate::{
    edit,
    jobs::identifier,
    project::{Files, MAX_BYTES},
    service::Studio,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::{
    fs,
    io::{Cursor, Read, Write},
    net::TcpListener,
    path::{Path, PathBuf},
    time::Duration,
};
use tiny_http::{Header, Method, Request, Response, Server};
include!(concat!(env!("OUT_DIR"), "/ui.rs"));

fn mime(name: &str) -> &'static str {
    match edit::suffix(name).as_str() {
        "css" => "text/css; charset=utf-8",
        "html" => "text/html; charset=utf-8",
        "svg" => "image/svg+xml",
        "js" | "mjs" => "text/javascript; charset=utf-8",
        "json" => "application/json; charset=utf-8",
        "png" => "image/png",
        "woff2" => "font/woff2",
        "ico" => "image/x-icon",
        "txt" => "text/plain; charset=utf-8",
        _ => "application/octet-stream",
    }
}
fn get_header<'a>(r: &'a Request, name: &'static str) -> Option<&'a str> {
    r.headers()
        .iter()
        .find(|h| h.field.equiv(name))
        .map(|h| h.value.as_str())
}
fn add(o: &mut Response<Cursor<Vec<u8>>>, name: &str, v: &str) {
    o.add_header(Header::from_bytes(name.as_bytes(), v.as_bytes()).unwrap());
}
fn send(r: Request, status: u16, kind: &str, body: Vec<u8>) {
    let mut o = Response::from_data(body).with_status_code(status);
    add(&mut o, "Content-Type", kind);
    add(&mut o, "X-Content-Type-Options", "nosniff");
    add(&mut o, "X-Frame-Options", "DENY");
    add(&mut o, "Referrer-Policy", "no-referrer");
    add(&mut o, "Cache-Control", "no-store");
    add(&mut o, "Cross-Origin-Resource-Policy", "same-origin");
    add(
        &mut o,
        "Content-Security-Policy",
        "default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' blob: data:; font-src 'self'; connect-src 'self'; worker-src 'self' blob:; object-src 'none'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'",
    );
    let _ = r.respond(o);
}
pub fn decode_files(body: &[u8]) -> Result<(Value, Files)> {
    ensure!(body.len() >= 4, "缺少文件头");
    let size = u32::from_le_bytes(body[..4].try_into().unwrap()) as usize;
    ensure!(
        size <= 1024 * 1024 && size + 4 <= body.len(),
        "文件头长度无效"
    );
    let p: Value = serde_json::from_slice(&body[4..4 + size])?;
    let mut offset = 4 + size;
    let mut files = vec![];
    let items = p["files"].as_array().context("没有文件列表")?;
    ensure!(items.len() <= 512, "文件数量过多");
    for obj in items {
        let len = crate::service::index(obj, "size")?;
        let name = crate::service::text(obj, "name")?;
        ensure!(
            edit::safe_name(name) && len <= body.len() - offset,
            "文件 {name} 的信息无效"
        );
        files.push((name.to_string(), body[offset..offset + len].to_vec()));
        offset += len
    }
    ensure!(offset == body.len(), "文件长度与清单不符");
    Ok((p, files))
}
pub fn dispatch(studio: &mut Studio, method: &str, body: &[u8]) -> Result<(&'static str, Vec<u8>)> {
    let mut v = if method == "upload" {
        let (p, f) = decode_files(body)?;
        studio.guard(&p)?;
        studio.load_options(
            p["mode"].as_str().unwrap_or("open"),
            f,
            p["block"].as_str(),
            &p["options"],
        )?
    } else {
        let p: Value = if body.is_empty() {
            json!({})
        } else {
            serde_json::from_slice(body).context("请求 JSON 无效")?
        };
        if method == "download" {
            return Ok(("application/octet-stream", studio.download(&p)?));
        }
        studio.call(method, &p)?
    };
    v["ok"] = json!(true);
    Ok((mime("reply.json"), serde_json::to_vec(&v)?))
}
fn asset(path: &str, dev: Option<&Path>) -> Option<Vec<u8>> {
    if !path.split('/').all(edit::safe_name) {
        return None;
    }
    if let Some(root) = dev
        && let Ok(p) = root.join(path).canonicalize()
        && p.starts_with(root)
        && p.is_file()
    {
        return fs::read(p).ok();
    }
    ASSETS
        .iter()
        .find(|(name, _)| *name == path)
        .map(|(_, v)| v.to_vec())
}
fn host_ok(r: &Request) -> bool {
    let Some(host) = get_header(r, "Host") else {
        return false;
    };
    let name = host.rsplit_once(':').map_or(host, |x| x.0);
    if !matches!(name, "127.0.0.1" | "localhost" | "[::1]") {
        return false;
    }
    get_header(r, "Origin").is_none_or(|origin| origin == format!("http://{host}"))
}
fn handle(mut r: Request, studio: &mut Studio, token: &str, dev: Option<&Path>) {
    if !host_ok(&r) {
        return send(r, 403, "text/plain", b"Local browser required".to_vec());
    }
    let path = r
        .url()
        .split('?')
        .next()
        .unwrap_or_default()
        .trim_start_matches('/')
        .to_owned();
    if r.method() == &Method::Get {
        let file = if path.is_empty() { "index.html" } else { &path };
        if let Some(b) = asset(file, dev) {
            return send(r, 200, mime(file), b);
        }
        return send(r, 404, "text/plain", b"Not found".to_vec());
    }
    if r.method() != &Method::Post || !path.starts_with("api/v1/") {
        return send(r, 405, "text/plain", vec![]);
    }
    if get_header(&r, "X-Studio-Key") != Some(token) {
        return send(
            r,
            403,
            mime(".json"),
            serde_json::to_vec(
                &json!({"ok":false,"error":"此窗口的连接已过期，请从启动链接重新打开"}),
            )
            .unwrap(),
        );
    }
    let method = &path[7..];
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| -> Result<_> {
        let max = if method == "upload" {
            MAX_BYTES + 1024 * 1024 + 4
        } else {
            64 * 1024 * 1024
        };
        ensure!(r.body_length().is_none_or(|n| n <= max), "请求数据过大");
        let mut b = vec![];
        r.as_reader().take((max + 1) as u64).read_to_end(&mut b)?;
        ensure!(b.len() <= max, "请求数据过大");
        dispatch(studio, method, &b)
    }))
    .unwrap_or_else(|_| Err(anyhow::anyhow!("内部操作失败，请查看运行记录")));
    match result {
        Ok((kind, body)) => send(r, 200, kind, body),
        Err(e) => send(
            r,
            400,
            mime(".json"),
            serde_json::to_vec(&json!({"ok":false,"error":format!("{e:#}")})).unwrap(),
        ),
    }
}
fn browser(url: &str, app: bool) -> Result<()> {
    use std::process::{Command, Stdio};
    let launch = |p: &str, args: &[&str]| {
        Command::new(p)
            .args(args)
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
            .is_ok()
    };
    #[cfg(target_os = "macos")]
    {
        if app {
            for name in ["Google Chrome", "Microsoft Edge"] {
                let path = format!("/Applications/{name}.app/Contents/MacOS/{name}");
                if Path::new(&path).is_file()
                    && launch(&path, &[&format!("--app={url}"), "--window-size=1450,940"])
                {
                    return Ok(());
                }
            }
        }
        if launch("/usr/bin/open", &[url]) {
            return Ok(());
        }
    }
    #[cfg(windows)]
    {
        if app {
            for (base, rel) in [
                (
                    "ProgramFiles(x86)",
                    r"Microsoft\Edge\Application\msedge.exe",
                ),
                ("ProgramFiles", r"Google\Chrome\Application\chrome.exe"),
                ("LOCALAPPDATA", r"Google\Chrome\Application\chrome.exe"),
            ] {
                if let Some(d) = std::env::var_os(base) {
                    let p = PathBuf::from(d).join(rel);
                    if p.is_file()
                        && launch(
                            &p.to_string_lossy(),
                            &[&format!("--app={url}"), "--window-size=1450,940"],
                        )
                    {
                        return Ok(());
                    }
                }
            }
        }
        if launch("rundll32.exe", &["url.dll,FileProtocolHandler", url]) {
            return Ok(());
        }
    }
    #[cfg(not(any(windows, target_os = "macos")))]
    {
        let wsl = std::env::var_os("WSL_DISTRO_NAME").is_some()
            || fs::read_to_string("/proc/version")
                .is_ok_and(|s| s.to_lowercase().contains("microsoft"));
        if wsl
            && (launch("wslview", &[url])
                || launch("rundll32.exe", &["url.dll,FileProtocolHandler", url]))
        {
            return Ok(());
        }
        if app {
            for n in ["chromium", "google-chrome", "chromium-browser"] {
                if launch(n, &[&format!("--app={url}")]) {
                    return Ok(());
                }
            }
        }
        if launch("xdg-open", &[url]) {
            return Ok(());
        }
    }
    bail!("请在本机浏览器打开启动链接")
}
pub struct Endpoint {
    server: Server,
    token: String,
    root: Option<PathBuf>,
    pub url: String,
}
impl Endpoint {
    pub fn bind(port: u16, dev: Option<PathBuf>) -> Result<Self> {
        let listener = TcpListener::bind(("127.0.0.1", port)).context("无法监听本机端口")?;
        let port = listener.local_addr()?.port();
        let token = identifier()?;
        let server =
            Server::from_listener(listener, None).map_err(|e| anyhow::anyhow!(e.to_string()))?;
        let url = format!("http://127.0.0.1:{port}/#{token}");
        let root = dev.map(fs::canonicalize).transpose()?;
        Ok(Self {
            server,
            token,
            url,
            root,
        })
    }
    pub fn step(&self, studio: &mut Studio, timeout: Duration) -> Result<()> {
        if let Some(r) = self.server.recv_timeout(timeout)? {
            handle(r, studio, &self.token, self.root.as_deref())
        }
        Ok(())
    }
}
pub fn serve(
    mut studio: Studio,
    port: u16,
    launch: bool,
    app: bool,
    dev: Option<PathBuf>,
) -> Result<()> {
    studio.session.gui = true;
    let endpoint = Endpoint::bind(port, dev)?;
    println!("{}", endpoint.url);
    std::io::stdout().flush()?;
    if launch && let Err(e) = browser(&endpoint.url, app) {
        eprintln!("{e}")
    }
    while !studio.closing {
        endpoint.step(&mut studio, Duration::from_secs(2))?
    }
    Ok(())
}
