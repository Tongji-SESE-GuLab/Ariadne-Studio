//! Only Finder and the application menu can pass file paths to this adapter.
//! Browser clients still use file uploads over the normal versioned protocol.
use anyhow::{Context, Result, ensure};
use ariadne_studio::{http, project, service::Studio};
use std::{
    collections::BTreeMap,
    ffi::{CStr, CString, c_char},
    path::PathBuf,
    sync::{OnceLock, mpsc},
    thread,
    time::Duration,
};

unsafe extern "C" {
    fn ariadne_cocoa(url: *const c_char);
    fn ariadne_open_complete(error: *const c_char);
    fn ariadne_server_finished(error: *const c_char);
}
static REQUESTS: OnceLock<mpsc::Sender<Vec<PathBuf>>> = OnceLock::new();

#[unsafe(no_mangle)]
// SAFETY: The main-thread adapter gives us the UTF-8 JSON array during this
// call only. Paths are copied before returning to AppKit.
unsafe extern "C" fn ariadne_open_files(json: *const c_char) -> bool {
    if json.is_null() {
        return false;
    }
    let Ok(files) =
        serde_json::from_slice::<Vec<PathBuf>>(unsafe { CStr::from_ptr(json) }.to_bytes())
    else {
        return false;
    };
    REQUESTS.get().is_some_and(|tx| tx.send(files).is_ok())
}
fn answer(result: Result<()>) -> CString {
    let msg = result
        .err()
        .map(|e| format!("{e:#}"))
        .unwrap_or_default()
        .replace('\0', "");
    CString::new(msg).unwrap()
}
fn open(app: &mut Studio, urls: Vec<PathBuf>) -> Result<()> {
    let mut groups = BTreeMap::new();
    for path in urls {
        let key = path.with_extension("");
        groups.entry(key).or_insert_with(Vec::new).push(path)
    }
    ensure!(
        app.parked.len() + groups.len() <= 23,
        "请先保存并关闭部分项目"
    );
    let items = groups
        .values()
        .map(|paths| project::read_paths(paths, None))
        .collect::<Result<Vec<_>>>()?;
    for item in items {
        app.open_document(item)?;
    }
    Ok(())
}
pub fn run(mut app: Studio, port: u16, ui: Option<PathBuf>) -> Result<()> {
    app.session.gui = true;
    let endpoint = http::Endpoint::bind(port, ui)?;
    let link = CString::new(endpoint.url.as_str())?;
    let (tx, rx) = mpsc::channel();
    REQUESTS.set(tx).ok().context("原生窗口已经运行")?;
    thread::Builder::new()
        .name("studio-api".into())
        .spawn(move || {
            let outcome = (|| -> Result<()> {
                while !app.closing {
                    for files in rx.try_iter() {
                        let status = answer(open(&mut app, files));
                        // AppKit copies this string before scheduling UI changes.
                        unsafe { ariadne_open_complete(status.as_ptr()) }
                    }
                    endpoint.step(&mut app, Duration::from_millis(180))?;
                }
                Ok(())
            })();
            unsafe { ariadne_server_finished(answer(outcome).as_ptr()) }
        })?;
    // AppKit owns the process main loop and runs exclusively on this thread.
    unsafe { ariadne_cocoa(link.as_ptr()) }
    Ok(())
}
