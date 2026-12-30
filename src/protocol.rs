//! Line-framed public JSON API and a standard MCP stdio transport.
//! No application banners or engine logs ever go to stdout.
use crate::{
    api::{self, Workspace},
    edit::catalogue,
    service::{self, Studio},
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::io::{self, BufRead, Write};

fn call(app: &mut Studio, root: Option<&Workspace>, method: &str, p: &Value) -> Result<Value> {
    if matches!(method, "read" | "write") {
        root.context("本机文件操作需要 --workspace DIR")?
            .execute(app, method, p)
    } else {
        app.call(method, p)
    }
}
fn guarded<T>(act: impl FnOnce() -> Result<T>) -> Result<T> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(act))
        .unwrap_or_else(|_| Err(anyhow::anyhow!("操作失败，请检查参数和运行记录")))
}
fn tools(has_workspace: bool) -> Vec<Value> {
    let mut list=api::operations().into_iter().filter(|op|!matches!(op.name,"hello"|"shutdown"|"schema"|"camera"|"archive"|"elements"|"groups")).map(|op|{
        json!({"name":format!("studio_{}",op.name.replace('-',"_")),"description":op.description,"inputSchema":op.schema,
            "annotations":{"readOnlyHint":op.readonly,"destructiveHint":op.name=="close","openWorldHint":op.name=="run"}})
    }).collect::<Vec<_>>();
    if has_workspace {
        let mut props = api::export_fields();
        props["path"] = json!({"type":"string"});
        list.push(json!({"name":"studio_read","description":"Read one or more files by relative path in the configured workspace. Supply companions such as .hkl explicitly.","inputSchema":{"type":"object","properties":{"paths":{"type":"array","items":{"type":"string"},"minItems":1},"mode":{"enum":["open","attach","overlay","importfrag","blocks","update","update-preview"]},"block":{"type":"string"},"options":{"type":"array","items":{"type":"string"}}},"required":["paths"]},"annotations":{"destructiveHint":false,"openWorldHint":false}}));
        list.push(json!({"name":"studio_write","description":"Export to a new file relative to the workspace, including project (.ariadne), docx and binary map formats","inputSchema":{"type":"object","properties":props,"required":["format","path"]},"annotations":{"destructiveHint":false,"openWorldHint":false}}));
    }
    list
}
const RESOURCES: [(&str, &str, &str); 4] = [
    (
        "studio://project/summary",
        "Current crystallographic model",
        "application/json",
    ),
    (
        "studio://project/model.cif",
        "Current CIF",
        "chemical/x-cif",
    ),
    (
        "studio://reference/commands",
        "Command catalogue",
        "application/json",
    ),
    (
        "studio://reference/openapi",
        "OpenAPI 3.1",
        "application/json",
    ),
];
fn resource(app: &mut Studio, uri: &str) -> Result<Value> {
    let kind = RESOURCES.iter().find(|r| r.0 == uri).context("未知资源")?.2;
    let text = match uri {
        "studio://project/model.cif" => crate::io::write(&app.session.state.model, "cif")?,
        "studio://project/summary" => app.call("summary", &Value::Null)?["result"].to_string(),
        "studio://reference/commands" => catalogue::search("").to_string(),
        _ => api::schema().to_string(),
    };
    Ok(json!({"contents":[{"uri":uri,"mimeType":kind,"text":text}]}))
}
fn tool(app: &mut Studio, root: Option<&Workspace>, args: &Value) -> Result<Value> {
    let name = service::text(args, "name")?;
    let available = tools(root.is_some());
    let item = available
        .iter()
        .find(|t| t["name"] == name)
        .context("未知工具")?;
    let method = name.strip_prefix("studio_").unwrap().replace('_', "-");
    let empty = json!({});
    let p = args.get("arguments").unwrap_or(&empty);
    ensure!(p.is_object(), "arguments 应为对象");
    if let Some(keys) = item["inputSchema"]["required"].as_array() {
        for key in keys {
            let key = key.as_str().unwrap();
            ensure!(p.get(key).is_some(), "需要 {key}")
        }
    }
    let answer = guarded(|| call(app, root, &method, p));
    match answer {
        Ok(mut v) => {
            // Avoid duplicating tens of thousands of scene rows in a tool result.
            if v.as_object_mut().unwrap().remove("state").is_some() {
                v["summary"] = app.call("summary", &Value::Null)?["result"].take();
            }
            Ok(
                json!({"content":[{"type":"text","text":v.to_string()}],"structuredContent":v,"isError":false}),
            )
        }
        Err(e) => Ok(json!({"content":[{"type":"text","text":format!("{e:#}")}],"isError":true})),
    }
}
fn err(id: &Value, code: i32, message: &str) -> Value {
    json!({"jsonrpc":"2.0","id":id,"error":{"code":code,"message":message}})
}
#[derive(Default)]
pub struct Mcp {
    initialized: bool,
}
impl Mcp {
    pub fn request(
        &mut self,
        app: &mut Studio,
        root: Option<&Workspace>,
        q: &Value,
    ) -> Option<Value> {
        let id = &q["id"];
        if !q.is_object()
            || q["jsonrpc"] != "2.0"
            || !q["method"].is_string()
            || (!id.is_null() && !id.is_number() && !id.is_string())
        {
            return Some(err(&Value::Null, -32600, "Invalid Request"));
        }
        let method = q["method"].as_str().unwrap();
        let p = &q["params"];
        if q.get("id").is_none() {
            return None;
        }
        if !self.initialized && !matches!(method, "initialize" | "ping") {
            return Some(err(id, -32600, "Initialize first"));
        }
        let result = match method {
            "initialize" => {
                let asked = p["protocolVersion"].as_str().unwrap_or("");
                let version = match asked {
                    "2025-11-25" | "2025-06-18" | "2025-03-26" | "2024-11-05" => asked,
                    _ => "2025-11-25",
                };
                self.initialized = true;
                Ok(
                    json!({"protocolVersion":version,"capabilities":{"tools":{"listChanged":false},"resources":{"subscribe":false,"listChanged":false}},
                    "serverInfo":{"name":"ariadne-studio","version":env!("CARGO_PKG_VERSION")},
                    "instructions":"Begin with studio_summary. Use studio_commands to find syntax, studio_query for measurements, studio_batch for reversible edits. Use project and revision to reject stale writes. Calculations run as jobs. Inspect, preview and explicitly apply a candidate. Atom ids start at 0, reflection rows at 1."}),
                )
            }
            "ping" => Ok(json!({})),
            "tools/list" => Ok(json!({"tools":tools(root.is_some())})),
            "tools/call" => tool(app, root, p),
            "resources/list" => Ok(
                json!({"resources":RESOURCES.map(|(uri,name,mime)|json!({"uri":uri,"name":name,"mimeType":mime}))}),
            ),
            "resources/templates/list" => Ok(json!({"resourceTemplates":[]})),
            "resources/read" => service::text(p, "uri").and_then(|uri| resource(app, uri)),
            _ => return Some(err(id, -32601, "Method not found")),
        };
        Some(match result {
            Ok(v) => json!({"jsonrpc":"2.0","id":id,"result":v}),
            Err(e) => err(
                id,
                if method == "resources/read" {
                    -32002
                } else {
                    -32602
                },
                &format!("{e:#}"),
            ),
        })
    }
}
fn jsonl(app: &mut Studio, root: Option<&Workspace>, q: &Value) -> Result<Value> {
    let mut v = call(app, root, service::text(q, "method")?, &q["params"])?;
    v["ok"] = json!(true);
    v["id"] = q["id"].clone();
    Ok(v)
}
pub fn serve(app: &mut Studio, root: Option<&Workspace>, mcp: bool) -> Result<()> {
    let mut server = Mcp::default();
    let mut out = io::stdout().lock();
    let mut input = io::stdin().lock();
    let mut bytes = vec![];
    const MAX: usize = 64 * 1024 * 1024;
    loop {
        bytes.clear();
        if std::io::Read::take(&mut input, MAX as u64 + 1).read_until(b'\n', &mut bytes)? == 0 {
            break;
        }
        if bytes.len() > MAX {
            bail!("JSON 行超过 64 MiB")
        }
        if bytes.iter().all(u8::is_ascii_whitespace) {
            continue;
        }
        let reply = match serde_json::from_slice::<Value>(&bytes) {
            Ok(q) if mcp => guarded(|| Ok(server.request(app, root, &q)))
                .unwrap_or_else(|_| Some(err(&q["id"], -32603, "Internal error"))),
            Ok(q) => Some(
                guarded(|| jsonl(app, root, &q))
                    .unwrap_or_else(|e| json!({"id":q["id"],"ok":false,"error":format!("{e:#}")})),
            ),
            Err(_) if mcp => Some(err(&Value::Null, -32700, "Parse error")),
            Err(e) => Some(json!({"ok":false,"error":e.to_string(),"id":null})),
        };
        if let Some(reply) = reply {
            serde_json::to_writer(&mut out, &reply)?;
            writeln!(out)?;
            out.flush()?
        }
        if app.closing {
            break;
        }
    }
    Ok(())
}
