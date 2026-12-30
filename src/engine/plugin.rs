//! studio.engine/1 plugins may describe their flat option objects with the
//! common object, scalar, enum and numeric range dialect of JSON Schema.
use super::{Config, Plugin};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{collections::BTreeSet, fs, path::Path};

fn ident(name: &str) -> bool {
    !name.is_empty()
        && name.len() <= 96
        && name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.'))
}
pub fn load(config: &mut Config, base: &Path) -> Result<()> {
    let folder = base.join("plugins");
    if folder.is_dir() {
        let mut list = vec![];
        for dir in fs::read_dir(folder)? {
            let dir = dir?;
            if !dir.file_type()?.is_dir() {
                continue;
            }
            let path = dir.path().join("manifest.json");
            if path.is_file() {
                list.push(path)
            }
        }
        list.sort();
        for path in list {
            let mut parsed: Plugin = serde_json::from_slice(&fs::read(&path)?)
                .with_context(|| format!("无法解析 {}", path.display()))?;
            if parsed.program.is_relative() {
                parsed.program = path.parent().unwrap().canonicalize()?.join(&parsed.program)
            }
            let root = path
                .parent()
                .unwrap()
                .canonicalize()?
                .to_string_lossy()
                .into_owned();
            for arg in &mut parsed.args {
                *arg = arg.replace("{plugin}", &root)
            }
            config.plugins.push(parsed)
        }
    }
    let mut taken = BTreeSet::from([
        "ariadne-pro",
        "shelxt",
        "shelxl",
        "shelxs",
        "olex2c",
        "platon",
        "nosphera2",
        "rust",
        "default",
    ]);
    for p in &config.plugins {
        ensure!(
            ident(&p.id) && p.program.is_absolute(),
            "插件 {} 需要有效编号和绝对程序路径",
            p.id
        );
        ensure!(taken.insert(&p.id), "插件标识重复或已被占用 {}", p.id);
        ensure!(
            !p.title.trim().is_empty()
                && !p.actions.is_empty()
                && p.actions.iter().all(|k| ident(k)),
            "插件 {} 的名称或动作无效",
            p.id
        );
        ensure!(
            p.actions.iter().collect::<BTreeSet<_>>().len() == p.actions.len(),
            "插件 {} 的操作重复",
            p.id
        );
        for (k, schema) in &p.schemas {
            ensure!(
                p.actions.contains(k)
                    && schema["type"] == "object"
                    && schema["properties"].is_object(),
                "插件 {} 的 {k} 参数声明无效",
                p.id
            );
            for (field, spec) in schema["properties"].as_object().unwrap() {
                ensure!(
                    ident(field)
                        && matches!(
                            spec["type"].as_str(),
                            Some("integer" | "number" | "string" | "boolean" | "array" | "object")
                        ),
                    "插件 {} 字段 {field} 无效",
                    p.id
                );
                if let Some(v) = spec.get("default") {
                    validate(field, spec, v)?
                }
            }
            if let Some(list) = schema.get("required") {
                ensure!(
                    list.as_array().is_some_and(|a| a.iter().all(|k| k
                        .as_str()
                        .is_some_and(|k| schema["properties"].get(k).is_some()))),
                    "扩展 {k} 的 required 列表无效"
                );
            }
        }
    }
    Ok(())
}
fn validate(field: &str, spec: &Value, v: &Value) -> Result<()> {
    let ok = match spec["type"].as_str().unwrap_or("") {
        "integer" => v.is_i64() || v.is_u64(),
        "number" => v.is_number(),
        "string" => v.is_string(),
        "boolean" => v.is_boolean(),
        "array" => v.is_array(),
        "object" => v.is_object(),
        _ => false,
    };
    ensure!(ok, "参数 {field} 类型错误，需要 {}", spec["type"]);
    if let Some(x) = v.as_f64() {
        if let Some(low) = spec["minimum"].as_f64() {
            ensure!(x >= low, "参数 {field} 应不小于 {low}")
        }
        if let Some(high) = spec["maximum"].as_f64() {
            ensure!(x <= high, "参数 {field} 应不大于 {high}")
        }
    }
    if let Some(list) = spec["enum"].as_array() {
        ensure!(list.contains(v), "参数 {field} 取值无效")
    }
    Ok(())
}
pub fn options(p: &Plugin, action: &str, supplied: &Value) -> Result<Value> {
    let mut o = if supplied.is_null() {
        json!({})
    } else {
        supplied.clone()
    };
    let values = o.as_object_mut().context("扩展参数应为 JSON 对象")?;
    if let Some(schema) = p.schemas.get(action) {
        let props = schema["properties"]
            .as_object()
            .context("扩展参数定义错误")?;
        for (k, spec) in props {
            if let Some(v) = spec.get("default") {
                values.entry(k.clone()).or_insert_with(|| v.clone());
            }
            if let Some(v) = values.get(k) {
                validate(k, spec, v)?;
            } else {
                ensure!(
                    !schema["required"]
                        .as_array()
                        .is_some_and(|a| a.contains(&json!(k))),
                    "缺少扩展参数 {k}"
                )
            }
        }
        if schema["additionalProperties"] == false {
            for k in values.keys() {
                ensure!(props.contains_key(k), "未知扩展参数 {k}")
            }
        }
    }
    Ok(o)
}
