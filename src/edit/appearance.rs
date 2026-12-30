//! Portable scene styling. Never persist the camera, site selections or a
//! project's hidden atoms into preferences for the next crystal.
use super::*;
use serde_json::{Value, json};
use std::path::Path;

const KEYS: &[&str] = &[
    "style",
    "radius",
    "atom_scale",
    "bond_radius",
    "ellipsoid",
    "background",
    "colors",
    "element_scale",
    "finish",
    "bond_color",
    "adp_axes",
    "adp_rings",
    "quality",
    "font",
    "q_scale",
];
pub fn settings(view: &View) -> Result<Value> {
    let mut source = serde_json::to_value(view)?;
    let mut result = json!({});
    for &key in KEYS {
        result[key] = source[key].take();
    }
    result["colors"]
        .as_object_mut()
        .unwrap()
        .retain(|symbol, _| ELEMENTS.contains_key(symbol) || symbol == "Q");
    Ok(result)
}
pub fn patch(view: &mut View, input: &Value) -> Result<()> {
    let mut value = serde_json::to_value(&*view)?;
    let params = input.as_object().context("外观参数应为对象")?;
    for (key, v) in params {
        ensure!(KEYS.contains(&key.as_str()), "未知外观参数 {key}");
        if matches!(key.as_str(), "colors" | "element_scale") {
            let mut retained = value[key].take();
            let map = retained.as_object_mut().unwrap();
            map.retain(|k, _| !ELEMENTS.contains_key(k) && k != "Q");
            for (k, c) in v.as_object().context("需要元素和取值")? {
                ensure!(ELEMENTS.contains_key(k) || k == "Q", "未知元素 {k}");
                map.insert(k.clone(), c.clone());
            }
            value[key] = retained;
        } else {
            value[key] = v.clone()
        }
    }
    let mut next: View = serde_json::from_value(value)?;
    ensure!(
        [
            "auto",
            "ball",
            "ellipsoid",
            "ortep",
            "spacefill",
            "wire",
            "sticks"
        ]
        .contains(&next.style.as_str()),
        "未知模型样式"
    );
    ensure!(
        ["satin", "matte", "gloss", "flat"].contains(&next.finish.as_str()),
        "未知材质"
    );
    ensure!(
        ["all", "selected", "off"].contains(&next.adp_axes.as_str()),
        "主轴选项无效"
    );
    ensure!(
        ["vdw", "sfil", "cov", "bond", "isoth", "isot", "pers"].contains(&next.radius.as_str()),
        "半径类型无效"
    );
    ensure!(
        (1.0..=99.99).contains(&next.ellipsoid)
            && (0.01..=20.).contains(&next.atom_scale)
            && (0.005..=1.).contains(&next.bond_radius)
            && (1..=4).contains(&next.quality)
            && (7.0..=48.).contains(&next.font)
            && (0.01..=20.).contains(&next.q_scale),
        "显示数值超出范围"
    );
    ensure!(
        next.element_scale.values().all(|v| (0.05..=8.).contains(v)),
        "元素尺寸无效"
    );
    let bg = next
        .background
        .split_whitespace()
        .map(view::color)
        .collect::<Result<Vec<_>>>()?;
    ensure!((1..=4).contains(&bg.len()), "请提供 1 至 4 个背景颜色");
    next.background = bg.join(" ");
    if !next.bond_color.is_empty() {
        next.bond_color = view::color(&next.bond_color)?
    }
    for c in next.colors.values_mut() {
        *c = view::color(c)?;
    }
    if params.contains_key("style") {
        next.site_style.clear()
    }
    *view = next;
    Ok(())
}
pub fn defaults(base: &Path, s: &mut Session) {
    if s.restored || s.revision != 1 {
        return;
    }
    let file = base.join("appearance.json");
    if !file.is_file() {
        return;
    }
    let read = || -> Result<Value> {
        ensure!(file.metadata()?.len() <= 65536, "外观文件超出范围");
        Ok(serde_json::from_slice(&std::fs::read(file)?)?)
    };
    if let Err(e) = read().and_then(|data| patch(&mut s.state.view, &data)) {
        s.state.model.notes.push(format!("默认样式读取失败 · {e}"))
    }
}
