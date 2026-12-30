//! SHELXL and Studio least-squares listings. Values belong to the named run,
//! and therefore never overwrite statistics in a subsequently edited model.
use crate::{
    edit::{Answer, Session, suffix},
    io::cif,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::sync::LazyLock;

macro_rules! capture {
    ($pattern:literal,$text:expr) => {{
        static PATTERN: LazyLock<regex::Regex> =
            LazyLock::new(|| regex::Regex::new($pattern).unwrap());
        PATTERN.captures($text)
    }};
}
fn number(v: &str) -> Value {
    let v = v.trim_matches([',', ';', '*']);
    if let Ok(n) = v.parse::<i64>() {
        return json!(n);
    }
    json!(v.parse::<f64>().ok().filter(|n| n.is_finite()))
}
fn numeric(line: &str) -> Vec<Value> {
    line.split_whitespace().map(number).collect()
}

pub fn parse(name: &str, body: &str) -> Result<Value> {
    ensure!(
        body.len() <= 64 * 1024 * 1024,
        "精修日志超过 64 MiB，请打开对应任务的单轮记录"
    );
    let native = body.trim_start().starts_with("Ariadne Studio / Rust");
    let mut params = json!({});
    let mut cycles: Vec<Value> = vec![];
    let mut outliers = Vec::new();
    let mut warnings = Vec::new();
    let mut restraints = Vec::new();
    let mut axes = Vec::new();
    let mut extrema = Vec::new();
    let mut shell = Vec::new();
    let mut by_amplitude = Vec::new();
    let mut bins: &mut Vec<Value> = &mut shell;
    let mut globals = std::collections::BTreeMap::new();
    let mut correlations: Vec<(String, String, f64)> = vec![];
    let mut section = "";
    let mut weights = vec![];
    if native {
        params["program"] = json!("Ariadne Studio / Rust")
    }
    for (idx, source) in body.lines().enumerate() {
        let n = idx + 1;
        let l = source.trim();
        if l.is_empty() || l.len() > 4096 || l.starts_with("REM ") || l.starts_with("TITL ") {
            continue;
        }
        if l.starts_with("Largest correlation matrix elements") {
            section = "correlations";
            correlations.clear();
            continue;
        }
        if section == "correlations" {
            // SHELXL may print three pairs in the same line, with one or
            // two words for each parameter. Split at the signed coefficient.
            static RHO: LazyLock<regex::Regex> =
                LazyLock::new(|| regex::Regex::new(r"(?:^|\s)([+-]?[01]\.\d{3,6})\s+").unwrap());
            let hits = RHO.captures_iter(l).collect::<Vec<_>>();
            if l.contains(" / ") && !hits.is_empty() {
                for (i, hit) in hits.iter().enumerate() {
                    let start = hit.get(0).unwrap().end();
                    let end = hits
                        .get(i + 1)
                        .map_or(l.len(), |v| v.get(0).unwrap().start());
                    if start >= end {
                        continue;
                    }
                    if let Some((a, b)) = l[start..end].split_once(" / ")
                        && let Ok(x) = hit[1].parse::<f64>()
                        && x.abs() <= 1.
                    {
                        correlations.push((a.trim().into(), b.trim().into(), x))
                    }
                }
                continue;
            }
            section = ""
        }
        if native {
            if let Some(t) = l.strip_prefix("Proposed WGHT ") {
                weights = numeric(t.split('(').next().unwrap_or(t));
            } else if let Some(c) = capture!(
                r"^R1\(I > 2 sigma\)\s*=\s*(?:Some\()?([0-9.eE+-]+|None)\)?\s+wR2\s*=\s*(\S+)\s+S\s*=\s*(?:Some\()?([0-9.eE+-]+|None)",
                l
            ) {
                params["R1"] = number(&c[1]);
                params["wR2"] = number(&c[2]);
                params["S"] = number(&c[3]);
            } else if let Some(c) =
                capture!(r"^observations\s+(\d+)\s+rank\s+(\d+)/(\d+)\s+(.+)", l)
            {
                params["ref_used"] = number(&c[1]);
                params["rank"] = number(&c[2]);
                params["param_n"] = number(&c[3]);
                params["termination"] = json!(c[4].trim());
            } else if l.starts_with(|x: char| x.is_ascii_digit()) {
                let v = numeric(l);
                if v.len() == 6 && v.iter().all(Value::is_number) {
                    cycles.push(json!({"cycle":v[0],"diffraction":v[1],"restraint_loss":v[2],"max_step":v[3],"scale":v[4],"damping":v[5],"line":n}))
                }
            }
            continue;
        }
        if l.contains("SHELXL") && l.contains("REFINEMENT") {
            params["program"] = json!("SHELXL")
        }
        if l.contains("Sheldrick")
            && let Some((_, v)) = l.rsplit_once("Version ")
        {
            params["version"] = json!(v.split_whitespace().next())
        }
        if l.contains("F(000)")
            && let Some(c) = capture!(r"F\(000\)\s*=\s*(\S+)\s+Mu\s*=\s*(\S+).*Rho\s*=\s*(\S+)", l)
        {
            params["F000"] = number(&c[1]);
            params["Mu"] = number(&c[2]);
            params["Rho"] = number(&c[3]);
            continue;
        }
        if let Some(c) = capture!(
            r"(?i)^([0-9]+)\s+(reflections read|unique reflections,|reflections merged)",
            l
        ) {
            params[if c[2].eq_ignore_ascii_case("reflections read") {
                "ref_total"
            } else {
                "ref_unique"
            }] = number(&c[1]);
            continue;
        }
        if let Some(c) = capture!(r"(?i)^R\(int\)\s*=\s*(\S+)\s+R\(sigma\)\s*=\s*(\S+)", l) {
            params["Rint"] = number(&c[1]);
            params["Rsig"] = number(&c[2]);
            if l.contains("Friedel opposites") {
                params["friedel_merged"] = json!(l.contains("opposites merged"))
            }
            continue;
        }
        if let Some(c) = capture!(
            r"(?i)^wR2\s*=\s*(\S+)\s+before cycle\s+(\d+)\s+for\s+(\d+)\s+data and\s+(\d+)(?:\s*/\s*(\d+))?\s+parameters",
            l
        ) {
            let total = number(c.get(5).map_or(&c[4], |v| v.as_str()));
            params["param_n"] = total.clone();
            params["ref_used"] = number(&c[3]);
            cycles.push(json!({"cycle":number(&c[2]),"wr2":number(&c[1]),"active":number(&c[4]),"parameters":total,"line":n}));
            section = "";
            continue;
        }
        if let Some(c) = capture!(
            r"(?i)^(?:wR2\s*=\s*([^,\s]+),?\s+)?GooF\s*=\s*(?:S\s*=\s*)?([0-9.*]+)[,;]?\s+Restrained GooF\s*=\s*([0-9.*]+)(?:\s+for\s+(\d+)\s+restraints)?",
            l
        ) {
            params["S"] = number(&c[2]);
            params["rS"] = number(&c[3]);
            if let Some(w) = c.get(1) {
                params["wR2"] = number(w.as_str())
            } else if let Some(last) = cycles.last_mut() {
                last["gof"] = params["S"].clone();
                last["restrained_gof"] = params["rS"].clone()
            }
            if let Some(v) = c.get(4) {
                params["restraints"] = number(v.as_str())
            }
            continue;
        }
        // The later R1 for a merged Fourier synthesis is a different observable.
        if let Some(c) = capture!(
            r"(?i)^R1\s*=\s*(\S+)\s+for\s+(\d+)\s+Fo\s*>.+?\s+and\s+(\S+)\s+for all\s+(\d+)",
            l
        ) {
            params["R1"] = number(&c[1]);
            params["ref_4sig"] = number(&c[2]);
            params["R1all"] = number(&c[3]);
            params["ref_used"] = number(&c[4]);
            section = "";
            continue;
        }
        if let Some(c) = capture!(r"(?i)^R1\s*=\s*(\S+).*after merging for Fourier", l) {
            params["R1_fourier"] = number(&c[1]);
            continue;
        }
        if let Some(c) = capture!(
            r"(?i)^Mean shift/(?:esd|su)\s*=\s*(\S+)\s+Maximum\s*=\s*(\S+)\s+for\s+(\S+)(?:\s+(\S+))?",
            l
        ) {
            params["mean_shift/esd"] = number(&c[1]);
            params["max_shift/esd"] = number(&c[2]);
            params["max_shift/esd_parameter"] = json!(&c[3]);
            params["max_shift/esd_object"] = json!(c.get(4).map(|x| x.as_str()));
            if let Some(last) = cycles.last_mut() {
                last["mean_shift_esd"] = params["mean_shift/esd"].clone();
                last["shift_line"] = json!(n);
                last["shift_esd"] = params["max_shift/esd"].clone();
                last["parameter"] = params["max_shift/esd_parameter"].clone();
                last["atom"] = params["max_shift/esd_object"].clone()
            }
            continue;
        }
        if let Some(c) = capture!(
            r"(?i)^Max\. shift\s*=\s*(\S+)\s+A\s+for\s+(\S+)\s+Max\. dU\s*=\s*(\S+)\s+for\s+(\S+)",
            l
        ) {
            params["max_shift"] = number(&c[1]);
            params["max_shift_object"] = json!(&c[2]);
            params["max_du"] = number(&c[3]);
            params["max_du_object"] = json!(&c[4]);
            continue;
        }
        if let Some(c) = capture!(
            r"^\d+\s+([-0-9.]+)\s+([-0-9.]+)\s+([-0-9.]+)\s+(OSF|EXTI|BASF|FVAR|SWAT)(?:\s+(\S+))?$",
            l
        ) {
            let Some(x) = number(&c[1]).as_f64() else {
                continue;
            };
            let Some(sigma) = number(&c[2]).as_f64() else {
                continue;
            };
            let k = c[4].to_ascii_lowercase();
            let i = c.get(5).map_or("", |m| m.as_str());
            let key = if i.is_empty() {
                k.clone()
            } else {
                format!("{k}_{i}")
            };
            let digits = c[1].split_once('.').map_or(0, |(_, v)| v.len().min(10));
            params[&key] = json!(cif::with_su(x, sigma, digits, false));
            params[format!("{k}_val{i}")] = json!(x);
            globals.insert(
                key.clone(),
                json!({"name":key,"value":x,"su":sigma,"shift_esd":number(&c[3]),"line":n}),
            );
            continue;
        }
        if let Some(c) = capture!(
            r"(?i)^Flack x(?: parameter)?\s*=\s*(\S+)(?:\s+esd\s*=\s*(\S+))?",
            l
        ) {
            params["flack"] = if c.get(2).is_some() {
                json!(cif::with_su(c[1].parse()?, c[2].parse()?, 4, false))
            } else {
                json!(&c[1])
            };
            continue;
        }
        if l.contains("Parsons")
            && l.contains("quotient")
            && let Some(c) = capture!(r"^([-0-9.]+(?:\([0-9]+\))?)\s+from\s+(\d+)", l)
        {
            params["parson"] = json!(&c[1]);
            params["quotients"] = number(&c[2]);
            continue;
        }
        if let Some(c) = capture!(
            r"^(Highest peak|Deepest hole)\s*([-0-9.]+)\s+at\s+(\S+)\s+(\S+)\s+(\S+)",
            l
        ) {
            let k = if c[1].starts_with("Highest") {
                "peak"
            } else {
                "hole"
            };
            params[k] = number(&c[2]);
            extrema.push(json!({"type":k,"height":params[k],"frac":[number(&c[3]),number(&c[4]),number(&c[5])],"line":n}));
            continue;
        }
        if let Some(c) = capture!(r"^(\d+)\s+atoms may be split and\s+(\d+)\s+atoms NPD", l) {
            params["split"] = number(&c[1]);
            params["npd"] = number(&c[2]);
            section = "";
            continue;
        }
        if l.starts_with("Recommended weighting scheme")
            && let Some((_, v)) = l.split_once("WGHT")
        {
            weights = numeric(v);
            section = "";
            continue;
        }
        if l.starts_with("**")
            && !l.contains("etc. **")
            && !l.contains("times are only approximate")
            && l.chars().any(char::is_alphabetic)
            && warnings.len() < 500
        {
            warnings.push(json!({"line":n,"message":l}))
        }
        if l.starts_with("Disagreeable restraints before cycle") {
            restraints.clear();
            section = "restraints";
            continue;
        }
        if section == "restraints" {
            if l.starts_with("Observed") || l.starts_with("Target") {
                continue;
            }
            let t = l.split_whitespace().collect::<Vec<_>>();
            let head = t.iter().take_while(|x| number(x).is_number()).count();
            if (2..=4).contains(&head) && head < t.len() {
                let error = number(t[head - 2]);
                let sd = number(t[head - 1]);
                let z = error
                    .as_f64()
                    .zip(sd.as_f64())
                    .and_then(|(v, s)| (s > 0.).then_some(v / s));
                if restraints.len() < 10000 {
                    restraints.push(json!({"instruction":t[head..].join(" "),"observed":(head==4).then(||number(t[0])),"target":(head>=3).then(||number(t[head-3])),"error":error,"sigma":sd,"z":z,"line":n}))
                }
                continue;
            } else {
                section = ""
            }
        }
        if l.starts_with("Principal mean square atomic displacements") {
            section = "u";
            continue;
        }
        if l.starts_with("Most Disagreeable Reflections") {
            section = "await_outliers";
            continue;
        }
        if section == "await_outliers" && l.contains("Error/esd") && l.contains("Fc/Fc") {
            section = "outliers";
            continue;
        }
        if l.starts_with("Fc/Fc(max)") || l.starts_with("Resolution(A)") {
            section = "bins";
            bins = if l.starts_with("Fc/Fc") {
                &mut by_amplitude
            } else {
                &mut shell
            };
            let ends = l.split_whitespace().skip(1).map(number).collect::<Vec<_>>();
            *bins = ends
                .windows(2)
                .map(|p| json!({"from":p[0],"to":p[1]}))
                .collect();
            continue;
        }
        if section == "bins" {
            let (key, k) = if l.starts_with("Number in group") {
                ("count", 3)
            } else if l.starts_with("GooF ") {
                ("gof", 1)
            } else if l.starts_with("K ") {
                ("ratio", 1)
            } else if l.starts_with("R1 ") {
                ("r1", 1)
            } else {
                section = "";
                continue;
            };
            for (row, v) in bins.iter_mut().zip(l.split_whitespace().skip(k)) {
                row[key] = number(v)
            }
        } else if section == "outliers" {
            let fields = l.replace('*', " ");
            let v = numeric(&fields);
            if v.len() >= 8 && v[..3].iter().all(Value::is_i64) {
                if outliers.len() < 10000 {
                    outliers.push(json!({"hkl":&v[..3],"i":v[3],"ic":v[4],"error_esd":v[5],"relative":v[6],"d":v[7],"flagged":l.contains('*'),"line":n}))
                }
            } else {
                section = ""
            }
        } else if section == "u" {
            let v = l.split_whitespace().collect::<Vec<_>>();
            if v.len() >= 4 && v[..3].iter().all(|s| number(s).is_number()) {
                if axes.len() < 10000 {
                    axes.push(json!({"atom":v[3],"u":[number(v[0]),number(v[1]),number(v[2])],"npd":v[..3].iter().any(|v|v.parse::<f64>().is_ok_and(|x|x<=0.)),"line":n}))
                }
            } else {
                section = ""
            }
        }
    }
    ensure!(
        params.as_object().is_some_and(|s| !s.is_empty()) || !cycles.is_empty(),
        "未识别到 SHELXL 或 Studio 最小二乘日志"
    );
    correlations.sort_by(|a, b| b.2.abs().total_cmp(&a.2.abs()));
    Ok(
        json!({"kind":"listing","file":name,"correlations":correlations,"params":params,"cycles":cycles,"restraints":restraints,"warnings":warnings,"extrema":extrema,"outliers":outliers,"axes":axes,"shells":shell,"amplitude":by_amplitude,"globals":globals.into_values().collect::<Vec<_>>(),"weight":weights}),
    )
}
pub fn query(session: &Session, key: &str, source: Option<&str>) -> Result<Answer> {
    let file = source.or(session.state.listing.as_deref());
    let result = if let Some(file) = file {
        ensure!(suffix(file) == "lst", "请选择 .lst 文件");
        let b = session
            .originals
            .get(file)
            .context("请附加指定的 LST 文件")?;
        parse(file, &String::from_utf8_lossy(b))?
    } else {
        Value::Null
    };
    if key.is_empty() {
        ensure!(!result.is_null(), "请先附加精修日志 .lst");
        return Ok(Answer::data(
            format!("精修日志 · {}", file.unwrap()),
            result,
        ));
    }
    let v = result["params"]
        .as_object()
        .and_then(|p| p.iter().find(|(k, _)| k.eq_ignore_ascii_case(key)))
        .map(|(_, v)| v.clone())
        .unwrap_or(Value::Null);
    Ok(Answer::data(
        if v.is_null() {
            "n/a".into()
        } else if let Some(x) = v.as_str() {
            x.into()
        } else {
            v.to_string()
        },
        v,
    ))
}
