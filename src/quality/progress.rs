//! The engine writes one JSON object per accepted point. Read only complete
//! lines, including on Windows where the solver still has the file open.
use super::cycles::Step;
use crate::engine::Run;
use serde_json::{Value, json};
use std::{
    fs::File,
    io::{Read, Seek, SeekFrom, Write},
    path::Path,
};

pub(crate) const FILE: &str = "progress.jsonl";

pub(crate) fn record(
    file: &mut Option<File>,
    v: &Value,
    step: usize,
    n: usize,
    p: usize,
    stage: &str,
) {
    let Some(out) = file.as_mut() else { return };
    let mut item = v.clone();
    item["stage"] = json!(stage);
    item["step"] = json!(step);
    if let Some(x) = v["chi_squared"].as_f64().filter(|_| n > p) {
        item["gof"] = json!((x / (n - p) as f64).sqrt());
    }
    // Progress is advisory. A failed status write must not change a fit.
    let mut bytes = item.to_string().into_bytes();
    bytes.push(b'\n');
    if out.write_all(&bytes).is_err() {
        *file = None
    }
}

pub(crate) fn tail(path: &Path, max: u64) -> Option<Vec<u8>> {
    let meta = path.symlink_metadata().ok()?;
    if !meta.is_file() {
        return None;
    }
    let mut file = File::open(path).ok()?;
    let skip = meta.len().saturating_sub(max);
    file.seek(SeekFrom::Start(skip)).ok()?;
    let mut buf = vec![];
    file.take(max).read_to_end(&mut buf).ok()?;
    let end = buf.iter().rposition(|&c| c == b'\n')?;
    buf.truncate(end + 1);
    if skip > 0 {
        let first = buf.iter().position(|&c| c == b'\n')?;
        buf.drain(..=first);
    }
    Some(buf)
}

fn shelxl(dir: &Path) -> Option<Vec<Step>> {
    let content = tail(&dir.join("job.lst"), 262144)?;
    let decoded = String::from_utf8_lossy(&content);
    let lines = decoded
        .lines()
        .filter(|l| l.trim_start().starts_with("wR2 =") || l.trim_start().starts_with("GooF ="))
        .collect::<Vec<_>>()
        .join("\n");
    let log = crate::io::listing::parse("job.lst", &lines).ok()?;
    let mut rows = vec![];
    for item in log["cycles"].as_array()? {
        let step = super::count(&item["cycle"])?.checked_sub(1)?;
        rows.push(Step {
            stage: if step == 0 { "initial" } else { "step" }.into(),
            cycle: step,
            step,
            wr2: item["wr2"].as_f64(),
            gof: item["gof"].as_f64(),
            ..Step::default()
        });
    }
    Some(rows)
}

pub(crate) fn read(dir: &Path, req: &Run, full: bool) -> Option<Value> {
    if !matches!(req.action.as_str(), "refine" | "joint-refine" | "har") {
        return None;
    }
    let rows = if req.engine == "shelxl" {
        shelxl(dir)?
    } else {
        let data = tail(&dir.join(FILE), 65536)?;
        let mut rows = data
            .split(|&x| x == b'\n')
            .rev()
            .filter_map(|line| serde_json::from_slice::<Step>(line).ok())
            .filter(|x| {
                matches!(
                    x.stage.as_str(),
                    "initial" | "weights" | "step" | "scan" | "outer"
                ) && [x.r1_gt, x.r1_all, x.wr2, x.gof]
                    .iter()
                    .any(Option::is_some)
            })
            .take(if full { 32 } else { 1 })
            .collect::<Vec<_>>();
        rows.reverse();
        rows
    };
    let last = rows.last()?;
    let mut progress = json!({"latest":last,"provisional":true});
    if full {
        progress["recent"] = json!(&rows[rows.len().saturating_sub(32)..])
    }
    Some(progress)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn uncommitted_records_do_not_replace_the_last_accepted_point() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(FILE);
        let mut run = Run {
            engine: "ariadne-pro".into(),
            action: "refine".into(),
            options: Value::Null,
        };
        let mut f = File::create(&path).unwrap();
        for step in 1..=38 {
            writeln!(
                f,
                "{}",
                json!({"step":step,"cycle":2,"stage":"step","wr2":0.04})
            )
            .unwrap()
        }
        write!(f, "{}", json!({"step":39,"stage":"step","wr2":0.05})).unwrap();
        let short = read(dir.path(), &run, false).unwrap();
        assert_eq!(short["latest"]["step"], 38);
        assert!(short["recent"].is_null());
        writeln!(f).unwrap();
        let long = read(dir.path(), &run, true).unwrap();
        assert_eq!(long["recent"].as_array().unwrap().len(), 32);
        assert_eq!(long["latest"]["step"], 39);
        run.engine = "shelxl".into();
        std::fs::write(dir.path().join("job.lst")," wR2 = 0.1234 before cycle   2 for 100 data and 14 / 14 parameters\n GooF = S = 1.1; Restrained GooF = 1.09 for 1 restraints\n").unwrap();
        let p = read(dir.path(), &run, false).unwrap();
        assert_eq!(p["latest"]["step"], 1);
        assert_eq!(p["latest"]["gof"], 1.1);
    }
}
