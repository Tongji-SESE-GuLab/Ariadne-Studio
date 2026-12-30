//! Archive the solvent analysis independently of the displayed density map.
//! A partial structure factor is a fixed correction during refinement.
//! Contents are assigned explicitly by the user, never inferred from charge.
use crate::{
    crystal::*,
    io::{
        cif::{self, Block},
        shelx,
    },
};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::fmt::Write;

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub enum Source {
    Studio,
    Smtbx,
    Platon,
}
impl Source {
    fn prefix(self) -> &'static str {
        match self {
            Self::Studio => "ariadne_mask",
            Self::Smtbx => "smtbx_masks",
            Self::Platon => "platon_squeeze",
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Studio => "Ariadne Studio",
            Self::Smtbx => "smtbx",
            Self::Platon => "PLATON SQUEEZE",
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Cavity {
    pub region: usize,
    pub centroid: Option<[f64; 3]>,
    pub dimension: Option<usize>,
    pub volume: f64,
    pub electrons: f64,
    pub positive: Option<f64>,
    pub negative: Option<f64>,
    pub content: Option<String>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Record {
    pub source: Source,
    pub details: String,
    pub volume: f64,
    pub electrons: f64,
    pub probe: Option<f64>,
    pub shrink: Option<f64>,
    pub step: Option<f64>,
    pub dims: Option<[usize; 3]>,
    pub cycles: Option<usize>,
    pub component_count: usize,
    pub components: Vec<Cavity>,
}
pub fn active(m: &Model) -> bool {
    m.cards.iter().any(|l| shelx::key(l) == "ABIN")
}
impl Record {
    pub fn measured(q: &Value) -> Result<Self> {
        let dims: [usize; 3] = serde_json::from_value(q["dims"].clone())?;
        let probe = q["probe"].as_f64().context("缺少探针半径")?;
        let shrink = q["shrink"].as_f64().context("缺少回缩半径")?;
        let cycles = q["iterations"]
            .as_array()
            .context("缺少掩膜迭代记录")?
            .len();
        let volume = q["volume"].as_f64().context("缺少空隙体积")?;
        let electrons = q["electrons"].as_f64().context("缺少电子计数")?;
        let details = format!(
            "Ariadne Studio {} used a rolling probe of radius {probe:.5} A\nand a shrink radius of {shrink:.5} A on a {} x {} x {} grid.\nSolvent structure factors were estimated by {cycles} cycles of phase\nrecycling with restoration of the unobserved zero-frequency term.\nThe integrated volume and electron count per unit cell were\n{volume:.4} A^3 and {electrons:.4} electrons.",
            env!("CARGO_PKG_VERSION"),
            dims[0],
            dims[1],
            dims[2]
        );
        Ok(Self {
            source: Source::Studio,
            details,
            probe: Some(probe),
            shrink: Some(shrink),
            step: q["step"].as_f64(),
            dims: Some(dims),
            cycles: Some(cycles),
            volume,
            electrons,
            component_count: q["component_count"].as_u64().unwrap_or_default() as usize,
            components: serde_json::from_value(q["components"].clone())?,
        })
    }
    pub fn read(b: &Block) -> Option<Self> {
        for source in [Source::Studio, Source::Smtbx, Source::Platon] {
            let prefix = source.prefix();
            let col = |suffix: &str| b.col(&format!("{prefix}_void_{suffix}"));
            let n = col("volume").len();
            if n == 0 || n != col("count_electrons").len() || n > 100_000 {
                continue;
            }
            let mut components = vec![];
            for i in 0..n {
                let text = |tag: &str| b.row(&[&format!("{prefix}_void_{tag}")], i);
                let val = |key: &str| number(text(key)).ok();
                let centroid = if let (Some(x), Some(y), Some(z)) =
                    (val("average_x"), val("average_y"), val("average_z"))
                {
                    Some([x, y, z])
                } else {
                    None
                };
                let content = text("content");
                components.push(Cavity {
                    region: text("nr").parse().unwrap_or(i + 1),
                    centroid,
                    volume: val("volume")?,
                    electrons: val("count_electrons")?,
                    dimension: text("dimension").parse().ok(),
                    positive: val("positive"),
                    negative: val("negative"),
                    content: (!content.is_empty()).then(|| content.to_owned()),
                });
            }
            let field = |tag: &str| b.val(&[&format!("{prefix}_{tag}")]);
            let num = |tag: &str| number(field(tag)).ok();
            let dims = field("grid")
                .split_whitespace()
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .ok()
                .and_then(|a| a.try_into().ok());
            let details = b
                .val(&[
                    &format!("{prefix}_special_details"),
                    &format!("{prefix}_details"),
                ])
                .trim()
                .to_owned();
            return Some(Self {
                source,
                details,
                probe: num("probe"),
                shrink: num("shrink"),
                step: num("step"),
                cycles: field("cycles").parse().ok(),
                dims,
                volume: num("total_volume")
                    .unwrap_or_else(|| components.iter().map(|x| x.volume).sum()),
                electrons: num("total_electrons")
                    .unwrap_or_else(|| components.iter().map(|x| x.electrons).sum()),
                component_count: field("count").parse::<usize>().unwrap_or(n).max(n),
                components,
            });
        }
        None
    }
    pub fn from_fab(f: &str) -> Option<Self> {
        let start = f
            .lines()
            .find(|l| l.trim_start().to_ascii_lowercase().starts_with("data_"))?;
        let (_, suffix) = f.split_once(start)?;
        cif::blocks(&format!("{start}{suffix}"))
            .ok()?
            .iter()
            .find_map(Self::read)
    }
    pub fn describe(&self, m: &Model, has_fab: bool) -> Value {
        let mut detail = json!(self);
        detail["kind"] = json!("mask-info");
        detail["program"] = json!(self.source.name());
        detail["active"] = json!(active(m));
        detail["has_fab"] = json!(has_fab);
        detail
    }
    pub fn assign(&mut self, id: usize, content: &str) -> Result<()> {
        ensure!(
            content.len() <= 256 && !content.chars().any(char::is_control),
            "内容请限制在 256 字节内并保持单行"
        );
        let cavity = self
            .components
            .iter_mut()
            .find(|c| c.region == id)
            .context("空隙编号不存在")?;
        cavity.content = (!matches!(content, "?" | "." | "")).then(|| content.into());
        Ok(())
    }
    pub fn write(&self, m: &Model, out: &mut String) -> Result<()> {
        let prefix = self.source.prefix();
        let studio = matches!(self.source, Source::Studio);
        if self.components.is_empty() {
            return Ok(());
        }
        if !self.details.is_empty() {
            writeln!(
                out,
                "\n_{prefix}_special_details\n{}",
                cif::quote(&self.details)
            )?
        }
        if studio {
            writeln!(
                out,
                "_{prefix}_abin {}\n_{prefix}_count {}\n_{prefix}_total_volume {:.8}\n_{prefix}_total_electrons {:.8}",
                if active(m) { "yes" } else { "no" },
                self.component_count,
                self.volume,
                self.electrons
            )?;
            for (k, v) in [
                ("probe", self.probe),
                ("shrink", self.shrink),
                ("step", self.step),
            ] {
                if let Some(v) = v {
                    writeln!(out, "_{prefix}_{k} {v}")?
                }
            }
            if let Some([a, b, c]) = self.dims {
                writeln!(out, "_{prefix}_grid '{a} {b} {c}'")?
            }
            if let Some(n) = self.cycles {
                writeln!(out, "_{prefix}_cycles {n}")?
            }
        }
        out.push_str("\nloop_\n");
        let fields = [
            "nr",
            "average_x",
            "average_y",
            "average_z",
            "volume",
            "count_electrons",
            "content",
            "dimension",
            "positive",
            "negative",
        ];
        for k in fields.iter().take(if studio { 10 } else { 7 }) {
            writeln!(out, "_{prefix}_void_{k}")?
        }
        let fmt = |x: Option<f64>| x.map_or_else(|| ".".to_string(), |v| format!("{v:.8}"));
        for x in &self.components {
            let pos = [0, 1, 2].map(|i| fmt(x.centroid.map(|v| v[i]))).join(" ");
            writeln!(out, "{} {pos} {:.8} {:.8}", x.region, x.volume, x.electrons)?;
            writeln!(out, "{}", cif::quote(x.content.as_deref().unwrap_or("?")))?;
            if studio {
                writeln!(
                    out,
                    "{} {} {}",
                    x.dimension
                        .map_or_else(|| ".".to_owned(), |d| d.to_string()),
                    fmt(x.positive),
                    fmt(x.negative)
                )?
            }
        }
        Ok(())
    }
}
