//! The abscissa counts accepted least-squares updates. A change of the
//! frozen weights can change wR2 even at unchanged coordinates. Keep each
//! such initial evaluation as a separate, explicitly marked record.
use super::{Metrics, count};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::sync::Arc;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Trace {
    pub engine: String,
    pub rows: Vec<Step>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct Step {
    pub stage: String,
    pub cycle: usize,
    pub step: usize,
    pub r1_gt: Option<f64>,
    pub r1_all: Option<f64>,
    pub wr2: Option<f64>,
    pub gof: Option<f64>,
    pub shift: Option<f64>,
    pub mean_shift: Option<f64>,
    pub shift_parameter: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chi_squared: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub restraint_sum: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_weight_change: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub evaluations: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub line: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shift_line: Option<usize>,
}

impl Trace {
    pub(crate) fn from_fit(q: &Metrics, detail: &Value, source: &str) -> Option<Arc<Self>> {
        let mut rows: Vec<Step> = if let Some(values) = detail["iteration_trace"].as_array() {
            values
                .iter()
                .map(|v| serde_json::from_value(v.clone()))
                .collect::<Result<_, _>>()
                .ok()?
        } else if detail["initial"].is_object() && detail["history"].is_array() {
            let first = Step {
                stage: "initial".into(),
                ..serde_json::from_value(detail["initial"].clone()).ok()?
            };
            let mut v = vec![first];
            if let Some(scan) = detail.get("rotor_scan").filter(|t| t.is_object()) {
                v.push(Step {
                    stage: "scan".into(),
                    ..serde_json::from_value(scan.clone()).ok()?
                });
            }
            for row in detail["history"].as_array()? {
                let step = count(&row["cycle"])?;
                v.push(Step {
                    stage: "step".into(),
                    step,
                    ..serde_json::from_value(row.clone()).ok()?
                });
            }
            v
        } else if let Some(history) = detail["history"]
            .as_array()
            .filter(|v| v.first().is_some_and(|x| x["outer_cycle"] == 0))
        {
            // Earlier Pro builds and automated jobs may report only the
            // outer iteration endpoints. Do not count them as accepted steps.
            let mut v = Vec::new();
            for row in history {
                let cycle = count(&row["outer_cycle"])?;
                v.push(Step {
                    stage: if cycle == 0 { "initial" } else { "outer" }.into(),
                    cycle,
                    restraint_sum: row["restraint_sum_squares"].as_f64(),
                    evaluations: count(&row["function_evaluations"]),
                    ..serde_json::from_value(row.clone()).ok()?
                });
            }
            v
        } else {
            return None;
        };
        if detail["status"] == "evaluation" {
            rows.truncate(1)
        }
        let dof = q
            .dof
            .or_else(|| Some(q.reflections? as i64 - q.parameters? as i64));
        if let Some(df) = dof.filter(|v| *v > 0) {
            for row in &mut rows {
                row.gof = row
                    .chi_squared
                    .filter(|v| *v >= 0.)
                    .map(|v| (v / df as f64).sqrt())
            }
        }
        // The direct final evaluation may use a different reduction order
        // than a back-substitution from the solver's weighted residuals.
        let end = rows.last_mut()?;
        if end.wr2.zip(q.wr2).is_none_or(|(x, y)| (x - y).abs() > 1e-7) {
            return None;
        }
        end.r1_gt = q.r1;
        end.r1_all = q.r1_all;
        end.wr2 = q.wr2;
        end.gof = q.gof;
        end.chi_squared = q.chi_squared.or(end.chi_squared);
        Some(Arc::new(Self {
            engine: source.into(),
            rows,
        }))
    }

    pub(crate) fn from_listing(v: &Value) -> Option<Arc<Self>> {
        let p = &v["params"];
        if p["program"] != "SHELXL" {
            return None;
        }
        let cycles = v["cycles"].as_array()?;
        let first = cycles.first()?;
        let mut rows = vec![Step {
            stage: "initial".into(),
            wr2: first["wr2"].as_f64(),
            gof: first["gof"].as_f64(),
            line: count(&first["line"]),
            ..Step::default()
        }];
        // The factor before cycle k+1 describes the model produced by
        // cycle k. The signed displacement printed in cycle k belongs to k.
        for (i, row) in cycles.iter().enumerate() {
            if row["active"] == 0 {
                break;
            }
            let cycle = count(&row["cycle"])?;
            let next = cycles
                .get(i + 1)
                .filter(|r| count(&r["cycle"]) == cycle.checked_add(1));
            let last = i + 1 == cycles.len();
            let param = row["parameter"].as_str().map(|name| {
                format!("{} {}", row["atom"].as_str().unwrap_or_default(), name)
                    .trim()
                    .to_owned()
            });
            rows.push(Step {
                stage: "step".into(),
                cycle,
                step: cycle,
                wr2: if last {
                    p["wR2"].as_f64()
                } else {
                    next.and_then(|r| r["wr2"].as_f64())
                },
                gof: if last {
                    p["S"].as_f64()
                } else {
                    next.and_then(|r| r["gof"].as_f64())
                },
                shift: row["shift_esd"].as_f64().map(f64::abs),
                mean_shift: row["mean_shift_esd"].as_f64().map(f64::abs),
                shift_parameter: param,
                shift_line: count(&row["shift_line"]),
                line: next.and_then(|r| count(&r["line"])),
                ..Step::default()
            });
        }
        let end = rows.last_mut()?;
        end.r1_gt = p["R1"].as_f64();
        end.r1_all = p["R1all"].as_f64();
        end.wr2 = p["wR2"].as_f64().or(end.wr2);
        end.gof = p["S"].as_f64().or(end.gof);
        Some(Arc::new(Self {
            engine: "SHELXL".into(),
            rows,
        }))
    }
}
