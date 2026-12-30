//! An adopted result is a project event. Keep small, immutable summaries
//! even when the more expensive undo snapshots age out. Restoring a snapshot
//! keeps the current project's files, annotations outside the model and macros.
use super::{Metrics, Selection};
use crate::{
    edit::{self, Answer, Session, State},
    io, weighting,
};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{collections::BTreeSet, sync::Arc};

#[derive(Default, Clone, Copy, Debug, Serialize, Deserialize)]
pub struct Lineage {
    pub tip: Option<u64>,
    pub modified: bool,
    pub series: u64,
}
impl Lineage {
    pub fn exact(self) -> Option<u64> {
        self.tip.filter(|_| !self.modified)
    }
    pub fn track_data(previous: &State, current: &mut State, revision: u64) {
        // A restored state already carries the ID of the original observations.
        if current.lineage.series != previous.lineage.series {
            return;
        }
        let source = |s: &State| s.data.as_ref().or(s.fcf.as_ref()).map(Arc::as_ptr);
        if source(previous) != source(current)
            || Selection::of(&previous.model) != Selection::of(&current.model)
        {
            current.lineage.series = revision;
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Entry {
    pub revision: u64,
    pub parent: Option<u64>,
    pub time: i64,
    pub engine: String,
    pub action: String,
    pub status: String,
    pub cycles: Option<u64>,
    pub unit: String,
    pub formula: String,
    pub group: String,
    pub atoms: usize,
    pub series: u64,
    pub data: Option<String>,
    pub merge: String,
    pub merge_mode: u8,
    pub weighting: Option<String>,
    pub omitted: usize,
    pub metrics: Metrics,
}
impl Entry {
    fn new(s: &State, revision: u64, parent: Option<u64>, metrics: Metrics) -> Self {
        let m = &s.model;
        let data = s.data().ok();
        let merg = m
            .cards
            .iter()
            .rev()
            .find(|q| io::shelx::key(q) == "MERG")
            .and_then(|c| c.split_whitespace().nth(1));
        let merge = if data.is_some_and(|d| d.format == 5) {
            "hklf5"
        } else if merg == Some("0") {
            "none"
        } else {
            m.metadata
                .get("studio.merge_method")
                .map_or("variance", String::as_str)
        };
        Self {
            revision,
            parent,
            time: edit::time::now(),
            engine: String::new(),
            action: "input".into(),
            status: "input".into(),
            cycles: None,
            unit: m.probe().units().into(),
            formula: m.formula(),
            group: m.group.clone(),
            atoms: m.atoms.iter().filter(|a| !a.is_q()).count(),
            series: s.lineage.series,
            data: data.map(|d| d.name.clone()),
            merge: merge.into(),
            merge_mode: if data.is_some_and(|d| d.format == 5) {
                0
            } else {
                crate::reflections::merge_mode(m)
            },
            weighting: weighting::Scheme::active(m).ok().map(|v| v.card()),
            omitted: m.omit.len(),
            metrics,
        }
    }
}

pub fn status(details: &Value) -> Value {
    let converged = details["success"].as_bool();
    let identifiable = details["metrics"]["identifiable"]
        .as_bool()
        .or_else(|| details["identifiable"].as_bool());
    let state = if details["status"] == "evaluation" {
        "evaluation"
    } else if identifiable == Some(false) {
        "rank_deficient"
    } else if converged == Some(false) {
        "not_converged"
    } else if converged == Some(true) {
        "converged"
    } else {
        "unreported"
    };
    json!({"state":state,"converged":converged.filter(|_|state!="evaluation"),"identifiable":identifiable})
}

impl Session {
    /// Called only after validation and commit in Job::apply. The outgoing
    /// state is now the last undo item, and retains its original geometry.
    pub(crate) fn record_result(&mut self, req: &crate::engine::Run, details: &Value) {
        let fit = &self.state.model.metrics;
        if !(fit.r1.is_some()
            || fit.r1_all.is_some()
            || fit.wr2.is_some()
            || fit.residual.iter().any(Option::is_some))
        {
            return;
        }
        let mut parent = self.state.lineage.tip;
        if parent.is_none()
            && let Some(prev) = self.undo.last_mut()
        {
            let q = serde_json::from_value::<Metrics>(details["baseline"]["metrics"].clone())
                .unwrap_or_else(|_| prev.state.model.metrics.clone());
            if q.r1.is_some()
                || q.r1_all.is_some()
                || q.wr2.is_some()
                || q.residual.iter().any(Option::is_some)
            {
                let id = self.revision - 1;
                let mut row = Entry::new(&prev.state, id, None, q);
                if details["baseline"]["calculated"] == true {
                    row.status = "calculated".into()
                }
                prev.state.lineage.tip = Some(id);
                prev.state.lineage.modified = false;
                self.refinements.push(row);
                parent = Some(id);
            }
        }
        let mut row = Entry::new(&self.state, self.revision, parent, fit.clone());
        row.engine = req.engine.clone();
        row.action = req.action.clone();
        row.status = status(details)["state"]
            .as_str()
            .unwrap_or("unreported")
            .into();
        row.cycles = req.options["cycles"].as_u64();
        if row.merge_mode == 1 {
            row.merge = "individual".into()
        }
        self.refinements.push(row);
        self.state.lineage.tip = Some(self.revision);
        self.state.lineage.modified = false;
    }
    pub fn refinement_history(&self) -> Value {
        let available = self
            .undo
            .iter()
            .chain(&self.redo)
            .filter_map(|r| r.state.lineage.exact())
            .chain(self.state.lineage.exact())
            .collect::<BTreeSet<_>>();
        json!({"kind":"refinement-history","current":self.state.lineage.exact(),"parent":self.state.lineage.tip,
            "revision":self.revision,"available":available,"records":self.refinements})
    }
    pub(crate) fn validate_refinements(&self) -> Result<()> {
        let mut ids = BTreeSet::new();
        let mut last = 0;
        for item in &self.refinements {
            ensure!(
                item.revision > last
                    && item.revision <= self.revision
                    && item.parent.is_none_or(|p| ids.contains(&p)),
                "精修版本顺序无效"
            );
            ids.insert(item.revision);
            last = item.revision;
        }
        for s in
            std::iter::once(&self.state).chain(self.undo.iter().chain(&self.redo).map(|r| &r.state))
        {
            ensure!(
                s.lineage.series <= self.revision && s.lineage.tip.is_none_or(|t| ids.contains(&t)),
                "精修版本引用无效"
            );
        }
        Ok(())
    }
    pub(crate) fn history_command(&mut self, args: &[&str]) -> Result<Answer> {
        match args {
            [] | ["list"] => Ok(Answer::data("精修历史", self.refinement_history())),
            ["restore", n] => {
                let id = n.parse::<u64>().context("请指定精修版本号")?;
                ensure!(
                    self.refinements.iter().any(|q| q.revision == id),
                    "没有精修版本 {id}"
                );
                ensure!(self.state.lineage.exact() != Some(id), "已在精修版本 {id}");
                let old = &self
                    .undo
                    .iter()
                    .rev()
                    .chain(self.redo.iter().rev())
                    .find(|r| r.state.lineage.exact() == Some(id))
                    .context("该版本的模型已超出撤销记录，指标仍保存在精修历史中")?
                    .state;
                let s = &mut self.state;
                s.replace_model(old.model.clone());
                s.data = old.data.clone();
                s.fcf = old.fcf.clone();
                s.fab = old.fab.clone();
                s.mask = old.mask.clone();
                s.listing = old.listing.clone();
                s.lineage = old.lineage;
                s.agreement = old.agreement.clone();
                // Per-site IDs and packing operators are model-specific.
                s.view = old.view.clone();
                let mut answer =
                    Answer::say(format!("已恢复精修版本 {id} 的模型与反射，可撤销")).remember();
                answer.keep_map = false;
                Ok(answer)
            }
            _ => bail!("refhistory [restore 版本号]"),
        }
    }
}
