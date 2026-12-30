//! Transactional session shared by the desktop UI, HTTP API and JSONL interface.
mod afix;
pub mod analyze;
pub mod appearance;
mod application;
pub mod catalogue;
pub mod commands;
pub mod edit_atoms;
mod expression;
pub mod files;
pub mod fragments;
mod hgroup;
mod hkl_tools;
pub(crate) mod hydrogen;
pub mod language;
mod perturb;
mod restraints;
pub mod script;
pub mod select;
mod sponge;
pub mod symmetry_tools;
pub(crate) mod time;
pub mod transform;
pub mod typing;
pub mod update;
mod view;

use crate::{
    crystal::*,
    density::Grid,
    geometry::{self, Packing, Replica},
    io,
    reflections::{self, Data},
};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct View {
    pub packing: Packing,
    pub style: String,
    pub radius: String,
    pub atom_scale: f64,
    pub bond_radius: f64,
    pub ellipsoid: f64,
    pub hydrogen: bool,
    pub peaks: bool,
    pub cell: bool,
    pub labels: String,
    pub axes: bool,
    pub perspective: bool,
    pub background: String,
    pub hidden: BTreeSet<usize>,
    pub parts: Vec<i32>,
    pub finish: String,
    pub bond_color: String,
    pub adp_axes: String,
    pub adp_rings: bool,
    pub element_scale: BTreeMap<String, f64>,
    pub colors: BTreeMap<String, String>,
    pub site_scale: BTreeMap<usize, f64>,
    pub site_style: BTreeMap<usize, String>,
    pub named: BTreeSet<usize>,
    pub lines: Vec<Value>,
    pub tools: Vec<Value>,
    pub mode: String,
    pub font: f64,
    pub q_scale: f64,
    pub quality: u8,
    pub orientation: Option<Value>,
    pub zoom: f64,
    pub overlays: Vec<Overlay>,
    pub h_bonds: bool,
    pub show_bonds: bool,
    pub polyhedra: bool,
    pub stereo: bool,
}
impl Default for View {
    fn default() -> Self {
        Self {
            packing: Packing::default(),
            style: "auto".into(),
            finish: "satin".into(),
            bond_color: String::new(),
            adp_axes: "off".into(),
            adp_rings: true,
            element_scale: BTreeMap::new(),
            radius: "bond".into(),
            atom_scale: 1.,
            bond_radius: 0.094,
            ellipsoid: 50.,
            hydrogen: true,
            peaks: false,
            cell: false,
            labels: "off".into(),
            axes: true,
            perspective: false,
            background: "#f0f2f1".into(),
            hidden: BTreeSet::new(),
            parts: vec![],
            colors: BTreeMap::new(),
            site_scale: BTreeMap::new(),
            site_style: BTreeMap::new(),
            named: BTreeSet::new(),
            lines: vec![],
            tools: vec![],
            mode: "select".into(),
            font: 14.,
            q_scale: 1.,
            quality: 2,
            orientation: None,
            zoom: 1.,
            overlays: vec![],
            h_bonds: false,
            show_bonds: true,
            polyhedra: false,
            stereo: false,
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Overlay {
    pub name: String,
    pub model: Arc<Model>,
    pub rot: M,
    pub offset: V,
    pub rmsd: Option<f64>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct State {
    #[serde(default)]
    pub lineage: crate::quality::history::Lineage,
    #[serde(skip)]
    pub agreement: Option<Arc<crate::quality::agreement::Table>>,
    pub model: Model,
    pub view: View,
    pub selection: Vec<usize>,
    pub picked: Vec<Replica>,
    pub data: Option<Arc<Data>>,
    pub fab: Option<Arc<String>>,
    #[serde(default)]
    pub mask: Option<Arc<crate::solvent::Record>>,
    #[serde(default)]
    pub fcf: Option<Arc<Data>>,
    #[serde(default)]
    pub listing: Option<String>,
    #[serde(default)]
    pub preferences: script::Preferences,
    #[serde(default)]
    pub macros: BTreeMap<String, String>,
    #[serde(default)]
    pub aliases: BTreeMap<String, String>,
    #[serde(default)]
    pub workspace: files::Workspace,
    #[serde(default)]
    pub variables: BTreeMap<String, String>,
    #[serde(default)]
    pub library: Arc<typing::Library>,
    #[serde(default)]
    pub typing: typing::Settings,
    #[serde(default)]
    pub saved_views: BTreeMap<String, View>,
}
impl State {
    pub fn new(model: Model, data: Option<Data>) -> Self {
        Self {
            lineage: Default::default(),
            agreement: None,
            model,
            view: View::default(),
            selection: vec![],
            picked: vec![],
            data: data.map(Arc::new),
            fab: None,
            mask: None,
            fcf: None,
            listing: None,
            workspace: Default::default(),
            preferences: Default::default(),
            library: Arc::default(),
            typing: Default::default(),
            macros: Default::default(),
            aliases: Default::default(),
            variables: Default::default(),
            saved_views: Default::default(),
        }
    }
    pub fn data(&self) -> Result<&Data> {
        self.data
            .as_deref()
            .or(self.fcf.as_deref())
            .context("请先载入 HKL 或 FCF 数据")
    }
    pub fn clear_mask(&mut self) {
        self.mask = None;
        self.fab = None;
        self.model.cards.retain(|l| io::shelx::key(l) != "ABIN")
    }
    pub fn check_mask_frame(&mut self, cell: &Cell, ops: &[Op]) {
        if (self.mask.is_some() || self.fab.is_some())
            && (self
                .model
                .cell
                .params
                .iter()
                .zip(cell.params)
                .any(|(&x, y)| (x - y).abs() > 1e-6 * x.abs().max(1.))
                || self.model.ops.len() != ops.len()
                || self
                    .model
                    .ops
                    .iter()
                    .any(|op| !ops.iter().any(|s| s.eq_mod(op))))
        {
            self.clear_mask();
            self.model.notes.push(
                "晶胞或对称性已改变。原溶剂掩膜与 FAB 留在上一版本，按新模型计算后再启用 ABIN"
                    .into(),
            );
        }
    }
    pub fn set_selection(&mut self, v: Vec<usize>) {
        self.selection = select::unique(v);
        self.picked.clear();
    }
    pub fn replace_model(&mut self, m: Model) {
        self.lineage.modified = true;
        self.agreement = None;
        self.model = m;
        self.set_selection(vec![]);
        let v = &mut self.view;
        v.hidden.clear();
        v.named.clear();
        v.site_scale.clear();
        v.site_style.clear();
        v.lines.clear();
        v.tools.clear();
        v.parts.clear();
        v.packing = Default::default();
        self.fcf = None;
        self.listing = None;
    }
    pub fn key_list(&self, ids: &[usize]) -> Vec<String> {
        ids.iter().map(|&i| self.model.atoms[i].key()).collect()
    }
    pub fn validate(&self) -> Result<()> {
        self.model.validate()?;
        self.library.validate()?;
        self.workspace.validate()?;
        self.preferences.validate()?;
        let n = self.model.atoms.len();
        ensure!(
            self.selection.iter().all(|i| *i < n)
                && self
                    .picked
                    .iter()
                    .all(|i| i.site < n && i.op < self.model.ops.len()),
            "选择已失效"
        );
        ensure!(
            self.view.overlays.len() <= 20 && self.view.lines.len() <= 10000,
            "叠合或标注数超出范围"
        );
        for d in [self.data.as_deref(), self.fcf.as_deref()]
            .into_iter()
            .flatten()
        {
            ensure!(
                d.rows.iter().all(|r| r.valid()) && matches!(d.format, 4 | 5),
                "反射数据无效"
            );
        }
        Ok(())
    }
    pub fn model_changed(&mut self) {
        self.lineage.modified = true;
        self.agreement = None;
        if self.data.is_none() {
            self.data = self.fcf.clone()
        }
        if self
            .model
            .tsc
            .as_ref()
            .is_some_and(|t| !t.compatible(&self.model))
        {
            self.model.tsc = None;
            self.model
                .notes
                .push("位点、晶胞或对称性已变化。已停用原散射表。".into())
        }
        if self.model.tsc.is_none() {
            self.model.metadata.remove("studio.tsc_hydrogens");
        }
        self.model.metrics = Metrics::default();
        self.model.xyz_cov = None;
        self.picked.clear();
        self.fcf = None;
        self.view.lines.clear();
        self.view.tools.clear();
    }
    pub fn describe(&self) -> Result<Value> {
        let m = &self.model;
        let mut focus = Vec::new();
        for r in self
            .view
            .lines
            .iter()
            .chain(&self.view.tools)
            .filter_map(|line| line["references"].as_array())
            .flatten()
            .take(120_000)
        {
            if let (Some(site), Some(op), Ok(shift)) = (
                r["site"].as_u64(),
                r["op"].as_u64(),
                serde_json::from_value::<H>(r["shift"].clone()),
            ) && site < m.atoms.len() as u64
                && op < m.ops.len() as u64
                && shift.iter().all(|x| x.unsigned_abs() < 1_000_000)
            {
                focus.push(Replica::new(m, site as usize, op as usize, shift));
            }
        }
        focus.extend_from_slice(&self.picked);
        let sc = geometry::scene_focused(m, &self.view.packing, &focus)?;
        let g = match_group(&m.ops);
        let elements = m
            .atoms
            .iter()
            .map(|a| a.el.as_str())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .map(|s| (s, ELEMENTS.get(s)))
            .collect::<BTreeMap<_, _>>();
        let mut view = serde_json::to_value(&self.view)?;
        let mut overlays = vec![];
        for overlay in &self.view.overlays {
            let scene = geometry::scene(&overlay.model, &Default::default())?;
            let pos=scene.atoms.iter().map(|a|json!({"pos":overlay.rot*a.pos+overlay.offset,"element":overlay.model.atoms[a.site].el,"label":overlay.model.atoms[a.site].key()})).collect::<Vec<_>>();
            overlays.push(
                json!({"name":overlay.name,"atoms":pos,"bonds":scene.bonds,"rmsd":overlay.rmsd}),
            );
        }
        view["overlays"] = json!(overlays);
        // Atom picks and camera controls need the summary only. The complete
        // independent-parameter records are available via refinement-summary.
        let mut display_metrics = m.metrics.clone();
        display_metrics.fit_parameters = None;
        let mut state = json!({"title":m.title,"formula":m.formula(),"volume":m.cell.volume,"density":m.density(),"params":m.cell.params,"cell_su":m.cell_su(),"has_covariance":m.xyz_cov.is_some(),
            "basis":[m.cell.a.column(0).as_slice(),m.cell.a.column(1).as_slice(),m.cell.a.column(2).as_slice()],
            "group":m.group,"number":g.map(|g|g.no),"short":g.map(|g|&g.short),"system":g.map(|g|&g.system),"z":m.z,
            "centrosymmetric":m.centrosymmetric(),"ops":m.ops.iter().map(Op::xyz).collect::<Vec<_>>(),"wavelength":m.wavelength,"metrics":display_metrics,
            "atoms":m.atoms,"keys":m.atoms.iter().map(Atom::key).collect::<Vec<_>>(),"elements":elements,
            "view":view,"scene":sc,"selection":self.selection,"picked":self.picked,"cards":m.cards,"fvar":m.fvar,"sfac":m.sfac,"unit":m.unit,"hklf":m.hklf,"omit":m.omit,
            "notes":m.notes,"bonds":m.bonds,"image_bonds":m.image_bonds,"excluded":m.exclude,"metadata":m.metadata,
            "reflections":self.data().ok().map(|d|json!({"rows":d.rows.len(),"format":d.format,"name":d.name,"notes":d.notes})),
            "has_fab":self.fab.is_some(),"has_fcf":self.fcf.is_some(),"macros":self.macros,"views":self.saved_views.keys().collect::<Vec<_>>(),
            "hbonds":if self.view.h_bonds{geometry::h_bonds(m,3.6,120.)}else{vec![]}});
        state["listing"] = json!(self.listing);
        state["has_fit_parameters"] = json!(m.metrics.fit_parameters.is_some());
        state["measurement_count"] = json!(m.measurements.len());
        match crate::native::shared::describe(m) {
            Ok(rows) => state["rotated_adp"] = json!(rows),
            Err(e) => state["adp_warning"] = json!(e.to_string()),
        }
        state["mask"]=json!(self.mask.as_ref().map(|q|json!({"program":q.source.name(),"volume":q.volume,"electrons":q.electrons,"count":q.component_count})));
        if self.view.mode.split_whitespace().next() == Some("fit") && !self.selection.is_empty() {
            match fragments::moved_ids(self, &[]) {
                Ok(ids) => state["fit_sites"] = json!(ids),
                Err(e) => state["fit_warning"] = json!(e.to_string()),
            }
        }
        state["tsc"] = json!(m.tsc.as_ref().map(|t| t.describe()));
        state["atom_library"] = json!({"environments":self.library.len(),"settings":self.typing});
        state["bond_orders"] = json!(m.bond_orders);
        state["intensity_controls"] = json!(crate::scattering::corrections(m));
        state["extended_weighting"] = json!(
            crate::weighting::Scheme::active(m)
                .is_ok_and(|q| q.0[2..] != crate::weighting::SIGMA.0[2..])
        );
        state["proposed_weighting"] = json!(crate::weighting::proposed(m));
        state["probe"] = json!(m.probe());
        state["custom_sfac"] = json!(m.nonstandard_sfac());
        Ok(state)
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Record {
    pub command: String,
    pub state: State,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Trace {
    pub command: String,
    pub message: String,
    pub revision: u64,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Session {
    #[serde(default)]
    pub refinements: Vec<crate::quality::history::Entry>,
    pub name: String,
    pub state: State,
    pub undo: Vec<Record>,
    pub redo: Vec<Record>,
    pub history: Vec<Trace>,
    pub revision: u64,
    #[serde(skip)]
    pub grid: Option<Arc<Grid>>,
    #[serde(skip)]
    pub runtime: script::Runtime,
    #[serde(skip)]
    pub gui: bool,
    #[serde(skip)]
    pub restored: bool,
    #[serde(default)]
    pub original_times: BTreeMap<String, i64>,
    #[serde(skip)]
    pub originals: BTreeMap<String, Arc<Vec<u8>>>,
}
#[derive(Default, Clone, Debug, Serialize)]
pub struct Answer {
    pub message: String,
    pub kind: String,
    pub payload: Value,
    #[serde(skip)]
    pub edit: bool,
    #[serde(skip)]
    pub keep_metrics: bool,
    #[serde(skip)]
    pub keep_map: bool,
}
impl Answer {
    pub fn say(s: impl Into<String>) -> Self {
        Self {
            message: s.into(),
            kind: "message".into(),
            ..Self::default()
        }
    }
    pub fn mutation(s: impl Into<String>) -> Self {
        Self {
            edit: true,
            ..Self::say(s)
        }
    }
    pub fn data(msg: impl Into<String>, p: impl Serialize) -> Self {
        Self {
            kind: "result".into(),
            payload: json!(p),
            ..Self::say(msg)
        }
    }
    pub fn event(s: &str, p: impl Serialize) -> Self {
        Self {
            kind: s.into(),
            payload: json!(p),
            ..Self::default()
        }
    }
    pub fn remember(mut self) -> Self {
        self.edit = true;
        self.keep_metrics = true;
        self.keep_map = true;
        self
    }
}
impl Session {
    pub fn new(name: &str, model: Model, data: Option<Data>) -> Self {
        Self {
            refinements: vec![],
            name: name.into(),
            state: State::new(model, data),
            undo: vec![],
            redo: vec![],
            history: vec![],
            revision: 1,
            grid: None,
            runtime: Default::default(),
            gui: false,
            restored: false,
            original_times: BTreeMap::new(),
            originals: BTreeMap::new(),
        }
    }
    pub fn example() -> Result<Self> {
        Self::open(
            vec![
                (
                    "Co110.res".into(),
                    include_bytes!("../../examples/Co110.res").to_vec(),
                ),
                (
                    "Co110.hkl".into(),
                    include_bytes!("../../examples/Co110.hkl").to_vec(),
                ),
            ],
            None,
        )
    }
    pub fn open(files: Vec<(String, Vec<u8>)>, block: Option<&str>) -> Result<Self> {
        ensure!(!files.is_empty(), "没有输入文件");
        let mut input = files.iter().collect::<Vec<_>>();
        input.sort_by_key(|(name, _)| match suffix(name).as_str() {
            "res" => 0,
            "ins" => 1,
            "cif" | "mcif" | "mmcif" => 2,
            "pdb" | "ent" | "xyz" | "mol" | "sdf" | "mol2" | "json" => 3,
            "crs" => 4,
            "p4p" => 5,
            "sca" => 6,
            "mtz" => 7,
            "fcf" => 8,
            _ => 10,
        });
        let (name, raw) = input[0];
        let kind = suffix(name);
        let content = if kind == "mtz" {
            std::borrow::Cow::Borrowed("")
        } else {
            String::from_utf8_lossy(raw)
        };
        let mut data = None;
        let mut fcf = None;
        let mut fab = None;
        let mut mask = None;
        let mut model = if matches!(kind.as_str(), "cif" | "mcif" | "mmcif" | "fcf") {
            let blocks = io::cif::blocks(&content)?;
            let b = if let Some(id) = block {
                blocks.iter().find(|b| b.name.eq_ignore_ascii_case(id))
            } else {
                blocks.iter().find(|b| b.site_count() > 0).or_else(|| {
                    blocks
                        .iter()
                        .find(|b| b.cell().is_ok() || !io::records::instructions(b).is_empty())
                })
            }
            .context("文件中没有可用的晶胞或结构")?;
            let mut model = io::cif::model(b)?;
            match Data::from_cif(name, b) {
                Ok(Some(d)) if kind == "fcf" => fcf = Some(Arc::new(d)),
                Ok(x) => data = x,
                Err(e) => model.notes.push(format!("反射表读取失败，{e}")),
            }
            mask = crate::solvent::Record::read(b).map(Arc::new);
            let solvent = b.val(&["shelx_fab_file"]);
            if !solvent.is_empty() {
                fab = Some(Arc::new(
                    solvent.trim_start_matches(['\r', '\n']).to_string(),
                ))
            }
            let embedded = b.val(&["iucr_refine_fcf_details", "shelx_fcf_file"]);
            if !embedded.is_empty()
                && let Ok(d) = Data::parse("embedded.fcf", embedded, 4)
            {
                fcf = Some(Arc::new(d))
            }
            if blocks.len() > 1 {
                model.notes.push(format!(
                    "已载入 data_{}，文件包含 {} 个数据块",
                    b.name,
                    blocks.len()
                ))
            }
            model
        } else if kind == "mtz" {
            let (m, d) = io::mtz::read(name, raw)?;
            data = Some(d);
            m
        } else {
            io::read(name, &content)?
        };
        if kind == "sca" || content.contains("!FORMAT=XDS_ASCII") {
            data = Some(Data::parse(name, &content, 4)?)
        }
        let mut grid = None;
        for (n, b) in input.iter().skip(1).copied() {
            match suffix(n).as_str() {
                "cif" | "mcif" | "mmcif" if kind == "res" => {
                    if let Ok(blocks) = io::cif::blocks(&String::from_utf8_lossy(b)) {
                        crate::quality::link_cif(&mut model, name, n, &blocks);
                    }
                }
                "mtz" => {
                    let (_, d) = io::mtz::read(n, b)?;
                    data = Some(d)
                }
                "crs" => {
                    let source = io::instrument::crs(&String::from_utf8_lossy(b))?;
                    io::instrument::import_faces(&mut model, &source)?;
                }
                "p4p" => {
                    let source = io::instrument::p4p(&String::from_utf8_lossy(b))?;
                    io::instrument::import_metadata(&mut model, &source, false)?;
                }
                "hkl" | "csv" | "hkl4" | "hkl5" | "sca" => {
                    data = Some(reflections::import(&String::from_utf8_lossy(b), n, &model)?)
                }
                "fcf" => fcf = Some(Arc::new(Data::parse(n, &String::from_utf8_lossy(b), 4)?)),
                "tsc" | "tscb" => {
                    ensure!(model.tsc.is_none(), "请只指定一份活动散射表");
                    model.tsc = Some(crate::tsc::Table::read(&model, n, b)?);
                }
                "fab" => {
                    let text = String::from_utf8_lossy(b).into_owned();
                    if fab.as_deref() != Some(&text) {
                        mask = crate::solvent::Record::from_fab(&text).map(Arc::new)
                    }
                    fab = Some(Arc::new(text))
                }
                "map" | "ccp4" | "mrc" => grid = Some(Arc::new(Grid::from_ccp4(&model, b)?)),
                _ => {}
            }
        }
        let mut session = Self::new(name, model, data);
        let logs = files
            .iter()
            .filter(|(file, _)| suffix(file) == "lst")
            .map(|(f, _)| f)
            .collect::<Vec<_>>();
        let stem = |n: &String| {
            n.rsplit_once('.')
                .map_or(n.as_str(), |v| v.0)
                .to_ascii_lowercase()
        };
        session.state.listing = logs
            .iter()
            .copied()
            .find(|file| logs.len() == 1 || stem(file) == stem(name))
            .cloned();
        if let Some(n) = &session.state.listing
            && let Some((_, raw)) = files.iter().find(|(key, _)| key == n)
        {
            crate::quality::link_listing(&mut session.state.model, name, n, raw);
        }
        session.state.fcf = fcf;
        session.state.fab = fab;
        session.state.mask = mask;
        session.grid = grid;
        for (n, b) in files {
            ensure!(safe_name(&n), "无效文件名 {n}");
            session.original_times.insert(n.clone(), time::now());
            session.originals.insert(n, Arc::new(b));
        }
        if let Some((_, b)) = session.originals.iter().find(|(n, _)| suffix(n) == "ata") {
            let library: typing::Library = serde_json::from_slice(b)?;
            session.state.library = Arc::new(library);
        }
        session.state.validate()?;
        Ok(session)
    }
    pub fn describe(&self) -> Result<Value> {
        let mut x = self.state.describe()?;
        x["silent"] = json!(self.state.preferences.silent);
        x["refinement_count"] = json!(self.refinements.len());
        x["current_fit"] = json!(self.state.lineage.exact());
        x["file"] = json!(self.name);
        x["revision"] = json!(self.revision);
        x["undo"] = json!(self.undo.last().map(|x| &x.command));
        x["redo"] = json!(self.redo.last().map(|x| &x.command));
        x["grid"] = json!(self.grid);
        x["history"] = json!(self.history.iter().rev().take(120).collect::<Vec<_>>());
        x["originals"] = json!(self.originals.keys().collect::<Vec<_>>());
        x["project_files"] = self.project_index()?;
        Ok(x)
    }
    pub fn checkpoint(&mut self, label: &str, previous: State) {
        crate::quality::history::Lineage::track_data(&previous, &mut self.state, self.revision + 1);
        let max_states = (300000 / (self.state.model.atoms.len().max(1))).clamp(4, 80);
        if self.undo.len() >= max_states {
            self.undo.remove(0);
        }
        self.undo.push(Record {
            command: label.into(),
            state: previous,
        });
        self.redo.clear();
        self.revision += 1;
    }
    /// Invalidate derived data before the next command can observe it, even
    /// when the outer transaction is a multi-step macro with a single undo.
    pub(crate) fn invalidate(
        &mut self,
        a: &Answer,
        collection: Option<crate::quality::Collection>,
    ) -> Result<()> {
        if a.edit {
            if !a.keep_metrics {
                crate::native::shared::refresh(&mut self.state.model)?;
                self.state.model_changed();
                if let Some(c) = collection {
                    c.restore(&mut self.state)
                }
            }
            if !a.keep_map {
                self.grid = None
            }
        }
        Ok(())
    }
    pub fn transaction(
        &mut self,
        label: &str,
        f: impl FnOnce(&mut Self) -> Result<Answer>,
    ) -> Result<Answer> {
        self.runtime.steps = 0;
        let previous_log = self.runtime.log_name.clone();
        let previous_listener = self.runtime.progress_hidden;
        let before = self.state.clone();
        let old_map = self.grid.clone();
        let result = f(self).and_then(|a| {
            self.invalidate(&a, crate::quality::Collection::snapshot(&before))?;
            if a.edit {
                self.state.validate()?
            }
            if before.view.packing.mode != self.state.view.packing.mode
                || before.view.packing.extra != self.state.view.packing.extra
                || self.state.view.packing.mode != "asu"
            {
                geometry::scene(&self.state.model, &self.state.view.packing)?;
            }
            Ok(a)
        });
        match result {
            Ok(a) => {
                if a.edit {
                    self.checkpoint(label, before)
                }
                self.log(label, &a.message);
                Ok(a)
            }
            Err(e) => {
                self.state = before;
                self.grid = old_map;
                self.runtime.log_name = previous_log;
                self.runtime.progress_hidden = previous_listener;
                self.runtime.last_error = format!("{e:#}").chars().take(4096).collect();
                Err(e)
            }
        }
    }
    pub fn log(&mut self, command: &str, message: &str) {
        self.runtime
            .record(command, message, &self.state.preferences);
        self.history.push(Trace {
            command: command.chars().take(500).collect(),
            message: message.chars().take(600).collect(),
            revision: self.revision,
        });
        if self.history.len() > 500 {
            self.history.drain(0..100);
        }
    }
    pub fn step(&mut self, redo: bool) -> Result<Answer> {
        let (from, to) = if redo {
            (&mut self.redo, &mut self.undo)
        } else {
            (&mut self.undo, &mut self.redo)
        };
        let record = from.pop().context("没有更多历史状态")?;
        let cmd = if redo { "redo" } else { "undo" };
        let a = Answer::say(format!(
            "{} {}",
            if redo { "已重做" } else { "已撤销" },
            record.command
        ));
        to.push(Record {
            command: record.command,
            state: std::mem::replace(&mut self.state, record.state),
        });
        self.grid = None;
        self.revision += 1;
        self.log(cmd, &a.message);
        Ok(a)
    }
    pub fn command(&mut self, line: &str) -> Result<Answer> {
        let line = language::logical(line);
        let line = line.trim().trim_start_matches(">>").trim();
        ensure!(!line.is_empty() && line.len() < 100_000, "命令为空或过长");
        match line.to_ascii_lowercase().as_str() {
            "undo" | "un" | "ctrl+z" => self.step(false),
            "redo" => self.step(true),
            _ => self.transaction(line, |s| commands::execute(s, line, 0)),
        }
    }
    pub fn pick(&mut self, items: &[Value]) -> Result<()> {
        ensure!(items.len() <= 100000, "选区过大");
        let m = &self.state.model;
        let mut out = vec![];
        for i in items {
            let site = i
                .as_u64()
                .or_else(|| i["site"].as_u64())
                .context("缺少位点编号")? as usize;
            let op = i["op"]
                .as_u64()
                .map(|n| n as usize)
                .unwrap_or_else(|| geometry::identity(m));
            let shift: H = if i["shift"].is_array() {
                serde_json::from_value(i["shift"].clone())?
            } else {
                [0; 3]
            };
            ensure!(
                site < m.atoms.len()
                    && op < m.ops.len()
                    && shift.iter().all(|x| x.unsigned_abs() < 1_000_000),
                "位点或对称操作无效"
            );
            out.push(Replica::new(m, site, op, shift));
        }
        self.state.selection = select::unique(out.iter().map(|q| q.site).collect());
        self.state.picked = out;
        Ok(())
    }
    pub fn attach(&mut self, name: &str, raw: Vec<u8>) -> Result<Answer> {
        ensure!(safe_name(name), "无效文件名");
        let mut k = name.to_string();
        let mut copy = 1;
        while self.originals.contains_key(&k)
            || self.state.workspace.contains(&k)
            || self
                .undo
                .iter()
                .chain(&self.redo)
                .any(|r| r.state.workspace.contains(&k))
        {
            k = format!("{copy}-{name}");
            copy += 1
        }
        let requested = name;
        let name = k.as_str();
        let a=self.transaction(&format!("attach {name}"),|s|{
            let mut msg=format!("已载入 {name}");let mut keep_map=false;
            let mut companion=false;
            match suffix(name).as_str(){
                "fcf"=>s.state.fcf=Some(Arc::new(Data::parse(name,&String::from_utf8_lossy(&raw),4)?)),
                "tsc"|"tscb"=>{
                    let tab=crate::tsc::Table::read(&s.state.model,name,&raw)?;
                    msg=format!("已载入 {name} · {} 个散射中心 · {} 个指标",tab.labels.len(),tab.count());
                    s.state.model.tsc=Some(tab);
                }
                "ata"=>{let lib:typing::Library=serde_json::from_slice(&raw)?;lib.validate()?;msg=format!("已载入 {} 个原子环境",lib.len());s.state.library=Arc::new(lib);keep_map=true;}
                "lst"=>{
                    keep_map=true;s.state.listing=Some(name.to_owned());
                    msg=if crate::quality::link_listing(&mut s.state.model,&s.name,requested,&raw){
                        format!("已核对 {name}，精修结果已补充 SHELXL 日志指标")
                    }else{format!("已附加精修日志 {name}，输入 listing 查看详情")}
                }
                "wfn"|"wfx"|"gbw"|"molden"|"fchk"|"txt"|"dat"|"tsv"|"log"|"rtf"|"cif_odt"=>{keep_map=true;msg=format!("已添加项目附件 {name}");}
                "dist"=>{ensure!(std::str::from_utf8(&raw).is_ok(),"距离表需要 UTF-8 文本");keep_map=true;}
                "fab"=>{
                    let src=String::from_utf8_lossy(&raw).into_owned();
                    crate::native::observations::solvent(&s.state.model,&src)?;
                    s.state.mask=crate::solvent::Record::from_fab(&src).map(Arc::new);
                    s.state.fab=Some(Arc::new(src));
                }
                "map"|"ccp4"|"mrc"=>{let mut grid=Grid::from_ccp4(&s.state.model,&raw)?;grid.peaks=grid.extrema(&s.state.model,20,0.5);s.grid=Some(Arc::new(grid));keep_map=true}
                "mtz"=>{let(src,d)=io::mtz::read(name,&raw)?;io::instrument::import_metadata(&mut s.state.model,&src,false)?;s.state.data=Some(Arc::new(d));s.state.fcf=None;}
                "crs"=>{
                    let source=io::read(name,&String::from_utf8_lossy(&raw))?;
                    let count=io::instrument::import_faces(&mut s.state.model,&source)?;
                    msg=format!("已附加 {name} · {count} 条晶面记录");keep_map=true
                }
                "p4p"=>{
                    let source=io::read(name,&String::from_utf8_lossy(&raw))?;
                    let count=io::instrument::import_metadata(&mut s.state.model,&source,false)?;
                    msg=format!("已补充 {count} 项实验记录");keep_map=true
                }
                "cif"|"mcif"|"mmcif"|"metacif"|"cif_od"=>{
                    let blocks=io::cif::blocks(&String::from_utf8_lossy(&raw))?;
                    let m=&mut s.state.model;
                    let linked=crate::quality::link_cif(m,&s.name,requested,&blocks);
                    let b=blocks.iter().find(|b|b.name.eq_ignore_ascii_case(&m.title)).unwrap_or(&blocks[0]);
                    if let Ok(c)=b.cell()&&c.params.iter().zip(m.cell.params).any(|(x,y)|(x-y).abs()>0.005*x.abs()){
                        msg=format!("已附加 {name}。晶胞与当前模型相差超过 0.5%，请核对来源后用 cifmerge 指定字段")
                    }else{
                        let count=io::records::merge(m,b,false)?.len();
                        msg=format!("已补充 {count} 项实验记录，源文件 {name}");
                    }
                    if linked{msg.push_str("。已核对同轮精修的 CIF 指标")}
                    keep_map=true
                }
                "hkl"|"hkl5"|"hkl4"|"csv"|"sca"=>{
                    let d=reflections::import(&String::from_utf8_lossy(&raw),name,&s.state.model)?;
                    let q=&s.state.model.metrics;
                    if s.state.data.is_none()&&s.state.mask.is_none()&&d.format!=5
                        &&s.name.rsplit_once('.').zip(requested.rsplit_once('.')).is_some_and(|((x,_),(y,_))|x.eq_ignore_ascii_case(y))
                        &&let Some(n)=q.unique.or(q.reflections)
                        &&let Ok(v)=d.stats(&s.state.model,crate::quality::friedel(&s.state.model)){
                        companion=v["unique"].as_u64()==Some(n as u64)&&q.measured.is_none_or(|k|
                            k==d.rows.len()||Some(k as u64)==v["used"].as_u64()||
                            v["multiple"]==0&&k>=n&&q.r_int.is_some()&&q.unique==Some(n));
                    }
                    msg=format!("已载入 {} 条反射",d.rows.len());
                    if companion{msg.push_str("，同名文件反射数相符，保留精修记录")}
                    s.state.data=Some(Arc::new(d));s.state.fcf=None;
                }
                "oxm"|"ascr"|"mac"|"olx"=>{
                    ensure!(raw.len()<=1_000_000&&std::str::from_utf8(&raw).is_ok()&&!raw.contains(&0),"请载入 1 MB 以内的 UTF-8 命令文件");
                    msg=format!("已添加脚本 {name}");keep_map=true
                }
                _=>bail!("请选择反射、密度、计算附件或命令文件"),
            }
            let mut a=Answer::say(msg).remember();a.keep_map=keep_map;
            if suffix(name)=="fab"&&crate::solvent::active(&s.state.model){a.keep_metrics=false}
            if matches!(suffix(name).as_str(),"hkl"|"hkl5"|"hkl4"|"csv"|"sca"|"mtz")&&s.state.mask.is_some(){
                s.state.clear_mask();
                a.message.push_str("。反射数据已替换，原掩膜保留在上一版本")
            }
            if matches!(suffix(name).as_str(),"hkl"|"hkl5"|"hkl4"|"csv"|"sca"|"mtz"|"tsc"|"tscb"){
                a.keep_metrics=companion;
                if let Some(d)=&s.state.data{
                    let old=s.state.model.hklf.split_whitespace().nth(1).and_then(|v|v.parse::<u8>().ok()).unwrap_or(4);
                    if d.format!=old{s.state.model.hklf=format!("HKLF {}",d.format)}
                }
            }
            Ok(a)
        })?;
        self.original_times.insert(k.clone(), time::now());
        self.originals.insert(k, Arc::new(raw));
        Ok(a)
    }
}
pub fn suffix(name: &str) -> String {
    name.rsplit('.')
        .next()
        .unwrap_or_default()
        .to_ascii_lowercase()
}
pub fn safe_name(n: &str) -> bool {
    !n.is_empty()
        && n != "."
        && n != ".."
        && !n.contains(['\\', '/', ':', '\0', '\r', '\n'])
        && n.len() < 512
}
