//! One set of operation definitions for discovery over JSONL, MCP and HTTP.
//! Keep wire names independent of implementation names.
use crate::{
    edit::{self, Answer, Session},
    project,
    service::{self, Studio},
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{
    fs,
    path::{Path, PathBuf},
};

pub const TEXT_FORMATS: &[&str] = &[
    "cif",
    "full-cif",
    "geometry-cif",
    "ins",
    "res",
    "p4p",
    "crs",
    "xyz",
    "visible-xyz",
    "cluster-xyz",
    "har-cif",
    "pdb",
    "mmcif",
    "mol",
    "sdf",
    "mol2",
    "csv",
    "json",
    "hkl",
    "fcf",
    "fab",
    "tsc",
    "ata",
    "reflections",
    "history",
    "macros",
    "session",
    "html",
    "validation",
    "metacif",
    "publication",
];
pub const BINARY_FORMATS: &[&str] = &[
    "ariadne",
    "bundle",
    "cifextract",
    "deposit",
    "docx",
    "tables",
    "tscb",
    "simulated-hkl",
    "mtz",
    "unmerged-mtz",
    "ccp4",
    "grid",
    "reciprocal",
    "surface",
    "obj",
    "job",
    "original",
    "project-file",
    "snapshot",
];

pub struct Operation {
    pub name: &'static str,
    pub description: &'static str,
    pub readonly: bool,
    pub schema: Value,
}
fn operation(
    name: &'static str,
    description: &'static str,
    readonly: bool,
    mut props: Value,
    required: &[&str],
) -> Operation {
    props["project"] =
        json!({"type":"string","description":"Expected document id. Reject a stale request."});
    props["revision"] =
        json!({"type":"integer","minimum":1,"description":"Expected document revision."});
    Operation {
        name,
        description,
        readonly,
        schema: json!({"type":"object","properties":props,"required":required}),
    }
}
pub fn operations() -> Vec<Operation> {
    let mut ops = vec![];
    let string = json!({"type":"string"});
    let integer = json!({"type":"integer","minimum":0});
    let number = json!({"type":"number"});
    let boolean = json!({"type":"boolean"});
    let object = json!({"type":"object"});
    let array = |items: &Value| json!({"type":"array","items":items});
    let numbers = |n: usize| json!({"type":"array","items":number,"minItems":n,"maxItems":n});
    let files = json!({"files":{"type":"array","minItems":1,"items":{"type":"object","properties":{"name":string,"content":string},"required":["name","content"]}},"block":string});
    let patch = json!({"site":integer,"label":string,"el":string,"p":numbers(3),"u":number,"aniso":numbers(6),"occ":number,"part":{"type":"integer"},"resi":string,"afix":{"type":"integer"},"fixed":{"type":"array","items":boolean,"minItems":5,"maxItems":5}});
    let mut changes = patch.clone();
    changes["patches"] = array(&json!({"type":"object","properties":patch,"required":["site"]}));
    for (name, desc) in [
        ("hello", "Application, engines, commands and current scene"),
        ("schema", "OpenAPI 3.1 description of the running service"),
        (
            "summary",
            "Active document, provenance, cell, site counts, selection and fit",
        ),
        (
            "state",
            "Full scene, view, atoms, restraints and undo status",
        ),
        (
            "refinement-history",
            "Adopted refinements with parent revisions, metrics, reflection series and restorable models",
        ),
        (
            "changes",
            "Session sequence for shared client synchronization and latest job id",
        ),
        ("projects", "List open documents"),
        (
            "project-files",
            "Folders, original inputs and revisioned products in the active document",
        ),
        (
            "originals",
            "Names of source files preserved in the current project",
        ),
        ("engines", "Installed engines, actions and defaults"),
        ("groups", "Space-group settings and operations"),
        ("elements", "Scattering factors and chemical properties"),
        (
            "publication",
            "Review CIF items, SHELX attachments, data quality and model checks",
        ),
        (
            "validate",
            "Check crystallographic and geometric consistency",
        ),
        (
            "jobs",
            "Recent calculation statuses with progress.latest for active refinements",
        ),
        ("snapshots", "List saved local revisions"),
        ("archive", "Project format and size in bytes"),
    ] {
        ops.push(operation(name, desc, true, json!({}), &[]))
    }
    ops.push(operation("refinement-residuals","Final work weights, observed and calculated intensities, residuals, equal-volume shells and relative-amplitude bins. Supply preview_id for a candidate, calculate for a new evaluation, or the one-based fit index to retrieve its original observations. min_abs filters on abs(sqrt(w) (I-Ic)). points returns [index,sin(theta)/lambda,I,Ic,weighted,standard,hkl].",true,json!({"calculate":boolean,"preview_id":string,"points":boolean,"start":integer,"size":{"type":"integer","minimum":1,"maximum":5000},"index":{"type":"integer","minimum":1},"shell":{"type":"integer","minimum":1,"maximum":10},"amplitude":{"type":"integer","minimum":1,"maximum":10},"min_abs":{"type":"number","minimum":0},"order":{"enum":["weighted","sigma","index","intensity","d"]}}),&[]));
    ops.push(operation("refinement-summary","Refinement statistics, merging R factors and signed Fo-Fc extrema with source and nearest atom. metrics.trace records accepted updates and changes of weights. metrics.fit_parameters contains physical terms, uncertainties, weights, correlations and signed independent parameter shifts. stats.shells contains resolution diagnostics. stats.rint_groups ranks contributions to the Rint numerator. Supply preview_id for a refinement candidate and its original data. Set calculate for a fresh evaluation without editing the model.",true,json!({"calculate":boolean,"preview_id":string}),&[]));
    for (name, desc) in [
        (
            "open",
            "Open UTF-8 structure and optional data files in a new document",
        ),
        ("blocks", "List data blocks in a CIF"),
        (
            "attach",
            "Attach reflection, mask, map or instrument data to this document",
        ),
        ("overlay", "Load a reference structure for alignment"),
    ] {
        ops.push(operation(
            name,
            desc,
            name == "blocks",
            files.clone(),
            &["files"],
        ))
    }
    ops.push(operation("manage-file","Use or edit a project file. Source @ names the current model for conversion. Original inputs are read-only.",false,
        json!({"source":string,"target":string,"action":{"enum":["convert","copy","rename","delete","mkdir","chdir","open","overlay","attach","importfrag","update","update-preview"]},"block":string,"options":array(&string)}),&["action","source"]));
    let mut fragment = files.clone();
    fragment["options"] = array(&string);
    ops.push(operation("update-preview","Verify crystal frame and site identities and inspect external coordinates, occupancies and ADPs. Use options ['-xyz'] to limit to coordinates.",true,fragment.clone(),&["files"]));
    ops.push(operation("update","Apply a checked parameter update to matching sites. Active reflections, measurements and local restraint instructions stay in the project. Use options ['-xyz'] for coordinates only.",false,fragment.clone(),&["files"]));
    ops.push(operation("importfrag","Import a molecule or FRAG block into the model. Optional flags include -at=x,y,z, -o=0.5, -p=1, -d, -a=6 and -i",false,fragment,&["files"]));
    for (name, desc, readonly) in [
        (
            "job",
            "Job details, log, results and generated files. While fitting, progress.latest and progress.recent hold provisional accepted steps.",
            true,
        ),
        (
            "job-progress",
            "Compact task status with up to 32 provisional accepted steps. Fetch the full job after completion.",
            true,
        ),
        (
            "job-map",
            "Display an Ariadne Do CCP4 map in its unmodified source document",
            false,
        ),
        (
            "open-workflow",
            "Open a completed workflow including intermediate fits as a separate document",
            false,
        ),
        ("switch", "Activate a document by id", false),
        ("close", "Close a document by id", false),
        (
            "restore",
            "Restore a saved snapshot as a new document",
            false,
        ),
    ] {
        ops.push(operation(
            name,
            desc,
            readonly,
            json!({"id":string}),
            &["id"],
        ))
    }
    ops.push(operation(
        "cancel",
        "Stop the specified job or the latest active task of the current document",
        false,
        json!({"id":string}),
        &[],
    ));
    ops.push(operation("preview","Inspect a candidate. Set difference on the primary refinement to compute an isolated Fo-Fc map. Use the returned preview_id to download its surface.",true,json!({"id":string,"candidate":string,"difference":boolean}),&["id"]));
    ops.push(operation(
        "apply",
        "Adopt a calculation result in its original, unchanged document",
        false,
        json!({"id":string,"candidate":string}),
        &["id"],
    ));
    for (name, desc) in [
        (
            "interpret",
            "Resolve shorthand, Chinese and SHELX input and preview the affected sites and instructions",
        ),
        ("query", "Execute a read-only command on a copy"),
        (
            "command",
            "Execute a single command. Engine, file and wait commands return requests for the client to handle. A wait payload supplies ms or a document-bound job id",
        ),
    ] {
        ops.push(operation(
            name,
            desc,
            name != "command",
            json!({"line":string}),
            &["line"],
        ))
    }
    ops.extend([
        operation("appearance","Update presentation without changing model revision. Save selected styling for future documents",false,json!({"settings":object,"reset":boolean,"save_default":boolean}),&[]),
        operation("favorite","Pin or unpin an entry in the local command reference",false,json!({"key":string,"enabled":boolean}),&["key","enabled"]),
        operation("commands","Find commands by name or topic",true,json!({"query":string}),&[]),
        operation("sites","Page through asymmetric-unit sites. Optional selector uses the sel syntax without sel",true,json!({"selector":string,"start":integer,"size":integer}),&[]),
        operation("reflections","Observed reflections by index, strength, omission or equal-volume resolution shell (1 to 10). Row index starts at 1. merge_only keeps included non-absent observations. Supply preview_id for the observations used by a refinement candidate.",true,json!({"preview_id":string,"hkl":{"type":"array","maxItems":3,"items":{"type":["integer","null"]}},"start":integer,"size":integer,"filter":{"enum":["absences","omitted","weak","strong","negative","overlap","all"]},"summary":boolean,"equivalent":boolean,"friedel":boolean,"merge_only":boolean,"merge_friedel":boolean,"shell":{"type":"integer","minimum":1,"maximum":10}}),&[]),
        operation("text","Export a UTF-8 text representation",true,json!({"format":{"enum":TEXT_FORMATS}}),&["format"]),
        operation("compare","Compare to the last edit or to a job by id",true,json!({"id":string}),&[]),
        operation("run","Submit an isolated calculation. Use engines to discover actions. Results require apply. For workflow use engine studio and options {source, label, args}",false,json!({"engine":string,"action":string,"options":object,"wait":boolean}),&["action"]),
        operation("script","Evaluate a UTF-8 project command file as one edit. dry_run executes a private copy and returns a per-line report.",false,json!({"source":string,"args":array(&string),"label":string,"dry_run":boolean,"allow_jobs":boolean,"serial":integer}),&["source"]),
        operation("save-script","Save a new command file in the project. Does not execute it.",false,json!({"source":string,"path":string}),&["source","path"]),
        operation("batch","Execute commands atomically with one undo step. dry_run previews the outcome",false,json!({"lines":array(&string),"label":string,"dry_run":boolean}),&["lines"]),
        operation("select","Select zero-based sites or image objects with site, op and shift",false,json!({"items":array(&json!({"oneOf":[integer,{"type":"object","properties":{"site":integer,"op":integer,"shift":{"type":"array","items":{"type":"integer"},"minItems":3,"maxItems":3}},"required":["site"]}]}))}),&["items"]),
        operation("edit","Change a zero-based site or an atomic group of patches",false,changes,&[]),
        operation("metadata","Edit crystal, composition and CIF metadata",false,json!({"cell":numbers(6),"title":string,"group":string,"probe":{"enum":["xray","electron","neutron"]},"wavelength":number,"z":number,"composition":string,"tables":array(&json!({"type":"object","properties":{"fields":array(&string),"rows":array(&array(&string))},"required":["fields","rows"]})),"fields":object}),&[]),
        operation("camera","Set the local camera quaternion, target and zoom",false,json!({"orientation":{"type":"object","properties":{"quaternion":numbers(4),"target":numbers(3)},"required":["quaternion","target"]},"zoom":number}),&["orientation"]),
        operation("replace","Reparse an edited structure from text",false,json!({"format":string,"content":string}),&["format","content"]),
        operation("reflection-edit","Edit one observation or its HKLF 5 overlap group",false,json!({"index":{"type":"integer","minimum":1},"hkl":{"type":"array","minItems":3,"maxItems":3,"items":{"type":"integer"}},"i":number,"sig":number,"excluded":boolean}),&["index"]),
        operation("snapshot","Write a named project snapshot to the local library",false,json!({"label":string}),&[]),
        operation("example","Open the bundled Co110 reference dataset",false,json!({}),&[]),
        operation("new","Create a crystal from cell constants in Å and degrees",false,json!({"name":string,"group":string,"cell":numbers(6),"z":number,"wavelength":number,"composition":string}),&["cell"]),
        operation("shutdown","Exit after all jobs have finished",false,json!({}),&[]),
    ]);
    ops.sort_by_key(|op| op.name);
    ops
}
pub fn export_fields() -> Value {
    let formats = TEXT_FORMATS
        .iter()
        .chain(BINARY_FORMATS)
        .collect::<Vec<_>>();
    json!({"format":{"enum":formats},"source":{"type":"string"},"block":{"type":"string"},"name":{"type":"string"},"id":{"type":"string"},"list":{"enum":[3,4,6]},"merge_method":{"enum":["variance","shelx"]},"dispersion":{"enum":["henke","cl"]},"scale":{"enum":["external","sigma","shelx","none","auto"]},"convert":{"type":"boolean"},"wavelength":{"type":"number"},"multiplier":{"type":"number"},"d_min":{"type":"number"},"radius":{"type":"number","exclusiveMinimum":0,"maximum":60},"sites":{"type":"array","items":{"type":"integer","minimum":0}},"level":{"type":"number"},"preview_id":{"type":"string","description":"Isolated candidate grid for surface and obj"},"bounds":{"type":"array","items":{"type":"number"},"minItems":6,"maxItems":6},"negative":{"type":"boolean"}})
}
pub fn schema() -> Value {
    let mut paths = json!({});
    let mut methods = operations();
    methods.push(operation("upload","4 byte little-endian JSON length, JSON with mode and files [{name,size}], then raw bytes in order",false,json!({}),&[]));
    methods.push(operation(
        "download",
        "Read structure, project, grid, original or job bytes",
        true,
        export_fields(),
        &["format"],
    ));
    for op in methods {
        let input = if op.name == "upload" {
            json!({"application/octet-stream":{"schema":{}}})
        } else {
            json!({"application/json":{"schema":op.schema}})
        };
        let output = if op.name == "download" {
            json!({"application/octet-stream":{"schema":{}}})
        } else {
            json!({"application/json":{"schema":{"$ref":"#/components/schemas/Result"}}})
        };
        paths[format!("/api/v1/{}", op.name)] = json!({"post":{"operationId":op.name.replace('-',"_"),"summary":op.description,"x-read-only":op.readonly,
           "requestBody":{"required":true,"content":input},
           "responses":{"200":{"description":"Success","content":output},"400":{"$ref":"#/components/responses/Error"},"403":{"$ref":"#/components/responses/Error"}}}});
    }
    json!({"openapi":"3.1.0","info":{"title":"Ariadne Studio","version":env!("CARGO_PKG_VERSION")},"paths":paths,
    "security":[{"StudioKey":[]}],"components":{
        "securitySchemes":{"StudioKey":{"type":"apiKey","in":"header","name":"X-Studio-Key"}},
        "schemas":{"Result":{"type":"object","required":["ok","result"],"properties":{"ok":{"const":true},"result":{},"state":{"type":"object"}}}},
        "responses":{"Error":{"description":"Rejected operation","content":{"application/json":{"schema":{"type":"object","properties":{"ok":{"const":false},"error":{"type":"string"}}}}}}}
    }})
}

pub fn summary(s: &Session) -> Value {
    let m = &s.state.model;
    json!({"file":s.name,"revision":s.revision,"title":m.title,"formula":m.formula(),"group":m.group,"cell":m.cell.params,"wavelength":m.wavelength,"z":m.z,"volume":m.cell.volume,
        "sites":m.atoms.len(),"peaks":m.atoms.iter().filter(|a|a.is_q()).count(),"metrics":m.metrics,"selection":s.state.key_list(&s.state.selection),
        "reflections":s.state.data().ok().map(|d|json!({"rows":d.rows.len(),"name":d.name,"format":d.format})),
        "notes":m.notes,"grid":s.grid.as_ref().map(|g|&g.kind),"undo":s.undo.last().map(|r|&r.command),"redo":s.redo.last().map(|r|&r.command)})
}
pub fn sites(s: &Session, p: &Value) -> Result<Value> {
    let state = &s.state;
    let m = &state.model;
    let sel = p["selector"].as_str().unwrap_or("").trim();
    let ids = if sel.is_empty() {
        (0..m.atoms.len()).collect()
    } else {
        edit::select::ids(state, &sel.split_whitespace().collect::<Vec<_>>())?
    };
    let start = p["start"].as_u64().unwrap_or_default() as usize;
    let size = p["size"].as_u64().unwrap_or(100).clamp(1, 5000) as usize;
    let rows = ids
        .iter()
        .skip(start)
        .take(size)
        .map(|&i| {
            let a = &m.atoms[i];
            json!({"site":i,"key":a.key(),"atom":a,"cart":m.cell.a*a.p,"multiplicity":m.mult(a.p)})
        })
        .collect::<Vec<_>>();
    Ok(json!({"count":ids.len(),"start":start,"rows":rows}))
}
/// Run sequential edits with intermediate validation. A later error rolls back
/// all changes, including selection, grid and macro definitions.
pub fn batch(s: &mut Session, p: &Value) -> Result<Answer> {
    let lines = p["lines"].as_array().context("需要 lines 数组")?;
    ensure!((1..=500).contains(&lines.len()), "需要 1–500 条命令");
    let name = p["label"].as_str().unwrap_or("batch");
    ensure!(
        name.len() <= 200 && !name.contains(['\n', '\r']),
        "批处理名称无效"
    );
    s.transaction(name, |s| {
        let mut values = vec![];
        let mut changed = false;
        for (i, line) in lines.iter().enumerate() {
            let l = line.as_str().context("需要命令字符串")?.trim();
            ensure!(
                !l.is_empty()
                    && !matches!(
                        l.to_ascii_lowercase().as_str(),
                        "undo" | "un" | "ctrl+z" | "redo"
                    ),
                "不支持的批处理步骤 {}",
                i + 1
            );
            let collection = crate::quality::Collection::snapshot(&s.state);
            let a = edit::commands::execute(s, l, 0)
                .with_context(|| format!("步骤 {} · {l}", i + 1))?;
            ensure!(
                !matches!(
                    a.kind.as_str(),
                    "engine"
                        | "open"
                        | "export"
                        | "cancel"
                        | "panel"
                        | "workspace"
                        | "client"
                        | "wait"
                        | "schedule"
                ),
                "步骤 {} 需要在批处理外执行",
                i + 1
            );
            if a.edit {
                s.invalidate(&a, collection)?;
                s.state.validate()?;
                changed = true;
            }
            values.push(json!({"line":l,"answer":a}));
        }
        let a = Answer::data(format!("已完成 {} 步", lines.len()), values);
        Ok(if changed { a.remember() } else { a })
    })
}

/// Only the explicit local stdio workspace grants path access. The web
/// service never dispatches these methods.
pub struct Workspace(PathBuf);
impl Workspace {
    pub fn new(path: &Path) -> Result<Self> {
        let root = path.canonicalize()?;
        ensure!(root.is_dir(), "工作目录不存在");
        Ok(Self(root))
    }
    fn inside(&self, name: &str, output: bool) -> Result<PathBuf> {
        let path = Path::new(name);
        ensure!(
            path.components().all(|c| matches!(
                c,
                std::path::Component::Normal(_) | std::path::Component::CurDir
            )),
            "请提供工作目录下的相对路径"
        );
        let name = path
            .file_name()
            .and_then(|v| v.to_str())
            .context("需要文件名")?;
        ensure!(edit::safe_name(name), "无效的文件名");
        let p = self.0.join(path);
        let p = if output {
            p.parent()
                .context("缺少上级目录")?
                .canonicalize()?
                .join(name)
        } else {
            p.canonicalize()?
        };
        ensure!(p.starts_with(&self.0), "文件超出指定工作目录");
        Ok(p)
    }
    pub fn execute(&self, app: &mut Studio, method: &str, p: &Value) -> Result<Value> {
        app.guard(p)?;
        if method == "write" {
            let name = service::text(p, "path")?;
            let path = self.inside(name, true)?;
            let bytes = app.download(p)?;
            project::atomic_save(&path, &bytes, false)?;
            return Ok(json!({"result":{"path":name,"bytes":bytes.len()}}));
        }
        ensure!(method == "read", "未知文件操作");
        let names = p["paths"].as_array().context("请提供 paths 数组")?;
        ensure!((1..=512).contains(&names.len()), "文件数量无效");
        let mut input = vec![];
        let mut total = 0;
        for name in names {
            let name = name.as_str().context("文件名无效")?;
            let path = self.inside(name, false)?;
            ensure!(path.is_file(), "需要普通文件");
            let size = path.metadata()?.len();
            ensure!(size <= project::MAX_BYTES as u64 - total, "文件过大");
            total += size;
            input.push((
                Path::new(name)
                    .file_name()
                    .unwrap()
                    .to_string_lossy()
                    .into_owned(),
                fs::read(path)?,
            ))
        }
        app.load_options(
            p["mode"].as_str().unwrap_or("open"),
            input,
            p["block"].as_str(),
            &p["options"],
        )
    }
}
