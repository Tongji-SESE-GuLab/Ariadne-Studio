//! A project is a versioned ZIP, readable without Studio. Shared reflection
//! arrays are serialized once even when many revisions use the same HKL.
use crate::{
    crystal::{Cell, Model},
    density::Grid,
    edit::{self, Session, State},
    geometry, io,
    reflections::Data,
};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, HashMap},
    fs,
    io::{Cursor, Read, Write},
    path::{Path, PathBuf},
    sync::Arc,
};
use zip::{ZipArchive, ZipWriter, write::SimpleFileOptions};

pub const MAX_BYTES: usize = 384 * 1024 * 1024;
pub const PROJECT: &str = "studio.project/1";
#[derive(Default)]
pub struct Bundle {
    entries: BTreeMap<String, Vec<u8>>,
}
impl Bundle {
    pub fn add(&mut self, path: &str, bytes: impl Into<Vec<u8>>) -> Result<()> {
        ensure!(
            path.split('/').all(edit::safe_name) && !self.entries.contains_key(path),
            "文件名重复或无效 {path}"
        );
        self.entries.insert(path.to_owned(), bytes.into());
        Ok(())
    }
    pub fn bytes(self) -> Result<Vec<u8>> {
        ensure!(self.entries.len() <= 2000, "项目条目过多");
        let mut zip = ZipWriter::new(Cursor::new(Vec::new()));
        let opts = SimpleFileOptions::default()
            .compression_method(zip::CompressionMethod::Deflated)
            .compression_level(Some(3))
            .unix_permissions(0o600);
        let mut n = 0;
        for (path, bytes) in self.entries {
            n += bytes.len();
            ensure!(n <= MAX_BYTES, "归档文件超过 384 MiB");
            zip.start_file(path, opts)?;
            zip.write_all(&bytes)?
        }
        Ok(zip.finish()?.into_inner())
    }
    pub fn unpack(bytes: &[u8]) -> Result<BTreeMap<String, Vec<u8>>> {
        let mut reader = ZipArchive::new(Cursor::new(bytes)).context("无效的 ZIP 文件")?;
        ensure!(reader.len() <= 2000, "项目条目过多");
        let mut entries = BTreeMap::new();
        let mut limit = MAX_BYTES;
        for i in 0..reader.len() {
            let mut f = reader.by_index(i)?;
            if f.is_dir() {
                continue;
            }
            let name = f.name().to_owned();
            ensure!(
                name.split('/').all(edit::safe_name)
                    && !entries.contains_key(&name)
                    && f.enclosed_name().is_some()
                    && !f.is_symlink(),
                "无效的归档路径"
            );
            ensure!(f.size() <= limit as u64, "项目大于 384 MiB");
            let mut content = Vec::new();
            f.by_ref()
                .take(limit as u64 + 1)
                .read_to_end(&mut content)?;
            ensure!(
                content.len() <= limit && content.len() as u64 == f.size(),
                "文件长度不正确"
            );
            limit -= content.len();
            entries.insert(name, content);
        }
        Ok(entries)
    }
}
#[derive(Serialize, Deserialize)]
struct Payload {
    schema: String,
    version: String,
    session: Session,
    links: Vec<[Option<usize>; 3]>,
    grid: Option<Value>,
    #[serde(default)]
    scattering: Vec<Option<(usize, String)>>,
    #[serde(default)]
    agreements: Vec<Option<usize>>,
    #[serde(default)]
    products: Vec<BTreeMap<String, String>>,
}
fn states_mut(s: &mut Session) -> impl Iterator<Item = &mut State> {
    std::iter::once(&mut s.state)
        .chain(s.undo.iter_mut().map(|r| &mut r.state))
        .chain(s.redo.iter_mut().map(|r| &mut r.state))
}
pub fn serialize(s: &Session) -> Result<Vec<u8>> {
    let mut archive = Bundle::default();
    let mut payload = Payload {
        schema: PROJECT.into(),
        version: env!("CARGO_PKG_VERSION").into(),
        session: s.clone(),
        links: vec![],
        scattering: vec![],
        agreements: vec![],
        products: vec![],
        grid: s.grid.as_deref().map(|g| json!(g)),
    };
    let mut seen = HashMap::new();
    let mut known = s
        .originals
        .iter()
        .map(|(n, b)| (Arc::as_ptr(b), format!("original/{n}")))
        .collect::<HashMap<_, _>>();
    for st in states_mut(&mut payload.session) {
        st.workspace.validate()?;
        let mut products = BTreeMap::new();
        for (p, file) in &st.workspace.files {
            let ptr = Arc::as_ptr(&file.bytes);
            if !known.contains_key(&ptr) {
                let name = if payload.products.is_empty() {
                    format!("files{p}")
                } else {
                    format!("versions/{}.bin", known.len())
                };
                archive.add(&name, file.bytes.as_slice())?;
                known.insert(ptr, name);
            }
            products.insert(p.clone(), known[&ptr].clone());
        }
        payload.products.push(products);
        let mut links = [None; 3];
        for (k, src) in [st.data.take(), st.fcf.take()].into_iter().enumerate() {
            if let Some(d) = src {
                let ptr = Arc::as_ptr(&d) as usize;
                let id = if let Some(&i) = seen.get(&ptr) {
                    i
                } else {
                    let id = seen.len();
                    seen.insert(ptr, id);
                    archive.add(&format!("data/{id}.json"), serde_json::to_vec(&d)?)?;
                    id
                };
                links[k] = Some(id);
            }
        }
        if let Some(f) = st.fab.take() {
            let ptr = Arc::as_ptr(&f) as usize;
            let id = if let Some(&i) = seen.get(&ptr) {
                i
            } else {
                let id = seen.len();
                seen.insert(ptr, id);
                archive.add(&format!("data/{id}.fab"), f.as_bytes())?;
                id
            };
            links[2] = Some(id)
        }
        let mut extra = None;
        if let Some(table) = st.model.tsc.take() {
            let ptr = Arc::as_ptr(&table) as usize;
            let index = if let Some(&id) = seen.get(&ptr) {
                id
            } else {
                let id = seen.len();
                seen.insert(ptr, id);
                archive.add(&format!("data/{id}.tscb"), table.binary())?;
                id
            };
            extra = Some((index, table.name.clone()));
        }
        let mut fit = None;
        if let Some(table) = st.agreement.take() {
            let ptr = Arc::as_ptr(&table) as usize;
            let index = if let Some(&id) = seen.get(&ptr) {
                id
            } else {
                let id = seen.len();
                seen.insert(ptr, id);
                archive.add(&format!("data/{id}.fit.json"), serde_json::to_vec(&table)?)?;
                id
            };
            fit = Some(index);
        }
        payload.agreements.push(fit);
        payload.scattering.push(extra);
        payload.links.push(links);
    }
    archive.add("project.json", serde_json::to_vec(&payload)?)?;
    for (name, b) in &s.originals {
        ensure!(edit::safe_name(name), "无效的原文件名");
        archive.add(&format!("original/{name}"), b.as_slice())?
    }
    let m = &s.state.model;
    if let Ok(cif) = io::write(m, "cif") {
        archive.add("current/model.cif", cif)?
    }
    if let Ok(res) = io::write(m, "res") {
        archive.add("current/model.res", res)?
    }
    if let Some(g) = s.grid.as_ref() {
        archive.add("current/grid.ccp4", g.ccp4(m))?
    }
    archive.bytes()
}
fn verify_model(m: &mut Model) -> Result<()> {
    m.cell = Cell::new(m.cell.params)?;
    m.validate()
}
fn verify_state(s: &mut State) -> Result<()> {
    verify_model(&mut s.model)?;
    for v in std::iter::once(&mut s.view).chain(s.saved_views.values_mut()) {
        ensure!(
            v.overlays.len() <= 20 && v.packing.extra.len() <= 1024,
            "视图数据过大"
        );
        for o in &mut v.overlays {
            verify_model(Arc::make_mut(&mut o.model))?
        }
        let n = s.model.atoms.len();
        v.hidden.retain(|&i| i < n);
        v.named.retain(|&i| i < n);
        v.site_style.retain(|&i, _| i < n);
        v.site_scale.retain(|&i, _| i < n);
        v.packing.chosen.retain(|&i| i < n);
    }
    s.validate()?;
    for p in &mut s.picked {
        ensure!(
            p.shift.iter().all(|x| x.unsigned_abs() < 1_000_000),
            "无效平移量"
        );
        *p = geometry::Replica::new(&s.model, p.site, p.op, p.shift)
    }
    Ok(())
}
pub fn restore(raw: &[u8]) -> Result<Session> {
    let mut archive = Bundle::unpack(raw)?;
    let mut p: Payload = serde_json::from_slice(
        &archive
            .remove("project.json")
            .context("没有 project.json")?,
    )?;
    ensure!(p.schema == PROJECT, "项目格式不兼容 {}", p.schema);
    let s = &mut p.session;
    s.restored = true;
    ensure!(
        edit::safe_name(&s.name)
            && s.undo.len() + s.redo.len() <= 100
            && p.links.len() == 1 + s.undo.len() + s.redo.len()
            && s.revision < u64::MAX / 2,
        "版本索引无效"
    );
    s.validate_refinements()?;
    let mut sets = HashMap::<usize, Arc<Data>>::new();
    let mut fabs = HashMap::<usize, Arc<String>>::new();
    let mut tables = HashMap::<usize, Arc<crate::tsc::Table>>::new();
    let mut fits = HashMap::<usize, Arc<crate::quality::agreement::Table>>::new();
    ensure!(
        p.agreements.is_empty() || p.agreements.len() == p.links.len(),
        "强度偏差表版本索引无效"
    );
    ensure!(
        p.scattering.is_empty() || p.scattering.len() == p.links.len(),
        "散射表版本索引无效"
    );
    ensure!(
        p.products.is_empty() || p.products.len() == p.links.len(),
        "生成文件版本索引无效"
    );
    let mut loaded = HashMap::<String, Arc<Vec<u8>>>::new();
    for key in archive
        .keys()
        .filter(|k| k.starts_with("original/"))
        .cloned()
        .collect::<Vec<_>>()
    {
        let name = key.strip_prefix("original/").unwrap();
        ensure!(edit::safe_name(name), "原文件路径无效");
        let data = Arc::new(archive.remove(&key).unwrap());
        s.originals.insert(name.into(), data.clone());
        loaded.insert(key, data);
    }
    let originals = s
        .originals
        .keys()
        .map(|n| format!("/{n}"))
        .collect::<std::collections::BTreeSet<_>>();
    for (rev, (st, links)) in states_mut(s).zip(&p.links).enumerate() {
        let refs = p.products.get(rev);
        ensure!(
            refs.map_or(0, BTreeMap::len) == st.workspace.files.len(),
            "生成文件索引与项目内容不匹配"
        );
        ensure!(
            st.workspace.folders.is_disjoint(&originals),
            "文件夹名与原始附件重复"
        );
        for (k, entry) in &mut st.workspace.files {
            ensure!(!originals.contains(k), "生成文件与原始附件重名");
            let name = refs.and_then(|v| v.get(k)).context("缺少生成文件索引")?;
            if !loaded.contains_key(name) {
                ensure!(
                    name.starts_with("files/") || name.starts_with("versions/"),
                    "无效项目文件链接"
                );
                loaded.insert(
                    name.clone(),
                    Arc::new(archive.remove(name).context("生成文件丢失")?),
                );
            }
            entry.bytes = loaded[name].clone();
        }
        for (k, d) in [&mut st.data, &mut st.fcf].into_iter().enumerate() {
            if let Some(index) = links[k] {
                if let std::collections::hash_map::Entry::Vacant(v) = sets.entry(index) {
                    let b = archive
                        .remove(&format!("data/{index}.json"))
                        .context("反射文件缺失")?;
                    v.insert(Arc::new(serde_json::from_slice(&b)?));
                }
                *d = Some(sets[&index].clone())
            }
        }
        if let Some(index) = links[2] {
            if let std::collections::hash_map::Entry::Vacant(v) = fabs.entry(index) {
                v.insert(Arc::new(String::from_utf8(
                    archive
                        .remove(&format!("data/{index}.fab"))
                        .context("掩膜文件缺失")?,
                )?));
            }
            st.fab = Some(fabs[&index].clone())
        }
        verify_state(st)?;
        if let Some(Some(id)) = p.agreements.get(rev) {
            if let std::collections::hash_map::Entry::Vacant(v) = fits.entry(*id) {
                let bytes = archive
                    .remove(&format!("data/{id}.fit.json"))
                    .context("精修强度偏差表缺失")?;
                v.insert(Arc::new(serde_json::from_slice(&bytes)?));
            }
            fits[id].validate(&st.model, st.data()?)?;
            st.agreement = Some(fits[id].clone());
        }
        if let Some(Some((id, label))) = p.scattering.get(rev) {
            if let std::collections::hash_map::Entry::Vacant(v) = tables.entry(*id) {
                ensure!(edit::safe_name(label), "表名无效");
                let key = format!("data/{id}.tscb");
                let mut table = crate::tsc::Table::read(
                    &st.model,
                    "archive.tscb",
                    &archive.remove(&key).context("散射表缺失")?,
                )?;
                Arc::make_mut(&mut table).name = label.clone();
                v.insert(table);
            }
            ensure!(tables[id].compatible(&st.model), "项目散射表与模型不匹配");
            st.model.tsc = Some(tables[id].clone());
        }
    }
    if let Some(desc) = p.grid {
        let mut g = Grid::from_ccp4(
            &s.state.model,
            &archive.remove("current/grid.ccp4").context("网格缺失")?,
        )?;
        g.kind = desc["kind"].as_str().unwrap_or("external").to_owned();
        g.scale = desc["scale"].as_f64();
        g.info = desc["info"].clone();
        g.peaks = serde_json::from_value(desc["peaks"].clone())?;
        s.grid = Some(Arc::new(g));
    }
    geometry::scene(&s.state.model, &s.state.view.packing)?;
    Ok(p.session)
}
pub type Files = Vec<(String, Vec<u8>)>;
pub fn open(files: Files, block: Option<&str>) -> Result<Session> {
    ensure!(!files.is_empty(), "请选择文件");
    ensure!(
        files.iter().map(|(_, b)| b.len()).sum::<usize>() <= MAX_BYTES,
        "输入过大"
    );
    if files.len() == 1 {
        let (name, b) = &files[0];
        match edit::suffix(name).as_str() {
            "ariadne" | "arx" => return restore(b),
            "zip" => {
                let data = Bundle::unpack(b)?;
                if data.contains_key("project.json") {
                    drop(data);
                    return restore(b);
                }
                let mut group = vec![];
                for (key, b) in data {
                    let name = key.rsplit('/').next().unwrap_or(&key);
                    if matches!(
                        edit::suffix(name).as_str(),
                        "cif"
                            | "mcif"
                            | "mmcif"
                            | "ent"
                            | "ins"
                            | "res"
                            | "hkl"
                            | "p4p"
                            | "crs"
                            | "lst"
                            | "sca"
                            | "mtz"
                            | "fcf"
                            | "fab"
                            | "tsc"
                            | "tscb"
                            | "wfn"
                            | "wfx"
                            | "gbw"
                            | "fchk"
                            | "molden"
                            | "dist"
                            | "pdb"
                            | "xyz"
                            | "mol"
                            | "mol2"
                            | "sdf"
                            | "map"
                            | "ccp4"
                    ) && !name.starts_with('.')
                    {
                        group.push((name.to_owned(), b))
                    }
                }
                return Session::open(group, block);
            }
            _ => (),
        }
    }
    Session::open(files, block)
}
pub fn read_paths(paths: &[PathBuf], block: Option<&str>) -> Result<Session> {
    if paths.is_empty() {
        return Session::example();
    }
    let mut paths = paths.to_vec();
    if paths.len() == 1 {
        let p = paths[0].clone();
        let ext = p
            .extension()
            .and_then(|x| x.to_str())
            .unwrap_or_default()
            .to_ascii_lowercase();
        if matches!(
            ext.as_str(),
            "res" | "ins" | "p4p" | "crs" | "hkl" | "cif" | "fcf" | "fab" | "lst"
        ) {
            // A CIF next to a RES can supply Rint and wR2 even without the
            // original unmerged HKL. Session::open verifies the run before
            // accepting any values. Keep the chosen RES as the atom source.
            let sibling = |e: &str| {
                [e.to_owned(), e.to_ascii_uppercase()]
                    .into_iter()
                    .map(|x| p.with_extension(x))
                    .find(|q| q.is_file())
            };
            let mut model_ext = ext.as_str();
            if matches!(ext.as_str(), "hkl" | "fcf" | "fab" | "lst") {
                for e in ["res", "ins", "cif", "p4p", "crs"] {
                    if let Some(q) = sibling(e) {
                        paths.push(q);
                        model_ext = e;
                        break;
                    }
                }
            }
            for e in ["hkl", "fcf", "fab", "lst", "cif"] {
                if e != ext
                    && (e != "cif" || model_ext == "res")
                    && let Some(q) = sibling(e)
                {
                    paths.push(q)
                }
            }
        }
    }
    let mut files = vec![];
    let mut size = 0;
    let mut times = BTreeMap::new();
    for p in paths {
        if !p.is_file() {
            bail!("找不到文件 {}", p.display())
        }
        size += p.metadata()?.len();
        ensure!(size <= MAX_BYTES as u64, "输入过大");
        let name = p
            .file_name()
            .and_then(|s| s.to_str())
            .context("无法读取文件名")?
            .to_string();
        if let Ok(stamp) = p.metadata()?.modified() {
            times.insert(name.clone(), edit::time::epoch(stamp));
        }
        files.push((name, fs::read(p)?))
    }
    let mut state = open(files, block)?;
    if !state.restored {
        for (name, t) in times {
            if state.originals.contains_key(&name) {
                state.original_times.insert(name, t);
            }
        }
    }
    Ok(state)
}
pub fn atomic_save(path: &Path, b: &[u8], overwrite: bool) -> Result<()> {
    let parent = path
        .parent()
        .filter(|x| !x.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(parent)?;
    let mut tmp = tempfile::NamedTempFile::new_in(parent)?;
    tmp.write_all(b)?;
    tmp.as_file().sync_all()?;
    if overwrite {
        tmp.persist(path)?;
    } else {
        tmp.persist_noclobber(path)
            .with_context(|| format!("写入 {} 失败，请检查路径或使用另一个名称", path.display()))?;
    }
    Ok(())
}
