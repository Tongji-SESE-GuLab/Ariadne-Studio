//! Fixed-table least squares and alternation with local wavefunction jobs.
use super::*;
use crate::{edit, geometry, network, radiation::Probe, tsc::Table};
use std::{
    collections::{BTreeSet, VecDeque},
    fmt::Write as _,
    io::Write as _,
};

pub fn input_cif(m: &Model) -> String {
    let mut input = m.clone();
    for a in &mut input.atoms {
        if a.aniso.is_some() {
            a.u = a.u_cart(&input.cell).trace() / 3.
        }
    }
    io::cif::write_sites(&input)
}

fn xyz(m: &Model, sites: &[(usize, V)]) -> String {
    let mut text = format!(
        "{}\nAriadne Studio · {}\n",
        sites.len(),
        m.title.replace(['\r', '\n'], " ")
    );
    for (i, frac) in sites {
        let p = m.cell.a * frac;
        writeln!(
            text,
            "{} {:.10} {:.10} {:.10}",
            m.atoms[*i].el, p.x, p.y, p.z
        )
        .unwrap()
    }
    text
}

/// Complete symmetry copies touching the sphere. Eliminate duplicates on
/// special positions and omit residual-density peaks from molecular input.
pub fn cluster(m: &Model, selected: &[usize], radius: f64) -> Result<String> {
    ensure!(radius > 0. && radius <= 60., "簇半径应在 0–60 Å 之间");
    let mut centre = V::zeros();
    let mut total = 0.;
    for (i, a) in m.atoms.iter().enumerate() {
        if a.is_q() || !selected.is_empty() && !selected.contains(&i) {
            continue;
        }
        centre += a.p * a.occ;
        total += a.occ;
    }
    ensure!(total > 0., "请选取已指认的原子");
    centre /= total;
    let mut origins = BTreeSet::new();
    let count = m.atoms.iter().filter(|a| !a.is_q()).count();
    let mut atoms = vec![];
    let mut unique = BTreeSet::new();
    for (i, op) in m.ops.iter().enumerate() {
        for a in m.atoms.iter().filter(|a| !a.is_q()) {
            m.cell.within(op.apply(a.p) - centre, radius, |t, _, _| {
                origins.insert((i, t));
            });
            ensure!(origins.len() * count <= 250000, "晶体簇过大，请减小半径")
        }
    }
    let key = (geometry::identity(m), [0; 3]);
    origins.remove(&key);
    for (i, s) in std::iter::once(key).chain(origins) {
        for (j, a) in m.atoms.iter().enumerate().filter(|(_, a)| !a.is_q()) {
            let p = m.ops[i].apply(a.p) + v(s);
            if unique.insert((j, p.map(|x| (x * 1e6).round() as i64).as_slice().to_vec())) {
                atoms.push((j, p))
            }
        }
    }
    Ok(xyz(m, &atoms))
}

fn molecule(m: &Model) -> Result<Vec<(usize, V)>> {
    ensure!(
        m.atoms
            .iter()
            .filter(|a| !a.is_q())
            .all(|a| a.part == 0 && (a.occ - 1.).abs() < 0.001),
        "请先分离无序组和部分占位分子，或附加外部波函数"
    );
    let g = network::analyse(m)?;
    ensure!(
        g.components.iter().all(|x| x.dimension == 0),
        "存在跨晶胞延伸的网络，请使用截取并补全的簇波函数"
    );
    let mut queue = g.primary(m).collect::<VecDeque<_>>();
    let mut used = BTreeSet::new();
    let mut sites = vec![];
    while let Some(v) = queue.pop_front() {
        if !used.insert(v) {
            continue;
        }
        sites.push((g.site(v), g.coord(v)));
        ensure!(
            sites.len() <= 300,
            "量化簇超过 300 个原子，请提供已有的分片散射表"
        );
        queue.extend(g.adjacent(v));
    }
    ensure!(!sites.is_empty(), "没有可计算的位点");
    for (k, (i, p)) in sites.iter().enumerate() {
        for (j, q) in &sites[..k] {
            ensure!(
                (m.cell.a * (p - q)).norm() > 0.45,
                "波函数输入中 {} 与 {} 接近重合",
                m.atoms[*i].key(),
                m.atoms[*j].key()
            );
        }
    }
    Ok(sites)
}

fn integral(o: &Value, key: &str, default: i64, lo: i64, hi: i64) -> Result<i64> {
    let n = if let Some(x) = o.get(key) {
        x.as_i64().with_context(|| format!("{key} 应为整数"))?
    } else {
        default
    };
    ensure!((lo..=hi).contains(&n), "{key} 应在 {lo} 到 {hi} 之间");
    Ok(n)
}
pub fn python(cfg: &Config) -> Option<PathBuf> {
    let standard = if cfg!(windows) {
        "Scripts/python.exe"
    } else {
        "bin/python"
    };
    cfg.paths
        .get("pyscf")
        .cloned()
        .or_else(|| env::var_os("ARIADNE_HAR_PYTHON").map(PathBuf::from))
        .or_else(|| Some(home().join(".ariadne-studio/engines/har").join(standard)))
        .filter(|p| p.is_absolute() && p.is_file())
}
fn hydrogen_control(m: &mut Model, mode: &str) -> Result<()> {
    ensure!(
        matches!(mode, "free" | "fixed" | "riding"),
        "氢原子选项应为 free、fixed 或 riding"
    );
    if mode == "free" {
        for h in m.atoms.iter_mut().filter(|a| a.is_h()) {
            if !matches!(h.afix, 6 | 9) {
                h.afix = 0
            }
            h.u_link = None;
        }
    }
    Ok(())
}
fn electron_info(log: &str) -> Value {
    let mut info = json!({});
    for raw in log.lines() {
        let line = raw.trim();
        for (needle, key) in [
            ("Total number of electrons in the wavefunction:", "grid"),
            ("Hirshfeld electrons (asym unit):", "hirshfeld"),
            ("Number of electrons:", "expected"),
            ("Nr of reflections to be used:", "table_count"),
        ] {
            if let Some((_, v)) = line.split_once(needle)
                && let Some(x) = v
                    .split_whitespace()
                    .next()
                    .and_then(|v| v.parse::<f64>().ok())
            {
                info[key] = json!(x)
            }
        }
        if let Some(v) = line
            .strip_prefix("Hirshfeld:")
            .and_then(|s| s.trim().parse::<f64>().ok())
        {
            info["hirshfeld"] = json!(v)
        }
        if line.contains("Executable was built on")
            || line.contains("NoSpherA2 version")
            || line.starts_with("Version:")
        {
            info["version"] = json!(line)
        }
    }
    info
}
pub fn run(
    config: &Config,
    binary: &Path,
    out: &mut Outcome,
    input: &Model,
    data: &Data,
    options: &Value,
    wave: Option<(&str, &[u8])>,
    fab: Option<&str>,
    dir: &Path,
    cancel: &AtomicBool,
) -> Result<()> {
    let mode = options["mode"].as_str().unwrap_or("pyscf");
    ensure!(
        matches!(mode, "pyscf" | "iam" | "wavefunction"),
        "请选择 PySCF、外部波函数或独立原子表"
    );
    ensure!(
        input.probe() == Probe::Xray && !input.nonstandard_sfac(),
        "请使用标准 X 射线散射模型"
    );
    let threads = integral(options, "threads", 4, 1, 128)?;
    let accuracy = integral(options, "accuracy", 2, 0, 4)?;
    let limit = if mode == "pyscf" {
        integral(options, "rounds", 4, 1, 30)?
    } else {
        1
    };
    let inner = integral(options, "cycles", 8, 0, 100)?;
    let threshold = options["threshold"].as_f64().unwrap_or(0.001);
    ensure!(
        (1e-6..=0.1).contains(&threshold),
        "停止阈值应为 0.000001 至 0.1 Å"
    );
    let hydrogen =
        options["hydrogens"]
            .as_str()
            .unwrap_or(if mode == "iam" { "riding" } else { "free" });
    let method = options["method"]
        .as_str()
        .unwrap_or("HF")
        .to_ascii_uppercase();
    let basis = options["basis"]
        .as_str()
        .unwrap_or("def2-svp")
        .to_ascii_lowercase();
    ensure!(
        matches!(
            method.as_str(),
            "HF" | "PBE" | "PBE0" | "B3LYP" | "M06-2X" | "BLYP" | "B97" | "WB97X-D"
        ),
        "未知的波函数方法 {method}"
    );
    ensure!(
        matches!(
            basis.as_str(),
            "def2-svp"
                | "def2-tzvp"
                | "def2-tzvpp"
                | "def2-qzvp"
                | "cc-pvdz"
                | "cc-pvtz"
                | "aug-cc-pvdz"
                | "6-31g*"
                | "6-31g**"
                | "sto-3g"
        ),
        "未知的基组 {basis}"
    );
    let p = json!({"threads":threads,"grid":integral(options,"grid",2,0,6)?,
        "memory_mb":integral(options,"memory_mb",2048,256,131072)?,"method":method,"basis":basis,
        "charge":integral(options,"charge",0,-120,120)?,"multiplicity":integral(options,"multiplicity",1,1,120)?});
    let mut m = input.clone();
    m.tsc = None;
    let mut clean = edit::State::new(m, None);
    let q = clean
        .model
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| a.is_q().then_some(i))
        .collect::<Vec<_>>();
    if !q.is_empty() {
        edit::edit_atoms::remove(&mut clean, &q)
    }
    m = clean.model;
    ensure!(!m.atoms.is_empty(), "需要原子模型");
    hydrogen_control(&mut m, hydrogen)?;
    let mut opts = options.clone();
    if !opts.is_object() {
        opts = json!({})
    }
    opts["cycles"] = json!(inner);
    opts["hydrogens"] = json!(hydrogen);
    let observations = crate::native::observations::Observations::new(&m, data, &opts)?;
    let measured = observations
        .data
        .iter()
        .flat_map(|r| &r.components)
        .map(|(_, h)| m.cell.d(*h))
        .fold(f64::INFINITY, f64::min);
    let dmin = options["d_min"].as_f64().unwrap_or(measured * 0.975);
    ensure!(
        dmin >= 0.12 && dmin <= measured,
        "d_min 应介于 0.12 和实测最小晶面间距 {measured:.5} Å 之间"
    );
    ensure!(
        m.cell.volume / dmin.powi(3) * (m.atoms.len() as f64) < 7_000_000.,
        "散射表过大，请选择较小的模型或降低分辨率"
    );
    let mut history = vec![];
    let mut converged = false;
    let mut log = File::create(dir.join("run.log"))?;
    fs::write(dir.join("input.cif"), input_cif(&m))?;
    fs::write(dir.join("input.csv"), data.csv())?;
    let base = tempfile::tempdir_in(dir)?;
    let sub = base.path();
    let mut file_name = "molecule.wfn".to_owned();
    if mode == "wavefunction" {
        let (ext, b) = wave.context("请先附加波函数文件")?;
        ensure!(
            matches!(ext, "wfn" | "wfx" | "molden" | "gbw" | "fchk"),
            "未知波函数格式"
        );
        file_name = format!("molecule.{ext}");
        fs::write(sub.join(&file_name), b)?;
    } else if mode == "pyscf" {
        for dst in [sub, dir] {
            fs::write(dst.join("studio_har.py"), include_bytes!("har_scf.py"))?;
            fs::write(dst.join("calculation.json"), serde_json::to_vec_pretty(&p)?)?;
        }
    }
    let timeout = config.timeout.clamp(2, 86400);
    let mut molecule_order = None;
    for round in 1..=limit {
        ensure!(!cancel.load(Ordering::Relaxed), "任务已取消");
        writeln!(log, "Round {round}/{limit} · {mode}, d_min = {dmin:.6} Å")?;
        let cif = input_cif(&m);
        fs::write(sub.join("input.cif"), &cif)?;
        fs::write(dir.join(format!("round-{round:02}.cif")), &cif)?;
        let mut scf = Value::Null;
        if mode == "pyscf" {
            let exe = python(config)
                .context("请在 paths.pyscf 或 ARIADNE_HAR_PYTHON 指定含 PySCF 的解释器")?;
            let sites = molecule(&m)?;
            let order = sites.iter().map(|(i, _)| *i).collect::<Vec<_>>();
            if let Some(previous) = &molecule_order {
                ensure!(previous == &order, "分子的连通性改变，请检查晶胞边界的成键")
            } else {
                molecule_order = Some(order)
            }
            ensure!(
                sites.iter().all(|(i, _)| m.atoms[*i].z() <= 36),
                "内置 PySCF 流程使用全电子基组，请为重元素提供已处理相对论和 ECP 的波函数或散射表"
            );
            fs::write(sub.join("molecule.xyz"), xyz(&m, &sites))?;
            fs::copy(sub.join("molecule.xyz"), dir.join("molecule.xyz"))?;
            writeln!(log, "PySCF · {method}/{basis}, {} atoms", sites.len())?;
            let mut cmd = Command::new(exe);
            cmd.args(["-I", "-u", "studio_har.py"])
                .env("OMP_NUM_THREADS", threads.to_string())
                .env("OPENBLAS_NUM_THREADS", "1")
                .env("VECLIB_MAXIMUM_THREADS", "1")
                .env("MKL_NUM_THREADS", "1");
            let status = invoke(cmd, sub, cancel, timeout, None);
            fs::copy(sub.join("run.log"), dir.join(format!("scf-{round:02}.log")))?;
            status.context("PySCF 计算失败")?;
            scf = serde_json::from_slice(&fs::read(sub.join("wavefunction.json"))?)?;
            writeln!(log, "E = {} Eh", scf["energy_Eh"])?;
            fs::copy(sub.join("molecule.wfn"), dir.join("molecule.wfn"))?;
        }
        let mut cmd = Command::new(binary);
        #[cfg(target_os = "linux")]
        if let Some(parent) = binary.parent()
            && parent.join("libNoSpherA2.so").is_file()
        {
            let mut dirs = vec![parent.to_path_buf()];
            if let Some(path) = env::var_os("LD_LIBRARY_PATH") {
                dirs.extend(env::split_paths(&path))
            }
            cmd.env("LD_LIBRARY_PATH", env::join_paths(dirs)?);
        }
        cmd.args([
            "-cif",
            "input.cif",
            "-acc",
            &accuracy.to_string(),
            "-cpus",
            &threads.to_string(),
            "-dmin",
            &format!("{dmin:.7}"),
        ]);
        if mode == "iam" {
            fs::write(sub.join("molecule.xyz"), io::write(&m, "xyz")?)?;
            cmd.args(["-xyz", "molecule.xyz", "-IAM"]);
        } else {
            cmd.arg("-wfn").arg(&file_name);
        }
        for file in ["experimental.tsc", "experimental.tscb", "NoSpherA2.log"] {
            let path = sub.join(file);
            if path.exists() {
                fs::remove_file(path)?
            }
        }
        let exec = invoke(cmd, sub, cancel, timeout, None);
        let nslog = text_file(&sub.join("NoSpherA2.log"));
        fs::write(
            dir.join(format!("nosphera2-{round:02}.log")),
            format!("{}\n{}", text_file(&sub.join("run.log")), nslog),
        )?;
        exec.with_context(|| format!("NoSpherA2 计算失败\n{}", tail(&nslog, 1100)))?;
        let name = ["experimental.tscb", "experimental.tsc"]
            .into_iter()
            .find(|n| sub.join(n).is_file())
            .with_context(|| format!("未生成散射表\n{}", tail(&nslog, 800)))?;
        ensure!(
            sub.join(name).metadata()?.len() <= 320 * 1024 * 1024,
            "外部散射表过大"
        );
        let info = electron_info(&nslog);
        let raw = fs::read(sub.join(name))?;
        let tab = Table::read(&m, name, &raw)?;
        fs::write(dir.join(format!("original.{}", edit::suffix(name))), &raw)?;
        fs::write(dir.join("scatterers.tscb"), tab.binary())?;
        writeln!(
            log,
            "NoSpherA2 · {} centres, {} indices",
            tab.labels.len(),
            tab.count()
        )?;
        m.tsc = Some(tab);
        let fit = crate::native::ls::refine(&m, data, &opts, fab, cancel, Some(&mut log))?;
        let jump = fit
            .model
            .atoms
            .iter()
            .zip(&m.atoms)
            .map(|(a, b)| (m.cell.a * (a.p - b.p)).norm())
            .fold(0., f64::max);
        let max_du = fit
            .model
            .atoms
            .iter()
            .zip(&m.atoms)
            .map(|(a, b)| (a.u_cart(&m.cell) - b.u_cart(&m.cell)).norm())
            .fold(0., f64::max);
        let met = fit.model.metrics.clone();
        let row = json!({"round":round,"maximum_move_A":jump,"maximum_delta_U_A2":max_du,"R1":met.r1,"wR2":met.wr2,
            "GoF":met.gof,"shift":met.shift,"scf":scf,"scattering":info,"ls_status":fit.detail["status"]});
        writeln!(log, "{row}")?;
        history.push(row);
        fs::write(
            dir.join("cycles.json"),
            serde_json::to_vec_pretty(&history)?,
        )?;
        fs::write(dir.join("refinement.lst"), fit.report)?;
        fs::write(dir.join("intensities.csv"), fit.intensities)?;
        m = fit.model;
        out.details = fit.detail;
        out.notes = fit.notes;
        if inner == 0 {
            break;
        }
        converged = jump < threshold && max_du < threshold && met.shift.is_some_and(|s| s < 0.01);
        if converged {
            break;
        }
    }
    let description = match mode {
        "pyscf" => format!("Ariadne Studio / PySCF {method}/{basis} / NoSpherA2 HAR"),
        "iam" => "Ariadne Studio / NoSpherA2 Slater IAM".to_owned(),
        _ => "Ariadne Studio / NoSpherA2 (fixed wavefunction)".to_owned(),
    };
    if limit > 1 && !converged && inner != 0 {
        out.notes
            .push(format!("已到 {limit} 轮，请核对最终坐标、位移和参数移动量"))
    }
    m.metadata
        .insert("computing_structure_refinement".into(), description.clone());
    out.details["har"] = json!({"mode":mode,"description":description,"history":history,"converged":converged,
        "limit":limit,"cutoff_A":dmin,"threshold":threshold,"hydrogens":hydrogen,"wavefunction":if mode=="pyscf"{Some(p)}else{None}});
    fs::write(dir.join("response.json"), serde_json::to_vec(&out.details)?)?;
    let calc = scattering::evaluate(&m, data, true, fab)?;
    fs::write(dir.join("model.fcf"), scattering::fcf(&m, &calc))?;
    out.model = Some(m);
    Ok(())
}
