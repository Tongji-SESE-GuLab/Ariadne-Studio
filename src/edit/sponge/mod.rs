//! Host reconstruction for crystalline sponges containing MX2 and
//! 2,4,6-tris(4-pyridyl)-1,3,5-triazine (TPT).
use super::*;
use fit::Ligand;
use net::{Node, Triangle};
mod fit;
mod net;

#[derive(Default)]
struct Options {
    number: Option<usize>,
    labels: Vec<String>,
    preview: bool,
    report: bool,
    hydrogen: bool,
    correct: bool,
    rigid: bool,
    restrain: bool,
    tol: f64,
    use_grid: bool,
}
impl Options {
    fn read(t: &[&str]) -> Result<Self> {
        let mut q = Self {
            tol: 1.,
            use_grid: true,
            ..Default::default()
        };
        for &x in t {
            match x {
                "-preview" | "-p" => q.preview = true,
                "-report" | "-dry" | "-v" => q.report = true,
                "-h" | "-hydrogen" => q.hydrogen = true,
                "-idealize" => q.correct = true,
                "-rc" => q.rigid = true,
                "-r" => q.restrain = true,
                "-nomap" => q.use_grid = false,
                "-l=tpt" | "-l=TPT" | "-l" | "tpt" | "TPT" => (),
                a if a.starts_with("-tol=") => {
                    q.tol = number(&a[5..])?;
                    ensure!((0.5..=1.75).contains(&q.tol), "容差倍率为 0.5 到 1.75")
                }
                a if a.starts_with('-') => bail!("未识别的配体选项 {a}"),
                a if a.parse::<usize>().is_ok() => {
                    let i: usize = a.parse()?;
                    ensure!(i > 0 && q.number.is_none(), "请给出一个从 1 开始的配体编号");
                    q.number = Some(i - 1)
                }
                a => q.labels.push(a.into()),
            }
        }
        ensure!(!q.rigid || !q.restrain, "刚体和距离限制请选择一项");
        ensure!(
            !q.rigid || !q.hydrogen,
            "刚体环请先完成精修，再添加骑乘氢原子"
        );
        Ok(q)
    }
}

struct Design {
    nodes: Vec<Node>,
    entries: Vec<(Triangle, Ligand)>,
    trials: usize,
    grid: bool,
}

fn metal_unit(m: &Model, node: &Node, metal: &Replica) -> Vec<Replica> {
    let mut atoms = vec![metal.clone()];
    // Compose the operation and also transport the integer unit-cell
    // translation. Wrapping a halide separately breaks a cluster at an edge.
    let op = &m.ops[metal.op];
    for x in &node.halides {
        let r = op.compose(&m.ops[x.op]);
        let Some(i) = m.ops.iter().position(|v| v.eq_mod(&r)) else {
            continue;
        };
        let point = op.apply(x.frac) + v(metal.shift);
        let shift = (point - m.ops[i].apply(m.atoms[x.site].p)).map(|e| e.round() as i32);
        atoms.push(Replica::new(m, x.site, i, shift.into()))
    }
    atoms
}
fn references(m: &Model, nodes: &[Node], t: &Triangle) -> Vec<Replica> {
    t.anchors
        .iter()
        .enumerate()
        .flat_map(|(i, a)| metal_unit(m, &nodes[t.slots[i] / 2], a))
        .collect()
}

impl Design {
    fn search(session: &Session, q: &Options) -> Result<Self> {
        let m = &session.state.model;
        ensure!(
            m.atoms.len().saturating_mul(m.ops.len()) < 80000,
            "请使用较小的不对称单元进行配体拟合"
        );
        let unit = geometry::unit_sites(m);
        let nodes = net::nodes(m, &unit)?;
        let candidates = net::triangles(m, &nodes, &unit, q.tol)?;
        let selected = net::choose(&candidates, nodes.len());
        let grid = session.grid.as_deref().filter(|g| {
            q.use_grid
                && matches!(
                    g.kind.as_str(),
                    "difference" | "fcf" | "fo" | "2fo-fc" | "mask"
                )
                && g.sigma > 1e-8
        });
        let mut entries = vec![];
        for i in selected {
            let t = candidates[i].clone();
            let l = Ligand::fit(m, &unit, &t, grid);
            entries.push((t, l))
        }
        Ok(Self {
            nodes,
            entries,
            trials: candidates.len(),
            grid: grid.is_some(),
        })
    }
    fn readout(&self, m: &Model) -> Value {
        let nodes=self.nodes.iter().enumerate().map(|(i,n)|{
            let a=&m.atoms[n.site];
            let donors=n.axes.map(|axis|a.p+m.cell.inv*axis*net::ZN_N);
            let links=self.entries.iter().enumerate().filter_map(|(k,(t,_))|
                t.slots.iter().any(|s|s/2==i).then_some(k+1)).collect::<Vec<_>>();
            json!({"label":a.key(),"site":n.site,"halides":n.halides.each_ref().map(|a|a.desc(m)),
                "alternates":n.alternatives.iter().map(|&k|m.atoms[k].key()).collect::<Vec<_>>(),"donors":donors,"links":links})
        }).collect::<Vec<_>>();
        let ligands=self.entries.iter().enumerate().map(|(i,(t,l))|{
            let atoms=l.atoms.iter().map(|p|json!({"element":p.el,"frac":m.cell.inv*p.pos,
                "source":p.matched.as_ref().map(|(a,_)|a.desc(m)),"error":p.matched.as_ref().map(|(_,d)|*d),"clash":p.clash})).collect::<Vec<_>>();
            json!({"index":i+1,"center":m.cell.inv*t.centre,"anchors":t.anchors.each_ref().map(|a|a.desc(m)),
                "references":references(m,&self.nodes,t),
                "distances":([0,1,2]).map(|k|(l.atoms[9+6*k].pos-t.anchors[k].pos).norm()),
                "rms":l.rms(),"cost":t.cost,"triangle_rms":t.deviation,"max_angle":t.max_angle,"torsions":l.twists,
                "matched":l.matched(),"missing":l.missing(),"conflicts":l.conflicts(),"mean_sigma":l.density,"atoms":atoms})
        }).collect::<Vec<_>>();
        json!({"kind":"crystalline-sponge","ligand":"TPT","nodes":nodes,"ligands":ligands,
            "trials":self.trials,"density":self.grid,"available":self.nodes.len()*2,"linked":self.entries.len()*3})
    }
    fn choose(&self, m: &Model, q: &Options, single: bool) -> Result<Vec<usize>> {
        let all = (0..self.entries.len()).collect::<Vec<_>>();
        ensure!(
            !all.is_empty(),
            "未找到符合 TPT 几何和配位方向的金属三角形。请核对金属卤化物与空间群"
        );
        let mut picks = if q.labels.is_empty() {
            all
        } else {
            let mut asked = q
                .labels
                .iter()
                .map(|s| s.split('@').next().unwrap().to_uppercase())
                .collect::<Vec<_>>();
            for label in &mut asked {
                if let Some(n) = self.nodes.iter().find(|n| {
                    n.alternatives
                        .iter()
                        .any(|&i| m.atoms[i].key().eq_ignore_ascii_case(label))
                }) {
                    *label = m.atoms[n.site].key().to_uppercase();
                }
            }
            all.into_iter()
                .filter(|&i| {
                    let (t, l) = &self.entries[i];
                    asked.iter().all(|s| {
                        t.anchors
                            .iter()
                            .any(|a| m.atoms[a.site].key().eq_ignore_ascii_case(s))
                            || l.atoms.iter().any(|p| {
                                p.matched.as_ref().is_some_and(|(a, _)| {
                                    m.atoms[a.site].key().eq_ignore_ascii_case(s)
                                })
                            })
                    })
                })
                .collect::<Vec<_>>()
        };
        if let Some(n) = q.number {
            picks.retain(|&i| i == n)
        }
        ensure!(
            !picks.is_empty(),
            "未找到指定的 TPT 配体，输入 sponge.analyse 查看编号"
        );
        if single && picks.len() > 1 {
            ensure!(
                q.labels.is_empty(),
                "多个配体包含指定的金属，请补充配体编号"
            );
            picks.sort_by_key(|&i| self.entries[i].1.missing() == 0);
            picks.truncate(1);
        }
        Ok(picks)
    }
}

fn residue(m: &Model) -> String {
    let used = m
        .atoms
        .iter()
        .filter_map(|a| io::scoped::residue_id(&a.resi).parse::<usize>().ok())
        .collect::<BTreeSet<_>>();
    let n = (1..).find(|v| !used.contains(v)).unwrap();
    format!("TPT {n}")
}
fn label(l: &Ligand, j: usize) -> String {
    format!("{}{}", l.atoms[j].el, j + 1)
}
fn constraints(m: &mut Model, l: &Ligand, sites: &[usize]) {
    let mut pairs = BTreeSet::new();
    for a in 0..4 {
        let start = a * 6;
        for k in 0..6 {
            for offset in 1..=2 {
                pairs.insert((start + k, start + (k + offset) % 6, offset == 1));
            }
        }
        let names = sites[start..start + 6]
            .iter()
            .map(|&j| m.atoms[j].key())
            .collect::<Vec<_>>();
        m.cards.push(format!("FLAT 0.02 {}", names.join(" ")));
    }
    for k in 0..3 {
        pairs.insert((2 * k, 6 + 6 * k, true));
    }
    for (i, j, bond) in pairs {
        let d = (l.atoms[i].pos - l.atoms[j].pos).norm();
        let (key, sigma) = if bond {
            ("DFIX", 0.025)
        } else {
            ("DANG", 0.05)
        };
        m.cards.push(format!(
            "{key} {d:.4} {sigma} {} {}",
            m.atoms[sites[i]].key(),
            m.atoms[sites[j]].key()
        ));
    }
}
fn add(m: &mut Model, l: &Ligand, q: &Options, changed: &mut Vec<usize>) -> Result<()> {
    ensure!(
        l.conflicts() == 0,
        "存在近接冲突或重复引用，请在配体预览中检查"
    );
    ensure!(
        l.matched() == 0 || !(q.rigid || q.restrain),
        "刚体或整环限制适用于完整新建的配体，已有局部位点请使用补全"
    );
    let resi = residue(m);
    let mut sites = vec![];
    for (j, p) in l.atoms.iter().enumerate() {
        if let Some((a, _)) = &p.matched {
            if q.correct {
                let old = &mut m.atoms[a.site];
                ensure!(
                    old.afix == 0
                        && !old.fixed[..3].contains(&true)
                        && old.coord_code.iter().all(Option::is_none),
                    "{} 的位置已固定或由约束控制",
                    old.key()
                );
                old.p = m.ops[a.op].inv().apply(m.cell.inv * p.pos - v(a.shift));
                old.sigma = None;
                changed.push(a.site);
            }
            sites.push(a.site);
            continue;
        }
        let mut atom = Atom::new(&label(l, j), p.el, m.cell.inv * p.pos);
        atom.resi = resi.clone();
        if q.rigid {
            atom.afix = 66;
            if j % 6 == 0 {
                let d = if j == 0 { 1.34 } else { 1.37 };
                m.extra
                    .push(format!("AFIX@{} AFIX 66 {d:.2}", m.atoms.len()));
            }
        }
        let id = m.atoms.len();
        sites.push(id);
        changed.push(id);
        m.atoms.push(atom);
        if q.hydrogen && j >= 6 && j % 3 != 0 {
            let ring = 6 * (j / 6);
            let outward = p.pos - (l.atoms[ring].pos + l.atoms[ring + 3].pos) * 0.5;
            let mut h = Atom::new(
                &format!("H{}", j + 1),
                "H",
                m.cell.inv * (p.pos + 0.95 * outward.normalize()),
            );
            h.resi = resi.clone();
            h.afix = 43;
            h.u_link = Some(-1.2);
            h.u = m.atoms[id].u * 1.2;
            changed.push(m.atoms.len());
            m.atoms.push(h);
        }
    }
    if q.restrain {
        constraints(m, l, &sites)
    }
    Ok(())
}

fn hold(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    let metals = cmd == "fix_mu";
    let fix = cmd != "free";
    let ids = if !t.is_empty() {
        select::required(s, t)?
    } else if !metals && !s.selection.is_empty() {
        s.selection.clone()
    } else {
        let unit = geometry::unit_sites(&s.model);
        let nodes = net::nodes(&s.model, &unit)?;
        let mut set = BTreeSet::new();
        for n in nodes {
            set.insert(n.site);
            set.extend(n.alternatives);
            for a in n.halides {
                set.insert(a.site);
            }
        }
        if !metals {
            for (i, a) in s.model.atoms.iter().enumerate() {
                if a.resi.to_uppercase().starts_with("TPT ") {
                    set.insert(i);
                }
            }
        }
        set.into_iter().collect()
    };
    ensure!(!ids.is_empty(), "未找到金属卤化物或选区");
    let mut changed = vec![];
    for i in ids {
        let a = &mut s.model.atoms[i];
        if a.is_h() || a.is_q() || metals && !(net::metal(a) || net::halide(a)) {
            continue;
        }
        for k in 0..3 {
            if a.coord_code[k].is_none() {
                a.fixed[k] = fix
            }
        }
        if a.u_code.iter().all(Option::is_none) {
            a.fixed[4] = fix
        }
        changed.push(i);
    }
    ensure!(!changed.is_empty(), "没有可以设置的非氢位点");
    Ok(Answer::mutation(format!(
        "已{} {} 个位点的坐标与位移参数",
        if fix { "固定" } else { "释放" },
        changed.len()
    )))
}

pub fn run(session: &mut Session, cmd: &str, t: &[&str]) -> Result<Answer> {
    let sub = cmd.trim_start_matches("sponge.");
    if matches!(sub, "fix" | "free" | "fix_mu") {
        return hold(&mut session.state, sub, t);
    }
    if sub == "compaq" {
        return transform::run(&mut session.state, "compaq", t);
    }
    if sub == "clear" {
        session.state.view.tools.retain(|a| a["type"] != "sponge");
        return Ok(Answer::say("已关闭配体预览"));
    }
    ensure!(
        matches!(
            sub,
            "test" | "analyse" | "analyze" | "build_net" | "fit_ligand" | "fit_ligands" | "preview"
        ),
        "未知晶体海绵命令 {cmd}"
    );
    let mut q = Options::read(t)?;
    if sub == "preview" {
        q.preview = true
    }
    let design = Design::search(session, &q)?;
    let state = &mut session.state;
    let m = &mut state.model;
    let mut report = design.readout(m);
    report["tolerance"] = json!(q.tol);
    report["use_grid"] = json!(q.use_grid);
    let mut msg = format!(
        "{} 个金属卤化物，{} 个独立 TPT 配体",
        design.nodes.len(),
        design.entries.len()
    );
    if matches!(sub, "test" | "analyse" | "analyze") || q.report {
        return Ok(Answer::data(msg, report));
    }
    let picks = design.choose(m, &q, sub == "fit_ligand")?;
    report["chosen"] = json!(picks.iter().map(|i| i + 1).collect::<Vec<_>>());
    state.view.tools.retain(|x| x["type"] != "sponge");
    if q.preview {
        // Render a non-editable preview, including the exact symmetry images
        // of all three metal anchors. Generic fragment merge would duplicate
        // sites already traced in a partially built ligand.
        let mut coord = vec![];
        let mut lines = vec![];
        let mut anchors = vec![];
        let mut links = vec![];
        let mut context = vec![];
        for i in picks {
            let (t, l) = &design.entries[i];
            for (j, p) in l.atoms.iter().enumerate() {
                coord.push(p.pos);
                lines.push(p.pos);
                lines.push(l.atoms[6 * (j / 6) + (j + 1) % 6].pos);
            }
            for (k, a) in t.anchors.iter().enumerate() {
                lines.push(l.atoms[2 * k].pos);
                lines.push(l.atoms[6 + 6 * k].pos);
                links.push(l.atoms[9 + 6 * k].pos);
                links.push(a.pos);
            }
            for a in references(m, &design.nodes, t) {
                context.push(a.pos);
                anchors.push(json!({"site":a.site,"op":a.op,"shift":a.shift}));
            }
        }
        state
            .view
            .tools
            .push(json!({"type":"sponge","positions":coord,"lines":lines,
            "links":links,"context":context,"references":anchors,"chosen":report["chosen"]}));
        return Ok(Answer::say("已在原模型上叠合 TPT 预测位置"));
    }
    let mut changed = vec![];
    let n = m.atoms.len();
    for &i in &picks {
        let l = &design.entries[i].1;
        if q.correct || l.missing() > 0 {
            add(m, l, &q, &mut changed)?
        }
    }
    let added = m.atoms.len() - n;
    report["added"] = json!(added);
    report["adjusted"] = json!(changed.len() - added);
    msg += &format!(" · 新增 {added}，调整 {} 个位点", changed.len() - added);
    let mut a = Answer::data(msg, report);
    if !changed.is_empty() {
        m.fix_unit();
        state.set_selection(changed);
        state.view.packing = Default::default();
        a.edit = true;
    }
    Ok(a)
}
