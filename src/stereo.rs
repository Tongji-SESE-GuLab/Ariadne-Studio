//! Tetrahedral stereochemistry from the periodic bond graph.
//!
//! Ligands are ranked sphere by sphere. Within a sphere, descendants of a
//! higher-priority parent precede those of the next parent. Closing an actual
//! ring (same translated image) and a multiple bond introduce terminal
//! duplicate nodes. Isotopes only enter after the constitutional comparison.
use crate::{
    crystal::*,
    edit::{Answer, State, select},
    network::{self, Net, Node},
    packing_contacts::label,
};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

type Profile = Vec<Vec<u32>>;

struct Scene<'a> {
    m: &'a Model,
    net: &'a Net,
    explicit_only: bool,
    inferred: BTreeMap<(usize, usize), u8>,
    steps: usize,
}
#[derive(Clone, Copy, PartialEq)]
enum Rule {
    Atomic,
    Duplicate,
    Isotope,
}

impl Scene<'_> {
    fn atom(&self, p: Node) -> &Atom {
        &self.m.atoms[self.net.site(p)]
    }
    fn order(&mut self, a: Node, b: Node) -> u8 {
        let (i, j) = pair(self.net.site(a), self.net.site(b));
        if let Some(n) = self.m.order(i, j) {
            return n;
        }
        if self.explicit_only {
            return 1;
        }
        let mut k = [self.atom(a).z(), self.atom(b).z()];
        k.sort_unstable();
        let l = (self.m.cell.a * (self.net.coord(a) - self.net.coord(b))).norm();
        let valence = |p: Node| self.net.edges[p.0].len();
        let n = match k {
            [6, 6] if valence(a) < 4 && valence(b) < 4 && l < 1.26 => 3,
            [6, 6] if valence(a) < 4 && valence(b) < 4 && l < 1.365 => 2,
            [6, 7] if valence(a) < 4 && valence(b) < 4 && l < 1.21 => 3,
            [6, 7] if valence(a) < 4 && valence(b) < 4 && l < 1.305 => 2,
            [6, 8] if l < 1.30 => 2,
            [7, 8] if l < 1.255 => 2,
            [7, 7] if l < 1.30 => 2,
            [8, 15] | [8, 16] if l < 1.505 => 2,
            [6, 16] if l < 1.665 => 2,
            _ => 1,
        };
        if n > 1 {
            self.inferred.insert((i, j), n);
        }
        n
    }
    fn value(&self, q: Node, rule: Rule, dup: Option<usize>) -> u32 {
        let z = self.atom(q).z() as u32;
        let extra = match rule {
            Rule::Atomic => 0,
            Rule::Duplicate => dup.map(|n| 64 - n.min(63) as u32).unwrap_or(0),
            Rule::Isotope => {
                if self.atom(q).el == "D" {
                    1
                } else {
                    0
                }
            }
        };
        z * 4096 + extra
    }
    fn visit(&mut self, path: &mut Vec<Node>, depth: usize, rule: Rule) -> Option<Profile> {
        self.steps += 1;
        if self.steps > 120000 {
            return None;
        }
        let q = *path.last().unwrap();
        let mut key = vec![vec![self.value(q, rule, None)]];
        if depth == 0 {
            return Some(key);
        }
        let prev = path[path.len() - 2];
        let mut children = Vec::<Profile>::new();
        let mut aromatic = Vec::new();
        for t in self.net.adjacent(q) {
            let order = self.order(q, t);
            if order == 4 {
                aromatic.push(self.value(t, rule, None))
            } else {
                for _ in 1..order {
                    children.push(vec![vec![self.value(t, rule, Some(path.len()))]])
                }
            }
            if t == prev {
                continue;
            }
            if let Some(pos) = path.iter().position(|&v| v == t) {
                children.push(vec![vec![self.value(t, rule, Some(pos))]])
            } else {
                path.push(t);
                children.push(self.visit(path, depth - 1, rule)?);
                path.pop();
            }
        }
        // The single aromatic duplicate has the mean nuclear charge of
        // the neighbours participating in the delocalised system.
        if !aromatic.is_empty() {
            children.push(vec![vec![
                aromatic.iter().sum::<u32>() / aromatic.len() as u32,
            ]])
        }
        children.sort_by(|a, b| b.cmp(a));
        for level in 0..depth {
            let mut row = Vec::new();
            for c in &children {
                if let Some(v) = c.get(level) {
                    row.extend(v)
                } else if level == 1 && c.len() == 1 {
                    row.push(0)
                }
            }
            if row.is_empty() && level > 0 {
                break;
            }
            if level == 0 {
                row.push(0)
            }
            key.push(row);
        }
        Some(key)
    }
    fn rank(
        &mut self,
        center: Node,
        near: &[Node],
        limit: usize,
    ) -> Option<(Vec<Node>, usize, Rule, Vec<Profile>)> {
        let mut prior = vec![Vec::<Profile>::new(); 4];
        for rule in [Rule::Atomic, Rule::Duplicate, Rule::Isotope] {
            if rule == Rule::Isotope && !self.m.atoms.iter().any(|a| a.el == "D") {
                break;
            }
            for depth in 0..limit {
                let mut scores = prior.clone();
                for (k, &p) in near.iter().enumerate() {
                    scores[k].push(self.visit(&mut vec![center, p], depth, rule)?)
                }
                let mut order = [0, 1, 2, 3];
                order.sort_by(|&i, &j| scores[j].cmp(&scores[i]));
                if order.windows(2).all(|p| scores[p[0]] != scores[p[1]]) {
                    return Some((
                        order.iter().map(|&i| near[i]).collect(),
                        depth + 1,
                        rule,
                        order
                            .iter()
                            .map(|&i| scores[i].last().unwrap().clone())
                            .collect(),
                    ));
                }
                let ended = scores.iter().all(|v| v.last().unwrap().len() < depth + 1);
                if ended || depth + 1 == limit {
                    if !ended {
                        return None;
                    }
                    prior = scores;
                    break;
                }
            }
        }
        None
    }
    fn center(
        &mut self,
        parent: Node,
        limit: usize,
        debug: bool,
        show_equal: bool,
    ) -> Option<Value> {
        let atom = self.atom(parent);
        if atom.is_h() || atom.is_q() {
            return None;
        }
        let i = self.net.site(parent);
        let adjacent = self.net.adjacent(parent).collect::<Vec<_>>();
        if adjacent.len() != 4 {
            return None;
        }
        if adjacent.iter().any(|&a| {
            adjacent
                .iter()
                .any(|&b| self.atom(a).exclusive(self.atom(b)))
        }) {
            return None;
        }
        let name = atom.key();
        self.steps = 0;
        self.inferred.clear();
        let Some((ordered, depth, rule, profiles)) = self.rank(parent, &adjacent, limit) else {
            return show_equal.then(||json!({"atom":name,"site":i,"stereo":null,"message":"配体优先级并列或需要进一步比较"}));
        };
        let pts = ordered
            .iter()
            .map(|&p| self.net.image(self.m, p))
            .collect::<Vec<_>>();
        let c = self.m.cell.a * self.net.coord(parent);
        let a = pts[0].pos - pts[3].pos;
        let b = pts[1].pos - pts[3].pos;
        let d = pts[2].pos - pts[3].pos;
        let det = a.dot(&b.cross(&d));
        if det.abs() < 0.03 * a.norm() * b.norm() * d.norm() {
            return show_equal
                .then(|| json!({"atom":name,"site":i,"stereo":null,"message":"四个近邻近似共面"}));
        }
        let volume = det / 6.;
        let stereo = if volume < 0. { "R" } else { "S" };
        let inferred = self
            .inferred
            .iter()
            .map(|(&(a, b), &n)| {
                format!("{}–{} ({n})", self.m.atoms[a].key(), self.m.atoms[b].key())
            })
            .collect::<Vec<_>>();
        let mut row = json!({"atom":name,"site":i,"stereo":stereo,"priority":pts.iter().map(|p|label(self.m,p)).collect::<Vec<_>>(),
            "volume_signed":volume,"shell":depth,"rule":match rule{Rule::Atomic=>"1a",Rule::Duplicate=>"1b",Rule::Isotope=>"2"},
            "inferred_orders":inferred});
        if debug {
            row["spheres"] = json!(
                profiles
                    .into_iter()
                    .map(|p| p
                        .into_iter()
                        .map(|v| v.into_iter().map(|z| z as f64 / 4096.).collect::<Vec<_>>())
                        .collect::<Vec<_>>())
                    .collect::<Vec<_>>()
            );
            row["vectors"] = json!(pts.iter().map(|p| p.pos - c).collect::<Vec<_>>());
        }
        Some(row)
    }
}

pub fn analyse(s: &mut State, args: &[&str]) -> Result<Answer> {
    let mut debug = false;
    let mut explicit_only = false;
    let mut limit = 20usize;
    let mut show_equal = false;
    let mut mark = false;
    let mut copy = false;
    let mut names = vec![];
    for &q in args {
        match q {
            "-d" | "-d=full" => debug = true,
            "-a" | "-all" => show_equal = true,
            "-c" => copy = true,
            "-g" => mark = true,
            "-explicit" => explicit_only = true,
            _ if q.starts_with("-depth=") => limit = q[7..].parse()?,
            _ => names.push(q),
        }
    }
    ensure!((2..=40).contains(&limit), "比较层数应在 2 到 40 之间");
    let filter = select::ids(s, &names)?.into_iter().collect::<BTreeSet<_>>();
    let m = &s.model;
    let net = network::analyse(m)?;
    let mut graph = Scene {
        m,
        net: &net,
        explicit_only,
        inferred: Default::default(),
        steps: 0,
    };
    let mut rows = vec![];
    let mut n = 0;
    if mark {
        s.view.tools.retain(|v| v["kind"] != "rsa")
    }
    for q in net.primary(m) {
        let i = net.site(q);
        if !filter.is_empty() && !filter.contains(&i) {
            continue;
        }
        if let Some(row) = graph.center(q, limit, debug, show_equal) {
            if let Some(st) = row["stereo"].as_str() {
                n += 1;
                if mark {
                    s.view.tools.push(json!({"type":"centroid","kind":"rsa","center":m.cell.a*m.atoms[i].p,"label":format!("{} ({st})",m.atoms[i].key())}))
                }
            }
            rows.push(row)
        }
    }
    let mut ans = Answer::data(format!("手性中心 · {n} 个已指认"), rows);
    if copy {
        ans.kind = "copy-result".into()
    }
    Ok(ans)
}
