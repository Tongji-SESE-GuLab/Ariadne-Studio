//! Local, reproducible translations of refinement shorthand and common Chinese requests.
//! Every target is resolved against the project before executing an edit.
use super::{select::atom_id, *};
use regex::Regex;
use std::sync::LazyLock;

macro_rules! captures {
    ($pattern:literal, $text:expr) => {{
        static RE: LazyLock<Regex> = LazyLock::new(|| Regex::new($pattern).unwrap());
        RE.captures($text)
    }};
}
#[derive(Debug, Clone, Serialize)]
pub struct Instruction {
    pub syntax: &'static str,
    pub command: String,
    pub action: String,
    pub sites: Vec<String>,
}
impl Instruction {
    fn new(command: impl Into<String>, action: impl Into<String>) -> Self {
        Self {
            command: command.into(),
            action: action.into(),
            sites: vec![],
            syntax: "中文",
        }
    }
    fn targets(mut self, sites: Vec<String>) -> Self {
        if !sites.is_empty() {
            self.command.push(' ');
            self.command.push_str(&sites.join(" "));
        }
        self.sites = sites;
        self
    }
    fn short(mut self) -> Self {
        self.syntax = "简写";
        self
    }
}
fn clean(line: &str) -> String {
    let mut x = line
        .trim()
        .trim_end_matches(['。', '！', '!', ';', '；'])
        .trim()
        .replace(['，', '、', '和', '与', '及'], ",")
        .replace(['—', '–', '−', '－', '‑'], "-")
        .replace("＋／－", "±")
        .replace("+/-", "±")
        .replace("+-", "±")
        .replace('＝', "=")
        .replace('％', "%")
        .replace('（', "(")
        .replace('）', ")")
        .replace('Å', "Å")
        .replace("埃", "Å")
        .replace("℃", "°C")
        .replace('：', ":");
    for prefix in ["请帮我", "帮我", "请", "让", "把", "将", "给"] {
        if let Some(s) = x.trim_start().strip_prefix(prefix) {
            x = s.trim_start().into()
        }
    }
    x
}
fn safe_name(v: String) -> Result<String> {
    ensure!(
        !v.is_empty()
            && v.len() < 180
            && v.chars()
                .all(|c| c.is_ascii_alphanumeric() || "_.'+-".contains(c))
            && v.as_bytes()[0].is_ascii_alphabetic(),
        "原子标签 {v} 请用位点编号或结构编辑器操作"
    );
    Ok(v)
}
fn element(name: &str) -> Option<&'static str> {
    Some(match name {
        "碳" => "C",
        "氮" => "N",
        "氧" => "O",
        "氢" => "H",
        "氘" => "D",
        "氟" => "F",
        "磷" => "P",
        "硫" => "S",
        "氯" => "Cl",
        "溴" => "Br",
        "碘" => "I",
        "钴" => "Co",
        "镍" => "Ni",
        "铜" => "Cu",
        "锌" => "Zn",
        "铁" => "Fe",
        "锰" => "Mn",
        "镁" => "Mg",
        "锆" => "Zr",
        "铝" => "Al",
        "硼" => "B",
        "硅" => "Si",
        "钙" => "Ca",
        "钠" => "Na",
        "锂" => "Li",
        "钾" => "K",
        "银" => "Ag",
        "金" => "Au",
        "铂" => "Pt",
        "钛" => "Ti",
        "钯" => "Pd",
        "镉" => "Cd",
        "铬" => "Cr",
        "钒" => "V",
        _ => return None,
    })
}
fn selected(s: &State) -> Result<Vec<String>> {
    ensure!(!s.selection.is_empty(), "请先选中位点，或输入明确的原子名");
    s.key_list(&s.selection)
        .into_iter()
        .map(safe_name)
        .collect()
}
fn targets(s: &State, names: &str) -> Result<Vec<String>> {
    let names = names
        .trim()
        .trim_end_matches('的')
        .trim()
        .replace("选中的", "选中")
        .replace("所有的", "所有");
    if matches!(
        names.as_str(),
        "" | "所选"
            | "选中"
            | "选择"
            | "选区"
            | "当前选择"
            | "选中位点"
            | "选中原子"
            | "所选原子"
            | "所选位点"
            | "当前选区"
            | "sel"
            | "selected"
            | "@"
    ) {
        return selected(s);
    }
    let mut out = vec![];
    for token in names
        .split(|x: char| x == ',' || x.is_whitespace())
        .filter(|q| !q.is_empty() && *q != "的")
    {
        let full = token.starts_with("所有")
            || token.starts_with("全部")
            || token.ends_with("元素")
            || token.starts_with('$');
        let name = token
            .trim_start_matches("所有")
            .trim_start_matches("全部")
            .trim_start_matches('$')
            .trim_end_matches("原子")
            .trim_end_matches("位点")
            .trim_end_matches("元素");
        let mut ids = vec![];
        match name {
            "选中" | "所选" | "选区" | "sel" | "selected" | "@" => {
                out.extend(selected(s)?);
                continue;
            }
            "" if full => {
                ids.extend((0..s.model.atoms.len()).filter(|&i| !s.model.atoms[i].is_q()))
            }
            "all" | "*" | "全结构" | "全体" => {
                ids.extend((0..s.model.atoms.len()).filter(|&i| !s.model.atoms[i].is_q()))
            }
            "非氢" | "非H" | "重" | "nonh" | "non-H" => ids = select::ids(s, &["nonh"])?,
            "金属" | "金属中心" | "metals" | "M" => ids = select::ids(s, &["metal"])?,
            "NPD" | "非正定" => ids = select::ids(s, &["npd"])?,
            "各向异性" | "anis" => ids = select::ids(s, &["anis"])?,
            "各向同性" | "iso" => ids = select::ids(s, &["iso"])?,
            _ => {
                if !full
                    && s.model.atoms.iter().any(|a| {
                        a.key().eq_ignore_ascii_case(name) || a.label.eq_ignore_ascii_case(name)
                    })
                {
                    ids.push(atom_id(&s.model, name)?)
                } else if let Some((site, code)) = name.split_once('@') {
                    let i = atom_id(&s.model, site)?;
                    ensure!(
                        code.chars().all(|c| c.is_ascii_digit() || c == '_'),
                        "请使用名称@2_555 指定对称像"
                    );
                    let op = select::image_op(&s.model, code)?;
                    ensure!(
                        s.model.ops.iter().any(|q| q.eq_mod(&op)),
                        "当前空间群没有对称操作 {code}"
                    );
                    out.push(format!("{}@{}", safe_name(s.model.atoms[i].key())?, code));
                    continue;
                } else if name.starts_with('#') {
                    ids.push(atom_id(&s.model, name)?)
                } else if let Ok(el) = strict_symbol(element(name).unwrap_or(name)) {
                    ensure!(
                        element(name).is_some() || el.eq_ignore_ascii_case(name),
                        "找不到原子 {name}"
                    );
                    ids.extend(
                        s.model
                            .atoms
                            .iter()
                            .enumerate()
                            .filter(|(_, a)| a.el == el)
                            .map(|(i, _)| i),
                    )
                } else {
                    bail!("找不到位点 {token}，请核对原子名或残基号")
                }
            }
        }
        ensure!(!ids.is_empty(), "{token} 没有匹配的位点");
        out.extend(
            s.key_list(&ids)
                .into_iter()
                .map(safe_name)
                .collect::<Result<Vec<_>>>()?,
        );
        ensure!(out.len() <= 10000, "匹配位点超过一万，请使用元素选择器");
    }
    ensure!(!out.is_empty(), "请指定要操作的位点");
    Ok(out)
}
fn single(s: &State, name: &str) -> Result<String> {
    let atoms = targets(s, name)?;
    ensure!(
        atoms.len() == 1,
        "{name} 匹配 {} 个位点，请指定唯一原子",
        atoms.len()
    );
    Ok(atoms[0].clone())
}
fn distance_atoms(s: &State, text: &str) -> Result<Vec<String>> {
    let word = text
        .trim()
        .trim_end_matches("之间")
        .trim_end_matches('的')
        .trim();
    if word.contains('-') || word.contains(',') {
        word.split(['-', ','])
            .map(str::trim)
            .map(|x| {
                ensure!(!x.is_empty(), "请列出完整的原子对");
                single(s, x)
            })
            .collect()
    } else {
        targets(s, word)
    }
}
fn uncertainty(text: &str) -> Result<(f64, Option<f64>)> {
    let x = text
        .replace(['Å', '度', '°', ' '], "")
        .replace("标准差为", "±")
        .replace("标准差", "±")
        .replace("误差为", "±")
        .replace("误差", "±")
        .replace('σ', "±")
        .replace("±=", "±")
        .replace(",±", "±");
    let cap = captures!(
        r"^([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+))(?:±([0-9]*\.?[0-9]+)|\(([0-9]+)\))?$",
        &x
    )
    .context("目标值示例 1.50 ± 0.02 Å，或 1.50(2)")?;
    let d = number(&cap[1])?;
    let sigma = if let Some(sig) = cap.get(2) {
        Some(number(sig.as_str())?)
    } else if let Some(sig) = cap.get(3) {
        let decimals = cap[1].split_once('.').map_or(0, |(_, b)| b.len());
        Some(number(sig.as_str())? * 10_f64.powi(-(decimals as i32)))
    } else {
        None
    };
    if let Some(sd) = sigma {
        ensure!(sd > 0. && sd.is_finite(), "标准差须大于零")
    }
    Ok((d, sigma))
}
fn physical(x: f64) -> String {
    let rounded = format!("{x:.12}");
    let trimmed = rounded.trim_end_matches('0').trim_end_matches('.');
    if trimmed == "0" && x != 0. {
        x.to_string()
    } else {
        trimmed.into()
    }
}

fn restraint(s: &State, atoms: &str, kind: &str, value: &str) -> Result<Instruction> {
    let and = distance_atoms(s, atoms)?;
    let (head, explanation, n) = match kind {
        "键长" | "距离" | "键距" | "bond" => ("DFIX", "限制距离", 2),
        "键角" | "夹角" | "角度" | "angle" => ("restrain angle", "限制键角", 3),
        "二面角" | "扭转角" | "torsion" => ("restrain torsion", "限制二面角", 4),
        _ => match and.len() {
            2 => ("DFIX", "限制距离", 2),
            3 => ("restrain angle", "限制键角", 3),
            4 => ("restrain torsion", "限制二面角", 4),
            _ => bail!("距离、键角和二面角分别需要 2、3、4 个位点"),
        },
    };
    ensure!(
        and.len() == n,
        "{explanation}需要 {n} 个位点，实际匹配 {} 个",
        and.len()
    );
    ensure!(
        and.iter().collect::<BTreeSet<_>>().len() == n,
        "请指定不同的位点或对称副本"
    );
    ensure!(
        if n == 2 {
            !value.contains(['度', '°'])
        } else {
            !value.contains('Å')
        },
        "距离单位为 Å，角度单位为 °"
    );
    let (target, sd) = uncertainty(value)?;
    ensure!(
        match n {
            2 => target > 0.,
            3 => (0.0..=180.).contains(&target),
            _ => (-360.0..=360.).contains(&target),
        },
        "几何目标值超出范围"
    );
    let sigma = sd.map(|v| format!(" {}", physical(v))).unwrap_or_default();
    Ok(Instruction::new(format!("{head} {}{sigma}", physical(target)), explanation).targets(and))
}
fn equal_bonds(s: &State, a: &str, b: &str) -> Result<Instruction> {
    let mut left = distance_atoms(s, a)?;
    let right = distance_atoms(s, b)?;
    ensure!(
        left.len() == 2 && right.len() == 2,
        "等长限制应给出两对原子"
    );
    ensure!(
        left[0] != left[1]
            && right[0] != right[1]
            && left != right
            && !(left[0] == right[1] && left[1] == right[0]),
        "等长限制需要两条不同的键"
    );
    left.extend(right);
    Ok(Instruction::new("SADI", "两条键等长").targets(left))
}
fn param(x: &str) -> Result<&'static str> {
    Ok(match x.trim().to_ascii_lowercase().as_str() {
        "xyz" | "坐标" | "位置" | "原子坐标" | "分数坐标" | "位置参数" => "xyz",
        "x" | "x坐标" => "x",
        "y" | "y坐标" => "y",
        "z" | "z坐标" => "z",
        "占位" | "占有率" | "占位率" | "占有因子" | "占位因子" | "占有量" | "occupancy" | "occ"
        | "occu" | "sof" => "occu",
        "位移" | "位移参数" | "热运动" | "热参数" | "温度因子" | "原子位移参数" | "adp" | "u"
        | "ueq" | "uiso" => "U",
        _ => bail!("参数可用坐标、占位或 ADP"),
    })
}
fn lock(s: &State, verb: &str, name: &str, k: &str) -> Result<Instruction> {
    let k = param(k)?;
    let fix = matches!(verb, "固定" | "锁定" | "冻结" | "fix" | "lock");
    let action = if fix { "固定" } else { "释放" };
    let field = match k {
        "xyz" => "分数坐标",
        "x" => "x 坐标",
        "y" => "y 坐标",
        "z" => "z 坐标",
        "U" => "位移参数",
        _ => "占位",
    };
    Ok(Instruction::new(
        format!("{} {k}", if fix { "fix" } else { "free" }),
        format!("{action}{field}"),
    )
    .targets(targets(s, name)?))
}
fn assign(s: &State, name: &str, k: &str, rhs: &str) -> Result<Instruction> {
    let sites = targets(s, name)?;
    let field = k.to_ascii_lowercase();
    let rhs = rhs.trim().trim_end_matches(['。', ';']);
    let value = |x: &str| -> Result<f64> {
        ensure!(
            x.chars()
                .all(|c| c.is_ascii_digit() || ".+-eE/".contains(c))
                && !x.is_empty()
                && x.matches('/').count() <= 1,
            "请输入单个数值"
        );
        number(x)
    };
    if matches!(
        rhs.to_ascii_lowercase().as_str(),
        "free" | "fix" | "lock" | "unlock" | "固定" | "释放"
    ) {
        return lock(s, &rhs.to_ascii_lowercase(), name, k);
    }
    let (cmd, explanation) = match field.as_str() {
        "part" | "组" | "无序组" => {
            let p = rhs.parse::<i32>().context("PART 须为整数")?;
            (format!("part {p}"), "指定无序组")
        }
        "resi" | "残基" => {
            let r = rhs.parse::<i32>().context("请输入残基号")?;
            (format!("resi {r}"), "设置残基号")
        }
        "元素" | "element" | "el" | "type" => {
            let e = strict_symbol(element(rhs).unwrap_or(rhs))?;
            return Ok(Instruction {
                command: format!("element {} {e}", sites.join(" ")),
                action: "修改元素".into(),
                sites,
                syntax: "中文",
            });
        }
        "名称" | "name" | "label" => {
            ensure!(sites.len() == 1, "请指定一个位点");
            let new = safe_name(rhs.into())?;
            return Ok(Instruction {
                command: format!("name {} {new}", sites[0]),
                action: "重命名位点".into(),
                sites,
                syntax: "中文",
            });
        }
        "x" | "y" | "z" | "u11" | "u22" | "u33" | "u12" | "u13" | "u23" | "u21" | "u31" | "u32" => {
            let v = value(rhs.trim_end_matches("Å²").trim())?;
            (format!("setval {field} {}", physical(v)), "修改位点参数")
        }
        "xyz" | "坐标" => {
            let nums = rhs
                .trim_matches(['(', ')'])
                .split([',', ' '])
                .filter(|x| !x.is_empty())
                .map(value)
                .collect::<Result<Vec<_>>>()?;
            ensure!(
                nums.len() == 3 && sites.len() == 1,
                "请输入单个位点的三个分数坐标"
            );
            (
                format!("xyz {} {} {}", nums[0], nums[1], nums[2]),
                "移动到分数坐标",
            )
        }
        _ => match param(k)? {
            "occu" => {
                let n = if let Some(v) = rhs.strip_suffix('%') {
                    value(v.trim())? / 100.
                } else {
                    value(rhs)?
                };
                ensure!((0.0..=1.).contains(&n), "占位范围 0 到 1，也可输入百分比");
                (format!("occu {}", physical(n)), "设置并固定占位")
            }
            "U" => {
                let n = value(rhs.trim_end_matches("Å²").trim_end_matches("Å2").trim())?;
                ensure!(n >= 0., "位移参数必须为非负值");
                (
                    format!("setval ueq {}", physical(n)),
                    "设置等效位移并保持张量形状",
                )
            }
            _ => bail!("请指定一个分量"),
        },
    };
    Ok(Instruction::new(cmd, explanation).targets(sites))
}
pub fn setval(s: &mut State, args: &[&str]) -> Result<Answer> {
    ensure!(args.len() >= 2, "setval U11 0.02 C1");
    let x = number(args[1])?;
    let field = args[0].to_ascii_lowercase();
    let ids = select::required(s, &args[2..])?;
    for &i in &ids {
        let a = &s.model.atoms[i];
        ensure!(!a.is_q(), "Q 峰没有可精修的位移参数");
        let patch = match field.as_str() {
            "x" | "y" | "z" => {
                let k = "xyz".find(&field).unwrap();
                let a = &mut s.model.atoms[i];
                a.p[k] = x;
                a.coord_code[k] = None;
                a.sigma = None;
                continue;
            }
            "ueq" | "u" => json!({"u":x}),
            other => {
                let j = match other {
                    "u11" => 0,
                    "u22" => 1,
                    "u33" => 2,
                    "u12" | "u21" => 3,
                    "u13" | "u31" => 4,
                    "u23" | "u32" => 5,
                    _ => bail!("字段应为 x、y、z、Ueq 或 Uij"),
                };
                let mut u = a.aniso.context("请先用 anis 转换各向同性位点")?;
                u[j] = x;
                json!({"aniso":u})
            }
        };
        edit_atoms::patch(s, i, &patch)?;
    }
    Ok(Answer::mutation(format!(
        "已修改 {} 个位点的 {field}",
        ids.len()
    )))
}

fn shorthand(s: &State, x: &str) -> Result<Option<Instruction>> {
    let x = x.trim();
    if let Some(c) = captures!(
        r"(?i)^(.+?)\.(occ|occu|occupancy|u(?:eq|iso|[123]{2})?|xyz|[xyz]|adp|part|resi|name|label|el|element|type)\s*=\s*(.+)$",
        x
    ) {
        if c[1].contains('(') || c[1].contains('=') || c[1].contains(" where ") {
            return Ok(None);
        }
        return Ok(Some(assign(s, &c[1], &c[2], &c[3])?.short()));
    }
    if let Some(c) = captures!(
        r"(?i)^(fix|lock|free|unlock)\s+([a-z0-9_,$#@]+)\.(xyz|[xyz]|occ|occu|Ueq|U|adp)$",
        x
    ) {
        return Ok(Some(
            lock(s, &c[1].to_ascii_lowercase(), &c[2], &c[3])?.short(),
        ));
    }
    if let Some(c) = captures!(
        r"(?i)^([a-z#@][a-z0-9_@#'.]*(?:\s*-\s*[a-z#][a-z0-9_@#'.]*){1,3})\s*=\s*(.+)$",
        x
    ) {
        let pair = captures!(
            r"(?i)^([a-z#][a-z0-9_@#'.]*\s*-\s*[a-z#][a-z0-9_@#'.]*)$",
            &c[2]
        )
        .is_some();
        return Ok(Some(
            if pair {
                equal_bonds(s, &c[1], &c[2])?
            } else {
                restraint(s, &c[1], "", &c[2])?
            }
            .short(),
        ));
    }
    if let Some(c) = captures!(
        r"(?i)^(d|bond|angle|torsion|occ|ueq|adp)\(([^()]*)\)\s*=\s*(.+)$",
        x
    ) {
        let key = c[1].to_ascii_lowercase();
        let result = match key.as_str() {
            "d" | "bond" => restraint(s, &c[2], "bond", &c[3])?,
            "angle" | "torsion" => restraint(s, &c[2], &key, &c[3])?,
            _ => assign(s, &c[2], &key, &c[3])?,
        };
        return Ok(Some(result.short()));
    }
    Ok(None)
}
fn selection_restraint(s: &State, value: &str, kind: &str) -> Result<Instruction> {
    if s.picked.is_empty() {
        return restraint(s, "选中", kind, value);
    }
    let n = match kind {
        "键长" | "距离" => 2,
        "键角" => 3,
        "二面角" => 4,
        _ => bail!("请选择几何类型"),
    };
    ensure!(s.picked.len() == n, "{kind}需要选中 {n} 个位点");
    let mut labels = vec![];
    for p in &s.picked {
        let mut key = safe_name(s.model.atoms[p.site].key())?;
        if !p.primary {
            ensure!(
                p.shift.iter().all(|&x| (-5..=4).contains(&x)),
                "位移超过对称编码，请直接使用所选位点的 SHELX 命令"
            );
            key += &format!(
                "@{}_{}{}{}",
                p.op + 1,
                p.shift[0] + 5,
                p.shift[1] + 5,
                p.shift[2] + 5
            );
        }
        labels.push(key);
    }
    restraint(s, &labels.join(","), kind, value)
}
pub fn parse(s: &State, line: &str) -> Result<Option<Instruction>> {
    let indicator = line
        .split_whitespace()
        .collect::<String>()
        .to_ascii_lowercase();
    if matches!(
        indicator.as_str(),
        "按分辨率查看rint"
            | "分辨率统计"
            | "分辨率分段"
            | "分段rint"
            | "rint分段"
            | "查看cc1/2"
            | "cc1/2"
            | "cc½"
    ) {
        return Ok(Some(literal(s, "refstats -shells")));
    }
    if matches!(
        indicator.as_str(),
        "哪些反射影响rint" | "rint贡献" | "查看等价反射" | "等价反射偏差" | "rint偏差"
    ) {
        return Ok(Some(literal(s, "refstats -groups")));
    }
    if matches!(
        indicator.as_str(),
        "maxpeak"
            | "minhole"
            | "r(int)"
            | "查看rint"
            | "查看r(int)"
            | "查看maxpeak"
            | "查看minhole"
            | "最大残余峰"
            | "最深残余谷"
            | "最高差值峰"
            | "最深差值谷"
            | "rσ"
            | "rsigma"
            | "r(sigma)"
            | "查看rσ"
            | "查看rsigma"
            | "最大峰"
            | "最深谷"
            | "最高残余峰"
            | "最低残余谷"
            | "查看峰谷"
            | "rmeas"
            | "rpim"
    ) {
        return Ok(Some(literal(s, "refstats")));
    }
    let cn = line.chars().any(|x| ('\u{3400}'..='\u{9fff}').contains(&x));
    if !cn && !line.contains(['=', '＝', '.']) {
        return Ok(None);
    }
    if !cn
        && !line.contains(['=', '＝'])
        && !["fix ", "free ", "lock ", "unlock "]
            .iter()
            .any(|k| line.starts_with(k))
    {
        return Ok(None);
    }
    let raw = line
        .split_whitespace()
        .next()
        .unwrap_or_default()
        .to_ascii_lowercase();
    if script::supports(&raw)
        || application::supports(&raw)
        || matches!(raw.as_str(), "@update" | "updatejson" | "@export")
        || files::supports(&raw)
        || raw.starts_with("file.")
        || raw.starts_with("time.")
        || raw
            .split_once('(')
            .is_some_and(|(k, _)| expression::syntax(k))
        || s.macros.contains_key(&raw)
        || s.aliases.contains_key(&raw)
    {
        return Ok(None);
    }
    if matches!(
        raw.as_str(),
        "calcvars"
            | "maskcontent"
            | "rem"
            | "titl"
            | "macro"
            | "alias"
            | "def"
            | "setvar"
            | "load"
            | "save"
            | "open"
            | "export"
            | "addins"
            | "engine"
            | "echo"
            | "olex2c"
            | "title"
            | "filename"
            | "help"
            | "file"
            | "set"
            | "note"
            | "hklimport"
            | "testhklf"
            | "attach"
            | "overlay"
            | "reap"
            | "@reap"
    ) {
        return Ok(None);
    }
    // Standard macro switches such as graphsr -b=22 are not bond equations.
    if line
        .split_whitespace()
        .skip(1)
        .any(|w| w.starts_with('-') && w.contains('='))
        && (catalogue::known(&raw) || s.aliases.contains_key(&raw) || s.macros.contains_key(&raw))
    {
        return Ok(None);
    }
    let x = clean(line);
    if let Some(short) = shorthand(s, &x)? {
        return Ok(Some(short));
    }
    if !cn {
        return Ok(None);
    }
    ensure!(x.len() <= 4096, "请分成几条简短的操作");
    ensure!(
        ![
            "不要",
            "不需要",
            "不用",
            "别",
            "不许",
            "暂不",
            "不能",
            "不想",
            "除了",
            "以外",
            "除外",
            "取消固定",
            "禁止",
            "是否",
            "如果",
            "?",
            "？"
        ]
        .iter()
        .any(|p| x.contains(p)),
        "请直接指定操作和位点，如“释放 Co 的坐标”"
    );
    let flat = x.split_whitespace().collect::<String>();
    let flat = flat.trim_end_matches("一下");
    let quick = match flat {
        "补氢" | "加氢" | "添加氢" | "添加氢原子" | "自动加氢" | "自动补氢" | "补全氢原子"
        | "补齐氢原子" => Some(("hadd", "按局部配位补氢")),
        "去氢" | "删除氢原子" | "删除氢" | "去掉氢原子" => {
            Some(("delh", "删除氢原子"))
        }
        "隐藏氢" | "隐藏氢原子" | "关闭氢原子" => Some(("h off", "隐藏氢原子")),
        "显示氢" | "显示氢原子" => Some(("h on", "显示氢原子")),
        "显示晶胞" | "打开晶胞" => Some(("cell on", "显示晶胞")),
        "隐藏晶胞" | "关闭晶胞" => Some(("cell off", "隐藏晶胞")),
        "显示标签" | "标注原子名" | "显示原子名" => Some(("labels on", "标注原子名")),
        "关闭标签" | "隐藏标签" => Some(("labels off", "隐藏标签")),
        "显示Ueq" | "标注Ueq" | "标注热参数" => Some(("labels u", "标注位移参数")),
        "显示主轴" | "显示ADP主轴" => Some(("adpaxes selected", "显示所选位点主轴")),
        "显示全部主轴" => Some(("adpaxes all", "显示全部主轴")),
        "隐藏主轴" => Some(("adpaxes off", "隐藏主轴")),
        "球棍" | "球棍模型" | "显示球棍模型" => Some(("style ball", "显示球棍模型")),
        "显示Q峰" | "显示差峰" => Some(("q on", "显示 Q 峰")),
        "隐藏Q峰" | "隐藏差峰" => Some(("q off", "隐藏 Q 峰")),
        "清理Q峰" | "删除Q峰" => Some(("clean", "清理 Q 峰")),
        "计算差值图" | "差值图" | "差值电子密度" | "计算差值电子密度" => {
            Some(("map diff", "计算差值电子密度"))
        }
        "求解" | "解结构" | "求解结构" => Some(("solve", "提交结构求解")),
        "自动求解" | "自动解结构" | "求解并精修" => Some(("autosolve", "求解并精修")),
        "检查元素" | "检查元素指认" | "检查原子类型" | "自动识别元素" => {
            Some(("ata -1", "预览元素候选"))
        }
        "用差值图检查元素" | "差值图检查元素" => {
            Some(("fata -1", "比较差值图和元素候选"))
        }
        "手性" | "手性中心" | "检查手性" | "分析手性" | "查看手性中心" => {
            Some(("rsa", "检查四配位中心的构型"))
        }
        "标注手性中心" | "显示手性中心" => Some(("rsa -g", "在模型上标注手性中心")),
        "查找π堆积" | "芳环堆积" | "π堆积" => Some(("pipi", "查找芳环堆积")),
        "显示π堆积" => Some(("pipi -g", "展开环对并标距")),
        "分析晶体海绵" | "检查晶体海绵" | "查找TPT配体" => {
            Some(("sponge.analyse", "识别晶体海绵的金属节点与配体"))
        }
        "预览TPT配体" | "预览海绵骨架" => Some(("sponge.preview", "预览 TPT 配体")),
        "补全TPT配体" | "补全海绵骨架" => Some(("sponge.build_net", "补全 TPT 骨架")),
        "关闭配体预览" => Some(("sponge.clear", "关闭 TPT 配体预览")),
        "用Do检查结构"
        | "用DO检查结构"
        | "用AriadneDo检查结构"
        | "用do检查结构"
        | "用Do检查"
        | "Do检查" => Some(("do check", "用 Ariadne Do 检查结构")),
        "用Do生成报告" | "生成Do报告" | "用AriadneDo生成报告" | "生成检查报告" => {
            Some(("do report", "生成 Ariadne Do 检查报告"))
        }
        "用Do检查反射" | "用Do计算Rint" => Some(("do xprep", "用 Ariadne Do 计算合并统计")),
        "用Do计算差值图" | "用Do计算差值密度" => {
            Some(("do map", "用 Ariadne Do 计算差值图"))
        }
        "检查结构" | "模型检查" => Some(("check", "检查模型")),
        "采用建议权重" | "更新权重" => Some(("updatewght", "应用建议权重")),
        "估计权重" | "计算建议权重" => Some(("suggestwght", "拟合建议权重")),
        "更新化学式" | "更新UNIT" => Some(("fixunit", "更新晶胞组成")),
        "查看位移参数" | "查看ADP" | "查看热参数" => Some(("adpinfo", "查看位移参数")),
        "查看键长" | "查看键长,键角" => Some(("bang", "查看几何表")),
        "异常反射"
        | "离群反射"
        | "逐反射偏差"
        | "查看异常反射"
        | "查看拟合偏差"
        | "哪些反射偏差最大"
        | "查看离群反射" => Some(("outliers", "逐反射偏差")),
        "导入精修参数" | "载入精修参数" | "导入精修结果" | "读入外部精修结果" | "更新精修参数" => {
            Some(("@update", "导入精修参数"))
        }
        "查看精修进度" | "精修进度" | "计算进度" | "查看计算进度" => {
            Some(("refprogress", "查看计算进度"))
        }
        "停止精修" | "中止精修" | "取消精修" => {
            Some(("SetOlex2RefinementInterrupt()", "停止当前项目的精修"))
        }
        "查看精修参数"
        | "精修参数表"
        | "查看精修参数表"
        | "精修参数误差"
        | "精修不确定度"
        | "查看参数相关性"
        | "精修比例因子" => Some(("refparams", "查看精修参数与不确定度")),
        "逐轮精修" | "收敛过程" | "查看收敛过程" | "查看精修收敛" | "收敛曲线" | "查看收敛曲线"
        | "精修曲线" | "迭代记录" | "精修迭代" => {
            Some(("refcycles", "查看精修收敛过程"))
        }
        "精修历史" | "精修趋势" | "查看精修历史" | "比较精修结果" | "对比精修结果"
        | "查看精修趋势" | "对比历次精修" => Some(("refhistory", "比较精修结果")),
        "精修结果" | "查看精修结果" | "精修指标" | "查看精修指标" | "精修参数" | "最高残差峰"
        | "最大残差峰" | "残差峰谷" | "查看残差峰谷" => {
            Some(("refstats", "查看精修指标"))
        }
        "重新计算精修指标" | "重算精修结果" | "重算残差峰谷" => {
            Some(("refstats -calc", "按当前模型重算指标"))
        }
        "检查限制" | "检查精修限制" | "检查限制残差" | "查看限制偏差" => {
            Some(("restcheck", "按当前坐标检查限制"))
        }
        "查看测量记录" | "测量记录" | "重算测量" | "重算测量记录" => {
            Some(("calcvars", "重算测量记录"))
        }
        "标注测量记录" | "显示测量标注" => {
            Some(("calcvars show all", "标注已记录的几何量"))
        }
        "记录测量" | "保留距离" | "保存测量" | "保存上次测量" | "记录上次测量" => {
            Some(("calcvars save", "保存上一次测量"))
        }
        "记录选区" | "保存选区测量" => Some(("calcvars add -", "按点选顺序保存测量")),
        "查看氢键" => Some(("hbonds", "计算氢键")),
        "取消选择" => Some(("sel none", "清空选区")),
        "全选" => Some(("sel all", "选择所有位点")),
        "全结构各向异性" | "各向异性" | "各向异性精修" | "非氢各向异性" => {
            Some(("anis nonh", "将非氢原子设为各向异性"))
        }
        _ => None,
    };
    if let Some((cmd, what)) = quick {
        let mut q = Instruction::new(cmd, what);
        if matches!(cmd, "hadd" | "delh" | "adpinfo" | "adpaxes selected")
            && !s.selection.is_empty()
        {
            q.sites = selected(s)?
        }
        if cmd == "anis nonh" {
            q.sites = targets(s, "非氢")?
        }
        return Ok(Some(q));
    }

    if let Some(c) = captures!(
        r"(?i)^(?:先)?(?:使用|用)?(AriadnePro|Pro|Rust|SHELXL|AriadneDo|Do)?精修([0-9]*)(?:轮|步|次)?[，,、。]?(?:后|然后)?(?:更新|采用)(?:建议)?权重[，,、。]?(?:后|然后)?再精修([0-9]*)(?:轮|步|次)?$",
        flat
    ) {
        let engine = match c.get(1).map(|v| v.as_str().to_ascii_lowercase()).as_deref() {
            Some("rust") => "rust ",
            Some("pro" | "ariadnepro") => "ariadne-pro ",
            Some("do" | "ariadnedo") => "ariadne-do ",
            Some("shelxl") => "shelxl ",
            _ => "",
        };
        let first = if c[2].is_empty() {
            12
        } else {
            c[2].parse::<u32>()?
        };
        let last = if c[3].is_empty() {
            first
        } else {
            c[3].parse::<u32>()?
        };
        ensure!(
            (1..=500).contains(&first) && (1..=500).contains(&last),
            "两次精修轮数应在 1 到 500 之间"
        );
        return Ok(Some(Instruction::new(
            format!("workflow refine {engine}{first} >> updatewght >> refine {engine}{last}"),
            "在副本中精修、更新权重并再次精修",
        )));
    }
    if let Some(c) = captures!(
        r"(?i)^(?:使用|用)?(AriadnePro|Pro|Rust|SHELXL|AriadneDo|Do)?(?:运行|开始|执行)?精修(?:结构)?([0-9]*)(?:轮|步|次|个循环|循环)?$",
        flat
    ) {
        let engine = match c.get(1).map(|q| q.as_str().to_ascii_lowercase()).as_deref() {
            Some("pro" | "ariadnepro") => "ariadne-pro ",
            Some("do" | "ariadnedo") => "ariadne-do ",
            Some("rust") => "rust ",
            Some("shelxl") => "shelxl ",
            _ => "",
        };
        let n = if c[2].is_empty() {
            12
        } else {
            c[2].parse::<u32>()?
        };
        ensure!(n <= 500, "精修轮数应在 0 到 500 之间");
        if n == 0 {
            return Ok(Some(Instruction::new(
                format!("refine {engine}0"),
                "只评估当前模型的拟合和差值密度",
            )));
        }
        return Ok(Some(Instruction::new(
            format!("refine {engine}{n}"),
            format!("提交 {n} 轮精修"),
        )));
    }
    if let Some(c) = captures!(
        r"^(?:显示|切换到|切换为)?(?:([0-9.]+)%?的?)?(?:热椭球|椭球)(?:概率)?(?:设为|改为|调到|为|=)?([0-9.]*)%?$",
        flat
    ) {
        ensure!(c.get(1).is_none() || c[2].is_empty(), "请给出一个概率值");
        let p = if let Some(k) = c.get(1) {
            number(k.as_str())?
        } else if !c[2].is_empty() {
            number(&c[2])?
        } else {
            s.view.ellipsoid
        };
        ensure!((1.0..=99.99).contains(&p), "概率范围为 1 到 99.99%");
        return Ok(Some(Instruction::new(
            format!("style auto {p}"),
            "显示热椭球",
        )));
    }
    if let Some(c) = captures!(
        r"^(?:记录|保存|保留)\s*(.+?)\s*(距离|键长|夹角|键角|扭转角|二面角)(?:\s*(?:为|命名为)\s*(\S+))?$",
        &x
    ) {
        let names = distance_atoms(s, c[1].trim_end_matches('的').trim_end_matches("之间"))?;
        let n = match &c[2] {
            "距离" | "键长" => 2,
            "夹角" | "键角" => 3,
            _ => 4,
        };
        ensure!(names.len() == n, "{}需要 {n} 个位点", &c[2]);
        let name = c.get(3).map_or("-", |v| v.as_str());
        ensure!(
            name == "-" || crate::measure::valid_name(name),
            "记录名无效"
        );
        return Ok(Some(
            Instruction::new(format!("calcvars add {name}"), format!("保存{}", &c[2]))
                .targets(names),
        ));
    }
    if let Some(c) = captures!(
        r"^(?:限制|约束|设置)?(.*?)\s*的?\s*(键长|距离|键距|键角|角度|二面角|扭转角)\s*(?:约束|限制|固定|设置|设|改|调)?(?:在|为|到|成|=|:)?\s*([0-9.+-].+|[0-9])$",
        &x
    ) {
        let names = c[1]
            .trim()
            .trim_end_matches('的')
            .trim()
            .trim_end_matches("之间")
            .trim();
        let instruction = if matches!(
            names,
            "" | "选中"
                | "选区"
                | "所选"
                | "选中原子"
                | "选中的原子"
                | "所选原子"
                | "选中的两个原子"
                | "所选位点"
        ) {
            selection_restraint(s, &c[3], &c[2])?
        } else {
            restraint(s, names, &c[2], &c[3])?
        };
        return Ok(Some(instruction));
    }
    if let Some(c) = captures!(
        r"^([^,]+-[^,]+)(?:,|=)([^,]+-[^,]+?)(?:的)?(?:两条)?(?:键长)?(?:相同|相等|等长)$",
        flat
    ) {
        return Ok(Some(equal_bonds(s, &c[1], &c[2])?));
    }
    if let Some(c) = captures!(
        r"(?i)^(.*?)\s*的?\s*(占位因子|占有因子|占有率|占位率|占位|元素|名称|热参数|位移参数|残基|无序组|Ueq|Uiso|U[123][123]|xyz|[xyz]|坐标|PART|RESI|occ)\s*(?:固定为|设置为|设置成|设为|改为|改成|调到|为|=|:)\s*(.+)$",
        &x
    ) {
        return Ok(Some(assign(s, &c[1], &c[2], &c[3])?));
    }
    if let Some(c) = captures!(
        r"(?i)^(固定|锁定|冻结|释放|解锁|放开|松开)\s*(.*?)\s*的?\s*([xyz]坐标|分数坐标|原子坐标|位置参数|坐标|位置|xyz|[xyz]|Uiso|Ueq|ADP|U|占有因子|占位因子|占有率|占位率|占位|occ|occu|sof|温度因子|原子位移参数|位移参数|热运动|位移|热参数)$",
        &x
    ) {
        return Ok(Some(lock(s, &c[1], &c[2], &c[3])?));
    }
    if let Some(c) = captures!(
        r"(?i)^(.*?)\s*的?\s*(坐标|位置|xyz|[xyz]|Ueq|Uiso|ADP|U|热参数|位移参数|占位率|占位|occ)\s*(?:设为)?(固定|锁定|冻结|释放|解锁|放开)$",
        &x
    ) {
        return Ok(Some(lock(s, &c[3], &c[1], &c[2])?));
    }
    if let Some(c) = captures!(
        r"(?i)^(.*?)\s*(?:旋转共享|旋转共用|共享旋转后的?|共用旋转后的?)\s*(?:ADP|Uij|热椭球|位移参数|热参数)\s*(?:并\s*(精修尺度))?$",
        &x
    ) {
        let names = targets(s, &c[1])?;
        ensure!(
            names.iter().collect::<BTreeSet<_>>().len() >= 2,
            "至少需要两个不同的位点"
        );
        let scale = c.get(2).is_some();
        ensure!(!scale || names.len() == 2, "联合精修尺度需要两个位点");
        return Ok(Some(
            Instruction::new(
                if scale { "radp -s" } else { "radp" },
                "以第一个位点的 ADP 为参照并按方向旋转",
            )
            .targets(names),
        ));
    }
    if let Some(c) = captures!(
        r"(?i)^(.*?)\s*(?:共用|共享|使用相同的?|共用同一组|共享同一组)\s*(ADP|Uij|位移参数|热参数|坐标|位置|xyz|占位变量|占位)$",
        &x
    ) {
        let names = targets(s, &c[1])?;
        ensure!(
            names.iter().collect::<BTreeSet<_>>().len() >= 2,
            "至少需要两个不同的位点"
        );
        let (cmd, what) = match c[2].to_ascii_lowercase().as_str() {
            "坐标" | "位置" | "xyz" => ("EXYZ", "使用第一个位点的坐标"),
            "占位变量" | "占位" => bail!("请明确指定互补占位或独立占位"),
            _ => ("EADP", "使用第一个位点的 ADP"),
        };
        return Ok(Some(Instruction::new(cmd, what).targets(names)));
    }
    if let Some(c) = captures!(
        r"^(.*?)(?:的)?(?:占位互补|设为互补占位|互补占位)(?:从|=|初值)?([0-9.%]*)$",
        flat
    ) {
        let names = targets(s, &c[1])?;
        ensure!(
            names.len() == 2 && names[0] != names[1],
            "互补占位需要两个不同的位点"
        );
        let f = if c[2].is_empty() {
            0.5
        } else if let Some(v) = c[2].strip_suffix('%') {
            number(v)? / 100.
        } else {
            number(&c[2])?
        };
        ensure!(f > 0. && f < 1., "初值应在 0 和 1 之间");
        return Ok(Some(
            Instruction::new(format!("fvar {f}"), "关联互补占位").targets(names),
        ));
    }
    if let Some(c) = captures!(
        r"^(.*?)\s*(?:设置为|设为|改成|改为|转为|转换成|采用|进行)?\s*(各向异性|各向同性)(?:精修|位移参数)?$",
        &x
    ) {
        let cmd = if &c[2] == "各向异性" {
            "anis"
        } else {
            "isot"
        };
        let names = if c[1].trim().is_empty() && s.selection.is_empty() {
            targets(s, "非氢")?
        } else {
            targets(s, &c[1])?
        };
        return Ok(Some(
            Instruction::new(cmd, format!("设为{}", &c[2])).targets(names),
        ));
    }
    if let Some(c) = captures!(
        r"(?i)^(?:对)?(.*?)\s*(?:添加|施加|加上|设为|应用)?\s*(SIMU|DELU|RIGU|ISOR|FLAT|EADP|EXYZ|共面|近似各向同性|刚性键)(?:约束|限制)?$",
        &x
    ) {
        let kind = match &c[2] {
            "共面" => "FLAT",
            "近似各向同性" => "ISOR",
            "刚性键" => "DELU",
            q => q,
        }
        .to_ascii_uppercase();
        return Ok(Some(
            Instruction::new(&kind, format!("应用 {kind}")).targets(targets(s, &c[1])?),
        ));
    }
    if let Some(c) = captures!(r"^(?:为)?(.+?)\s*(?:自动)?(?:补氢|补全氢原子|加氢)$", &x)
    {
        return Ok(Some(
            Instruction::new("hadd", "为指定位点补氢").targets(targets(s, &c[1])?),
        ));
    }
    if let Some(c) = captures!(
        r"^(选择|选中|隐藏|显示|隔离|测量|查看|连接|断开|重命名|拆分)\s*(.+)$",
        &x
    ) {
        let (cmd, name) = match &c[1] {
            "选择" | "选中" => ("sel", &c[2]),
            "隐藏" => ("hide", &c[2]),
            "显示" => ("show", &c[2]),
            "隔离" => ("isolate", &c[2]),
            "测量" => (
                "measure",
                c[2].trim_end_matches("距离")
                    .trim_end_matches("键长")
                    .trim_end_matches("夹角"),
            ),
            "查看" => (
                "adpinfo",
                c[2].trim_end_matches("位移参数")
                    .trim_end_matches("热参数")
                    .trim_end_matches("ADP"),
            ),
            "连接" => ("addbond", &c[2]),
            "断开" => ("delbond", &c[2]),
            "拆分" => ("split", &c[2]),
            _ => {
                let (a, b) = c[2].split_once('为').context("重命名 C1 为 C2")?;
                return Ok(Some(assign(s, a, "名称", b)?));
            }
        };
        let names = if matches!(cmd, "measure" | "addbond" | "delbond") {
            distance_atoms(s, name)?
        } else {
            targets(s, name)?
        };
        return Ok(Some(Instruction::new(cmd, &c[1]).targets(names)));
    }
    bail!("未能解析这句话。可输入“固定 Co 的坐标”、C1.occ=0.6 或直接输入 SHELX 指令")
}

/// SHELXL marks a continuation with a terminal equals sign.
pub fn logical(line: &str) -> std::borrow::Cow<'_, str> {
    static FOLD: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"=[ \t]*(?:![^\r\n]*)?\r?\n[ \t]*").unwrap());
    if line.contains('\n') && line.contains('=') {
        FOLD.replace_all(line, " ")
    } else {
        line.into()
    }
}
pub(super) fn clean_card(line: &str) -> &str {
    if !line.contains('!') {
        return line;
    }
    let key = io::shelx::key(line);
    if key == "REM" || !io::shelx::CARDS.split_whitespace().any(|k| k == key) {
        return line;
    }
    for (i, _) in line.match_indices('!') {
        if !line[..i].ends_with('$') {
            return line[..i].trim_end();
        }
    }
    line
}
/// A pair of arrows inside a quoted filename or a JSON string is data.
pub(super) fn delimiter(line: &str) -> Option<usize> {
    if !line.contains(">>") {
        return None;
    }
    let mut quote = None;
    let mut start = true;
    let mut escape = false;
    for (i, c) in line.char_indices() {
        if escape {
            escape = false;
            continue;
        }
        if let Some(q) = quote {
            if c == '\\' && q == '"' {
                escape = true
            } else if q == c {
                quote = None
            }
        } else if c == '"' || start && c == '\'' {
            quote = Some(c)
        } else if c == '>' && line[i..].starts_with(">>") {
            return Some(i);
        }
        start = c.is_whitespace() || matches!(c, '(' | ',');
    }
    None
}
/// Split physical lines first. A SHELX inline comment ends at the newline, even if it contains >>.
pub(super) fn parts(line: &str) -> Vec<&str> {
    let mut out = vec![];
    for mut row in line.lines() {
        loop {
            let text = row.trim();
            if text.starts_with("//") {
                break;
            }
            let plain = clean_card(text);
            if let Some(i) = delimiter(plain) {
                if !plain[..i].trim().is_empty() {
                    out.push(plain[..i].trim())
                }
                row = &text[i + 2..];
            } else {
                if !plain.is_empty() {
                    out.push(plain)
                }
                break;
            }
        }
    }
    out
}
fn literal(s: &State, x: &str) -> Instruction {
    let head = io::shelx::key(x);
    let sites = x
        .split_whitespace()
        .skip(1)
        .filter_map(|t| {
            let label = t
                .split(['@'])
                .next()
                .unwrap_or_default()
                .split("_$")
                .next()
                .unwrap_or_default();
            atom_id(&s.model, label)
                .ok()
                .map(|i| s.model.atoms[i].key())
        })
        .collect();
    let syntax = if io::shelx::CARDS.split_whitespace().any(|v| v == head) {
        "SHELX"
    } else {
        "命令"
    };
    Instruction {
        command: x.to_owned(),
        action: head,
        syntax,
        sites,
    }
}
fn delta(a: &[String], b: &[String]) -> Vec<String> {
    a.iter().filter(|x| !b.contains(x)).cloned().collect()
}
/// Preview editing commands without changing the user's history, selection, data or job queue.
pub fn interpret(session: &Session, line: &str) -> Result<Value> {
    let line = logical(line);
    let pieces = if line
        .split_whitespace()
        .next()
        .is_some_and(|w| w.eq_ignore_ascii_case("workflow"))
    {
        vec![line.trim()]
    } else {
        parts(&line)
    };
    ensure!(
        !pieces.is_empty() && pieces.len() <= 100 && line.len() < 100_000,
        "请输入 1 到 100 步操作"
    );
    let mut temp = Session::new(&session.name, session.state.model.clone(), None);
    temp.state = session.state.clone();
    temp.gui = session.gui;
    let mut steps = vec![];
    let mut deferred = false;
    for (i, item) in pieces.iter().enumerate() {
        let item = clean_card(item);
        let entry = parse(&temp.state, item)?.unwrap_or_else(|| literal(&temp.state, item));
        let cmd = entry
            .command
            .split_whitespace()
            .next()
            .unwrap_or_default()
            .to_ascii_lowercase();
        let head = io::shelx::key(&cmd);
        let fast = matches!(
            cmd.as_str(),
            "sel"
                | "select"
                | "updatewght"
                | "isot"
                | "iso"
                | "anis"
                | "aniso"
                | "fvar"
                | "setval"
                | "bondorder"
                | "part"
                | "resi"
                | "bind"
                | "conn"
                | "dist"
                | "angle"
                | "torsion"
                | "fix"
                | "free"
                | "occu"
                | "occupancy"
                | "uiso"
                | "element"
                | "name"
                | "xyz"
                | "move"
                | "hide"
                | "show"
                | "labels"
                | "cell"
                | "h"
                | "q"
                | "style"
                | "adpaxes"
                | "adprings"
                | "isolate"
                | "restrain"
                | "constrain"
                | "split"
                | "clean"
                | "delh"
                | "fixunit"
                | "addbond"
                | "delbond"
                | "refine"
                | "solve"
                | "autosolve"
                | "addins"
                | "delins"
                | "omit"
                | "unomit"
                | "measure"
                | "calcvars"
                | "adpinfo"
                | "setcharge"
        ) || io::shelx::CARDS.split_whitespace().any(|k| k == head);
        if fast && !temp.state.macros.contains_key(&cmd) && !temp.state.aliases.contains_key(&cmd) {
            let collection = crate::quality::Collection::snapshot(&temp.state);
            let a = commands::execute(&mut temp, &entry.command, 1)?;
            if a.edit {
                temp.invalidate(&a, collection)?;
                temp.revision += 1;
            }
            if matches!(a.kind.as_str(), "engine" | "open" | "export" | "panel") {
                ensure!(i + 1 == pieces.len(), "请把计算或文件操作放到最后一步");
                deferred = true;
            }
        } else {
            ensure!(i + 1 == pieces.len(), "请把耗时操作放到最后一步或单独运行");
            deferred = true;
        }
        steps.push(entry);
    }
    if temp.revision != 1 {
        temp.state.validate()?
    }
    let original = &session.state.model;
    let new = &temp.state.model;
    let add = delta(&new.cards, &original.cards);
    let remove = delta(&original.cards, &new.cards);
    let mut seen = BTreeSet::new();
    let mut sites = steps
        .iter()
        .flat_map(|e| e.sites.clone())
        .filter(|v| seen.insert(v.clone()))
        .collect::<Vec<_>>();
    for line in add.iter().chain(&remove) {
        for name in literal(&temp.state, line).sites {
            if seen.insert(name.clone()) {
                sites.push(name)
            }
        }
    }
    let mut changed = vec![];
    if temp.revision != 1 {
        let rows = original
            .atoms
            .iter()
            .map(|a| (a.key(), a))
            .collect::<BTreeMap<_, _>>();
        for a in &new.atoms {
            let key = a.key();
            if !rows.get(&key).is_some_and(|b| json!(a) == json!(b)) {
                if seen.insert(key.clone()) {
                    sites.push(key.clone())
                }
                changed.push(key);
            }
        }
        let names = new.atoms.iter().map(Atom::key).collect::<BTreeSet<_>>();
        for key in rows.keys().filter(|key| !names.contains(*key)) {
            if seen.insert(key.clone()) {
                sites.push(key.clone())
            }
            changed.push(key.clone());
        }
    }
    let command = steps
        .iter()
        .map(|q| q.command.as_str())
        .collect::<Vec<_>>()
        .join(" >> ");
    Ok(
        json!({"command":command,"steps":steps,"sites":sites,"changed":changed,"added":add,"removed":remove,
        "deferred":deferred,"selection":temp.state.key_list(&temp.state.selection),"revision":session.revision}),
    )
}
