use super::{
    select::{ids, image_op, required},
    *,
};
use crate::geometry::*;
fn on(value: bool, arg: &str) -> Result<bool> {
    Ok(match arg.to_ascii_lowercase().as_str() {
        "" | "toggle" => !value,
        "1" | "on" | "true" | "yes" | "show" => true,
        "0" | "off" | "false" | "no" | "hide" => false,
        _ => bail!("使用 on 或 off"),
    })
}
pub(super) fn color(s: &str) -> Result<String> {
    if matches!(
        s,
        "white" | "black" | "gray" | "red" | "green" | "blue" | "orange" | "yellow"
    ) {
        return Ok(s.into());
    }
    let s = s.trim_start_matches('#').trim_start_matches("0x");
    ensure!(
        (s.len() == 6 || s.len() == 3) && s.chars().all(|c| c.is_ascii_hexdigit()),
        "使用 #RRGGBB 格式的颜色"
    );
    Ok(format!("#{s}"))
}
fn axis(t: &str) -> Result<V> {
    match t.to_ascii_lowercase().as_str() {
        "1" | "a" | "x" => Ok(V::x()),
        "2" | "b" | "y" => Ok(V::y()),
        "3" | "c" | "z" => Ok(V::z()),
        q if q.len() == 3 && q.chars().all(|x| x.is_ascii_digit()) => {
            Ok(V::from_fn(|i, _| (q.as_bytes()[i] - 48) as f64))
        }
        q if q.contains(',') => vector(&q.split(',').collect::<Vec<_>>()),
        _ => bail!("请使用 a、b、c 或三个方向指数"),
    }
}
pub fn run(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    let arg = t.first().copied().unwrap_or_default();
    let opt = |k: &str| t.iter().find_map(|x| x.strip_prefix(k));
    let v = &mut s.view;
    match cmd {
        "adpaxes" => {
            ensure!(
                matches!(arg, "selected" | "all" | "off"),
                "adpaxes selected / all / off"
            );
            v.adp_axes = arg.into()
        }
        "adprings" => v.adp_rings = on(v.adp_rings, arg)?,
        "finish" => {
            ensure!(
                matches!(arg, "satin" | "matte" | "gloss" | "flat"),
                "finish satin / matte / gloss / flat"
            );
            v.finish = arg.into()
        }
        "bondcolor" => {
            v.bond_color = if matches!(arg, "split" | "auto") {
                String::new()
            } else {
                color(arg)?
            }
        }
        "cell" => v.cell = on(v.cell, arg)?,
        "hydrogen" | "hydrogens" | "h" => v.hydrogen = on(v.hydrogen, arg)?,
        "q" | "qpeaks" | "peaks" => v.peaks = on(v.peaks, arg)?,
        "hlinks" => v.h_bonds = on(v.h_bonds, arg)?,
        "bonds" => v.show_bonds = on(v.show_bonds, arg)?,
        "axes" | "basis" => v.axes = on(v.axes, arg)?,
        "pers" | "perspective" => v.perspective = on(v.perspective, arg)?,
        "proj" => v.perspective = matches!(arg, "pers" | "perspective" | "1"),
        "stereo" => v.stereo = on(v.stereo, arg)?,
        "poly" | "polyhedra" => v.polyhedra = on(v.polyhedra, arg)?,
        "labels" | "label" => match arg {
            "" => v.labels = if v.labels == "off" { "all" } else { "off" }.into(),
            "on" | "1" | "true" | "all" => v.labels = "all".into(),
            "off" | "0" | "false" => {
                v.labels = "off".into();
                v.named.clear()
            }
            "-f" | "fixed" => v.labels = "fixed".into(),
            "occu" | "part" | "u" | "afix" | "nonh" | "element" | "selection" | "resi" | "peak" => {
                v.labels = arg.to_string()
            }
            _ => {
                let x = required(s, t)?;
                for i in x {
                    if !s.view.named.insert(i) {
                        s.view.named.remove(&i);
                    }
                }
            }
        },
        "hide" | "show" | "isolate" | "maskview" => {
            if cmd == "show" && matches!(arg, "" | "all" | "*") {
                v.hidden.clear();
                v.parts.clear()
            } else {
                let sel = required(s, t)?;
                for &k in &sel {
                    match cmd {
                        "hide" => {
                            s.view.hidden.insert(k);
                        }
                        "show" => {
                            s.view.hidden.remove(&k);
                            if s.model.atoms[k].is_h() {
                                s.view.hydrogen = true
                            }
                            if s.model.atoms[k].is_q() {
                                s.view.peaks = true
                            }
                        }
                        _ => (),
                    }
                }
                if matches!(cmd, "isolate" | "maskview") {
                    s.view.hidden = (0..s.model.atoms.len())
                        .filter(|i| !sel.contains(i))
                        .collect()
                }
            }
        }
        "showp" => {
            v.parts = t
                .iter()
                .filter(|&&x| x != "all")
                .map(|x| x.parse::<i32>())
                .collect::<std::result::Result<_, _>>()?
        }
        "style" | "ads" | "sfil" | "telp" | "sticks" | "lines" | "ball" | "wire" | "ortep"
        | "spacefill" => {
            let (style, rem) = if matches!(cmd, "style" | "ads") {
                (arg, t.get(1..).unwrap_or_default())
            } else {
                (cmd, t)
            };
            let st = match style.to_ascii_lowercase().as_str() {
                "auto" => "auto",
                "ball" | "ballstick" | "sph" | "spheres" | "default" => "ball",
                "sfil" | "spacefill" | "vdw" => "spacefill",
                "sticks" | "stick" => "sticks",
                "lines" | "wire" | "std" => "wire",
                "telp" | "ellipsoid" | "elp" | "ellipsoids" => "ellipsoid",
                "ortep" | "ort" => "ortep",
                _ => bail!("style ball / ellipsoid / ortep / sticks / wire / spacefill"),
            };
            if matches!(st, "auto" | "ellipsoid" | "ortep")
                && let Some(prob) = rem.first().and_then(|x| number(x).ok())
            {
                ensure!((1.0..=99.99).contains(&prob), "概率范围为 1 到 99.99%");
                v.ellipsoid = prob
            }
            if cmd == "ads" && (!rem.is_empty() || !s.selection.is_empty()) {
                let targets = required(s, rem)?;
                for i in targets {
                    s.view.site_style.insert(i, st.into());
                }
            } else {
                v.style = st.into();
                v.site_style.clear()
            }
        }
        "arad" => {
            ensure!(
                matches!(
                    arg,
                    "sfil" | "pers" | "isot" | "isoth" | "bond" | "vdw" | "cov"
                ),
                "arad sfil / isot / bond / vdw"
            );
            v.radius = arg.into()
        }
        "brad" => v.bond_radius = number(arg)?.clamp(0.005, 1.),
        "azoom" => {
            let scale = (number(arg.trim_end_matches('%'))? / 100.).clamp(0.01, 20.);
            if t.len() == 1 && s.selection.is_empty() {
                v.atom_scale = scale
            } else {
                let sel = required(s, &t[1..])?;
                for i in sel {
                    s.view.site_scale.insert(i, scale);
                }
            }
        }
        "qpeakscale" => v.q_scale = number(arg)?.clamp(0.01, 20.),
        "setfont" => v.font = number(t.last().context("setfont 14")?)?.clamp(7., 48.),
        "qual" => {
            v.quality = match arg {
                "low" => 1,
                "medium" => 2,
                "high" => 3,
                _ => arg.parse::<u8>()?.clamp(1, 4),
            }
        }
        "grad" | "bg" | "background" => {
            if arg.is_empty() {
                return Ok(Answer::event("panel", "view"));
            }
            ensure!(t.len() <= 4, "最多四个颜色");
            v.background = t
                .iter()
                .map(|s| color(s))
                .collect::<Result<Vec<_>>>()?
                .join(" ");
        }
        "swapbg" => {
            v.background = if v.background == "#161d1e" {
                "#f0f2f1"
            } else {
                "#161d1e"
            }
            .into()
        }
        "editmaterial" | "color" | "colour" => {
            if t.len() < 2 {
                return Ok(Answer::event("panel", "view"));
            }
            let c = color(t[1])?;
            let key = arg.trim_start_matches('$');
            let target = strict_symbol(key).unwrap_or_else(|_| key.into());
            v.colors.insert(target, c);
        }
        "zoom" => {
            if t.is_empty() {
                return Ok(Answer::data("缩放", v.zoom));
            }
            v.zoom = number(arg)?.clamp(0.01, 100.);
            return Ok(Answer::event("zoom", v.zoom));
        }
        "matr" | "along" | "view" => {
            if t.is_empty() {
                return Ok(Answer::event("direction", ()));
            }
            let data = match t.len() {
                1 => json!({"along":s.model.cell.a*axis(t[0])?}),
                2 => json!({"along":s.model.cell.a*(axis(t[1])?-axis(t[0])?)}),
                3 => json!({"along":s.model.cell.a*vector(t)?}),
                6 => json!({"along":s.model.cell.a*(vector(&t[3..])?-vector(&t[..3])?)}),
                9 => json!({"matrix":values(t)?}),
                _ => bail!("matr 1 / matr 0 1 0 / matr 1 1 0 0 0 1"),
            };
            if data["along"].is_array() {
                ensure!(
                    serde_json::from_value::<V>(data["along"].clone())?.norm() > 1e-8,
                    "方向向量不能为零"
                )
            }
            v.orientation = Some(data.clone());
            return Ok(Answer::event("orient", data));
        }
        "rota" | "rotate" => {
            let (axis, angle) = match t.len() {
                2 => (axis(arg)?, number(t[1])?),
                4 | 5 => (vector(&t[..3])?, number(t[3])?),
                _ => bail!("rota y 30 或 rota 0 0 1 90"),
            };
            ensure!(axis.norm() > 1e-8, "旋转轴不可为零");
            return Ok(Answer::event("rotate", json!({"axis":axis,"angle":angle})));
        }
        "direction" => return Ok(Answer::event("direction", ())),
        "center" | "centre" | "focus" | "fitview" => {
            if !t.is_empty() {
                s.set_selection(required(s, t)?)
            }
            return Ok(Answer::event("frame", cmd != "fitview"));
        }
        "asu" | "trim" => {
            v.packing = Default::default();
            s.picked.clear()
        }
        "pack" | "grow" | "shell" => {
            let mut p = Packing::default();
            let nums = t.iter().map_while(|s| number(s).ok()).collect::<Vec<_>>();
            let mut skip = nums.len();
            if cmd == "pack" {
                p.mode = "pack".into();
                p.bounds = match nums.len() {
                    6 => nums.as_slice().try_into().unwrap(),
                    2 => [nums[0], nums[1], nums[0], nums[1], nums[0], nums[1]],
                    1 => {
                        p.mode = "shell".into();
                        p.radius = nums[0];
                        p.bounds
                    }
                    0 if arg.eq_ignore_ascii_case("wbox") => {
                        skip = 1;
                        let c = select::positions(s, &[])?;
                        let mut b = [0.; 6];
                        for j in 0..3 {
                            b[j * 2] = c
                                .iter()
                                .map(|x| (s.model.cell.inv * x)[j])
                                .fold(f64::INFINITY, f64::min)
                                - 0.05;
                            b[j * 2 + 1] = c
                                .iter()
                                .map(|x| (s.model.cell.inv * x)[j])
                                .fold(f64::NEG_INFINITY, f64::max)
                                + 0.05
                        }
                        b
                    }
                    0 => {
                        if arg.eq_ignore_ascii_case("cell") {
                            skip = 1
                        }
                        p.bounds
                    }
                    _ => bail!("pack 0 1 或 pack xmin xmax ymin ymax zmin zmax"),
                };
                p.complete = t.contains(&"-c") || t.contains(&"-a");
                p.layers = if p.complete { 4 } else { 1 };
                s.view.cell = true;
            } else if cmd == "shell" || t.contains(&"-s") || opt("-r=").is_some() {
                p.mode = "shell".into();
                p.radius = if let Some(k) = opt("-r=") {
                    number(k)?
                } else {
                    nums.first().copied().unwrap_or(3.5)
                };
            } else {
                p.mode = "grow".into();
                p.layers = nums.first().map(|x| *x as usize).unwrap_or_else(|| {
                    if s.view.packing.mode == "grow" {
                        (s.view.packing.layers + 1).min(20)
                    } else {
                        1
                    }
                });
                if args_contains(t, "-w") {
                    p.mode = "cell".into();
                    p.complete = true
                }
            }
            let names = t[skip..]
                .iter()
                .copied()
                .filter(|s| !s.starts_with('-'))
                .collect::<Vec<_>>();
            p.chosen = if names.is_empty() && cmd == "pack" && p.mode != "shell" {
                vec![]
            } else {
                ids(s, &names)?
            };
            s.view.packing = p;
            s.picked.clear();
        }
        "sgen" => {
            ensure!(!arg.is_empty(), "sgen 2_555 [原子] 或 sgen -x,-y,-z");
            let op = image_op(&s.model, arg)?;
            let sel = ids(s, &t[1..])?;
            s.view.packing.chosen = sel;
            s.view.packing.extra.push(op.xyz());
        }
        "mode" => {
            let choices = [
                "select", "edit", "off", "name", "kill", "split", "grow", "occu", "pack", "fix",
                "fixu", "fixxyz", "fit", "measure", "move", "hadd", "part", "hide", "draw",
                "addbond", "delbond",
            ];
            let q = arg.to_ascii_lowercase();
            ensure!(
                choices.contains(&q.as_str()),
                "可用模式 {}",
                choices.join(" / ")
            );
            if q == "fit" {
                ensure!(t.len() <= 2, "mode fit [-s=原组比例]");
                if let Some(option) = t.get(1).filter(|&&v| v != "-s") {
                    let x = number(
                        option
                            .strip_prefix("-s=")
                            .context("mode fit [-s=原组比例]")?,
                    )?;
                    ensure!(x > 0. && x < 1., "原组比例应在 0 与 1 之间");
                }
            }
            v.mode = if q == "off" {
                "select".into()
            } else {
                std::iter::once(q.as_str())
                    .chain(t[1..].iter().copied())
                    .collect::<Vec<_>>()
                    .join(" ")
            };
        }
        "clear" => {
            v.lines.clear();
            v.tools.clear();
            s.selection.clear();
            s.picked.clear();
            v.h_bonds = false;
        }
        "reset" | "default" => {
            s.view = View::default();
            s.set_selection(vec![]);
            return Ok(Answer::event("frame", false));
        }
        _ => bail!("未知视图操作 {cmd}"),
    }
    Ok(Answer::say("视图已更新"))
}
fn args_contains(t: &[&str], x: &str) -> bool {
    t.iter().any(|s| s.eq_ignore_ascii_case(x))
}
