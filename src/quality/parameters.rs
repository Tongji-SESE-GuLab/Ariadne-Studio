//! Reproducible global parameters and the final accepted independent step.
//! Physical coefficients and optimizer coordinates have different units.
//! In particular, a log intensity scale increment is not a change in OSF.
use crate::{
    crystal::{Model, number},
    io::{cif, shelx},
    weighting,
};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::sync::Arc;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Term {
    pub name: String,
    pub value: f64,
    pub su: Option<f64>,
    pub state: String,
    pub source: String,
    pub line: Option<usize>,
    pub shift_su: Option<f64>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Shift {
    pub name: String,
    pub delta: f64,
    pub su: f64,
    pub shift_su: f64,
}
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct Report {
    pub terms: Vec<Term>,
    pub weighting: Option<String>,
    pub suggested: Option<String>,
    pub weighting_details: Option<String>,
    pub extinction_method: Option<String>,
    pub absolute_details: Option<String>,
    pub quotients: Option<usize>,
    pub twin: Option<String>,
    pub covariance_scaling: Option<String>,
    pub jacobian_condition: Option<f64>,
    pub scaled_jacobian_condition: Option<f64>,
    pub final_weight_relative_change: Option<f64>,
    pub correlations: Vec<(String, String, f64)>,
    pub shifts: Vec<Shift>,
}
type Saved = Option<Arc<Report>>;
fn positive(x: f64) -> Option<f64> {
    (x > 0. && x.is_finite()).then_some(x)
}
fn val(v: &Value) -> Option<f64> {
    v.as_f64().and_then(positive)
}
fn some(s: &str) -> Option<String> {
    (!s.is_empty()).then(|| s.to_owned())
}

impl Report {
    fn save(self) -> Saved {
        if self.terms.is_empty()
            && self.weighting.is_none()
            && self.suggested.is_none()
            && self.weighting_details.is_none()
            && self.extinction_method.is_none()
            && self.absolute_details.is_none()
            && self.twin.is_none()
            && self.shifts.is_empty()
            && self.correlations.is_empty()
        {
            return None;
        }
        Some(Arc::new(self))
    }
    fn put(&mut self, name: &str, value: f64, su: Option<f64>, state: &str, source: &str) {
        if !value.is_finite() {
            return;
        }
        let item = Term {
            name: name.into(),
            value,
            su: su.and_then(positive),
            state: state.into(),
            source: source.into(),
            line: None,
            shift_su: None,
        };
        if let Some(old) = self.terms.iter_mut().find(|q| q.name == name) {
            *old = item
        } else {
            self.terms.push(item)
        }
    }
    pub fn find(&self, name: &str) -> Option<&Term> {
        self.terms.iter().find(|t| t.name == name)
    }
    fn reported(&mut self, name: &str, text: &str, source: &str) {
        if let Ok(x) = number(text) {
            self.put(name, x, positive(cif::su(text)), "reported", source)
        }
    }
    fn amplitude(&mut self, osf: f64, su: Option<f64>, state: &str, source: &str) {
        self.put("OSF", osf, su, state, source);
        self.put(
            "k",
            osf * osf,
            su.map(|u| 2. * osf.abs() * u),
            "derived",
            source,
        );
    }
    fn intensity(&mut self, k: f64, su: Option<f64>, state: &str, source: &str) {
        if let Some(x) = positive(k) {
            self.put(
                "OSF",
                x.sqrt(),
                su.map(|u| u / (2. * x.sqrt())),
                "derived",
                source,
            );
            self.put("k", x, su, state, source)
        }
    }
    fn domain_complement(&mut self) {
        let basf = self
            .terms
            .iter()
            .filter(|t| t.name.starts_with("BASF"))
            .collect::<Vec<_>>();
        if let Some(first) = basf.first() {
            let v = 1. - basf.iter().map(|q| q.value).sum::<f64>();
            // Only the two-domain complement shares BASF1's standard uncertainty.
            let su = if basf.len() == 1 { first.su } else { None };
            let source = first.source.clone();
            self.put("DOMAIN1", v, su, "derived", &source);
        }
    }
    fn cards(m: &Model, osf: bool, source: &str) -> Self {
        let mut out = Self::default();
        if osf && let Some(&v) = m.fvar.first() {
            out.amplitude(v, None, "model", source)
        }
        for (i, &v) in m.fvar.iter().enumerate().skip(1) {
            out.put(&format!("FVAR{}", i + 1), v, None, "model", source);
        }
        for line in &m.cards {
            let key = shelx::key(line);
            let mut args = line.split_whitespace().skip(1);
            match key.as_str() {
                "EXTI" => out.reported("EXTI", args.next().unwrap_or(""), source),
                "SWAT" => {
                    for name in ["SWAT.g", "SWAT.U"] {
                        out.reported(name, args.next().unwrap_or(""), source)
                    }
                }
                "BASF" => {
                    for (i, arg) in args.enumerate() {
                        out.reported(&format!("BASF{}", i + 1), arg, source)
                    }
                }
                "TWIN" => out.twin = Some(line.trim().into()),
                "WGHT" => {
                    out.weighting = Some(line.split_whitespace().collect::<Vec<_>>().join(" "))
                }
                _ => (),
            }
        }
        for t in &mut out.terms {
            if t.state == "reported" {
                t.state = "model".into()
            }
        }
        out.domain_complement();
        out.suggested =
            weighting::proposed(m).map(|s| s.split_whitespace().collect::<Vec<_>>().join(" "));
        if let Some(v) = &m.metrics.flack {
            out.reported("Flack", v, source)
        }
        out
    }
}

pub fn from_shelx(m: &Model, osf: bool) -> Saved {
    Report::cards(m, osf, "SHELX").save()
}

pub fn from_cif(b: &cif::Block) -> Saved {
    let mut out = Report {
        weighting_details: some(b.val(&["refine_ls_weighting_details"])),
        extinction_method: some(b.val(&["refine_ls_extinction_method"])),
        absolute_details: some(b.val(&["refine_ls_abs_structure_details"])),
        ..Default::default()
    };
    out.reported("Flack", b.val(&["refine_ls_abs_structure_flack"]), "CIF");
    out.reported("EXTI", b.val(&["refine_ls_extinction_coef"]), "CIF");
    out.save()
}

pub fn supplement(a: &Saved, b: &Saved) -> Saved {
    let (Some(current), Some(other)) = (a, b) else {
        return a.clone().or_else(|| b.clone());
    };
    let mut r = current.as_ref().clone();
    for t in &other.terms {
        if let Some(old) = r.terms.iter_mut().find(|v| v.name == t.name) {
            if old.state == "model" && t.state == "reported" && t.su.is_some()
                || t.name == "Flack" && t.source == "CIF"
            {
                *old = t.clone()
            }
        } else {
            r.terms.push(t.clone())
        }
    }
    macro_rules! fill{($($name:ident),+)=>{$(if r.$name.is_none(){r.$name=other.$name.clone()})+}}
    fill!(
        weighting,
        suggested,
        weighting_details,
        extinction_method,
        absolute_details,
        quotients,
        twin,
        covariance_scaling,
        jacobian_condition,
        scaled_jacobian_condition,
        final_weight_relative_change
    );
    if r.correlations.is_empty() {
        r.correlations = other.correlations.clone()
    }
    if r.shifts.is_empty() {
        r.shifts = other.shifts.clone()
    }
    r.save()
}

pub fn from_listing(m: &Model, log: &Value) -> Saved {
    let mut r = Report::cards(m, false, "SHELX");
    let source = "SHELXL · LST";
    for g in log["globals"].as_array().into_iter().flatten() {
        let Some(v) = g["value"].as_f64() else {
            continue;
        };
        let su = val(&g["su"]);
        let key = g["name"].as_str().unwrap_or_default().to_uppercase();
        let (key, index) = key.split_once('_').unwrap_or((&key, ""));
        let name = match key {
            "OSF" => {
                r.amplitude(v, su, "reported", source);
                "OSF".into()
            }
            "SWAT" => {
                if matches!(index, "2" | "U") {
                    "SWAT.U".into()
                } else {
                    "SWAT.g".into()
                }
            }
            "BASF" if index.is_empty() => "BASF1".into(),
            _ => format!("{key}{index}"),
        };
        r.put(&name, v, su, "reported", source);
        if let Some(t) = r.terms.iter_mut().find(|t| t.name == name) {
            t.line = super::count(&g["line"]);
            t.shift_su = g["shift_esd"].as_f64();
        }
    }
    r.domain_complement();
    if let Some(x) = log["params"]["flack"].as_str() {
        r.reported("FlackClassical", x, source)
    }
    if let Some(x) = log["params"]["parson"].as_str() {
        r.reported("Parsons", x, source)
    }
    r.quotients = super::count(&log["params"]["quotients"]);
    if let Some(items) = log["correlations"].as_array() {
        for item in items {
            if let (Some(a), Some(b), Some(x)) =
                (item[0].as_str(), item[1].as_str(), item[2].as_f64())
            {
                r.correlations.push((a.into(), b.into(), x))
            }
        }
    }
    supplement(&r.save(), &m.metrics.fit_parameters)
}

pub fn evaluation(m: &Model, k: f64, source: &str) -> Saved {
    let mut r = Report::cards(m, false, "SHELX");
    r.intensity(k, None, "evaluation", source);
    if let Ok(s) = weighting::Scheme::active(m) {
        r.weighting = Some(s.card())
    }
    r.save()
}

pub fn from_fit(m: &Model, d: &Value, source: &str) -> Saved {
    let metrics = &d["metrics"];
    let mut r = Report::cards(m, false, "SHELX");
    let valid = metrics["identifiable"] != false && d["identifiable"] != false;
    let evaluation = d["status"] == "evaluation";
    let state = if evaluation {
        "evaluation"
    } else if !valid {
        "unidentifiable"
    } else {
        "fitted"
    };
    let sigma = |v: &Value| if valid && !evaluation { val(v) } else { None };
    if let Some(k) = d["scale"].as_f64() {
        r.intensity(
            k,
            sigma(&d["standard_uncertainties"]["intensity_scale"]),
            state,
            source,
        );
    }
    if let Some(row) = metrics["weighting"].as_array() {
        let args = row.iter().filter_map(Value::as_f64).collect::<Vec<_>>();
        if args.len() == row.len()
            && let Ok(s) = weighting::Scheme::from_slice(&args)
        {
            r.weighting = Some(s.card())
        }
    } else if source == "Ariadne Pro"
        && let Ok(s) = weighting::Scheme::active(m)
    {
        r.weighting = Some(s.card())
    }
    for t in &mut r.terms {
        if !(t.name.starts_with("FVAR") || matches!(t.name.as_str(), "EXTI" | "SWAT.g" | "SWAT.U"))
        {
            continue;
        }
        let k = &t.name;
        let corr = &d["corrections"];
        if let Some(value) = corr["parameters"][k].as_f64() {
            t.value = value;
            t.su = sigma(&corr["standard_uncertainties"][k]);
            t.state = if corr["fit"] == false { "fixed" } else { state }.into();
            t.source = source.into();
        } else if d["standard_uncertainties"].get(k).is_some() {
            t.su = sigma(&d["standard_uncertainties"][k]);
            t.state = state.into();
            t.source = source.into();
        }
    }
    for var in d["shelx_variables"].as_array().into_iter().flatten() {
        if let (Some(n), Some(v)) = (super::count(&var["number"]), var["value"].as_f64()) {
            r.put(&format!("FVAR{n}"), v, sigma(&var["su"]), state, source);
        }
    }
    let domains = d["domain_fractions"]
        .as_array()
        .or_else(|| d["twin_fractions"].as_array());
    if let Some(values) = domains.filter(|v| v.len() > 1) {
        r.terms
            .retain(|t| !t.name.starts_with("BASF") && t.name != "DOMAIN1");
        for (i, v) in values.iter().enumerate() {
            let Some(value) = v.as_f64() else { continue };
            let su = sigma(&d["domain_fraction_standard_uncertainties"][i])
                .or_else(|| sigma(&d["standard_uncertainties"][format!("twin_fraction[{i}]")]));
            let status = if evaluation {
                "evaluation"
            } else if !valid {
                "unidentifiable"
            } else {
                d["domain_fraction_status"][i]
                    .as_str()
                    .unwrap_or_else(|| if su.is_some() { "estimable" } else { "fixed" })
            };
            let name = if i == 0 {
                "DOMAIN1".into()
            } else {
                format!("BASF{i}")
            };
            r.put(
                &name,
                value,
                su.filter(|_| matches!(status, "estimable" | "fitted")),
                status,
                source,
            );
        }
    }
    r.covariance_scaling = metrics["covariance_scaling"].as_str().and_then(some);
    r.jacobian_condition = metrics["jacobian_condition"].as_f64();
    r.scaled_jacobian_condition = metrics["scaled_jacobian_condition"].as_f64();
    r.final_weight_relative_change = metrics["final_weight_relative_change"].as_f64();
    let names = &d["parameter_names"];
    if valid && !evaluation {
        for pair in d["correlations"].as_array().into_iter().flatten() {
            let (Some(i), Some(j), Some(rho)) = (
                super::count(&pair[0]),
                super::count(&pair[1]),
                pair[2].as_f64(),
            ) else {
                continue;
            };
            if let (Some(a), Some(b)) = (names[i].as_str(), names[j].as_str()) {
                r.correlations.push((a.into(), b.into(), rho))
            }
        }
        for (i, key) in names.as_array().into_iter().flatten().enumerate() {
            let (Some(name), Some(delta), Some(su)) = (
                key.as_str(),
                d["last_parameter_step"][i].as_f64(),
                sigma(&d["independent_su"][i]),
            ) else {
                continue;
            };
            let ratio = delta / su;
            if ratio.is_finite() {
                r.shifts.push(Shift {
                    name: name.into(),
                    delta,
                    su,
                    shift_su: ratio,
                })
            }
        }
    }
    r.save()
}
