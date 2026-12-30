//! Use refined scattering strengths to reassign a specified composition.
//! The relaxed occupancies are nuisance parameters discarded after assignment.
use super::ls::refine;
use crate::{crystal::*, geometry, reflections::Data};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::{collections::BTreeMap, sync::atomic::AtomicBool};

#[derive(Clone)]
pub struct Assignment {
    pub model: Model,
    pub details: Value,
}
fn names(model: &mut Model) {
    let mut counts = BTreeMap::new();
    for a in &mut model.atoms {
        let id = counts.entry(a.el.clone()).or_insert(1);
        a.label = format!("{}{id}", a.el);
        *id += 1
    }
}
pub fn assign(m: &Model, d: &Data, cancel: &AtomicBool) -> Result<Assignment> {
    ensure!(
        m.atoms.iter().all(|a| !a.is_h()
            && !a.is_q()
            && a.part == 0
            && a.resi.is_empty()
            && (a.occ - 1.).abs() < 0.02),
        "需完整占位的非氢候选位点"
    );
    let mut initial = m.clone();
    initial.cards.retain(|c| {
        matches!(
            crate::io::shelx::key(c).as_str(),
            "DISP" | "TEMP" | "SHEL" | "MERG"
        )
    });
    let mut buckets = BTreeMap::<(usize, u8), Vec<usize>>::new();
    let heaviest = m
        .atoms
        .iter()
        .enumerate()
        .max_by_key(|(_, a)| a.z())
        .map(|(i, _)| i);
    for (i, a) in initial.atoms.iter_mut().enumerate() {
        let period = match a.z() {
            1..=4 => 0,
            5..=10 => 1,
            11..=18 => 2,
            19..=36 => 3,
            37..=54 => 4,
            _ => 5,
        };
        buckets.entry((m.mult(a.p), period)).or_default().push(i);
        a.fixed[3] = Some(i) == heaviest;
        a.sof = None;
        // C, N, O and F start with the same form factor. Ranking mixed
        // occupancies times Z directly biases the estimate toward the type
        // assigned by the initial peak sort.
        if (6..=9).contains(&a.z()) {
            let z = a.z() as f64;
            a.el = "N".to_string();
            a.occ = z / 7.;
        }
        a.aniso = None;
        a.u = a.u.clamp(0.008, 0.08);
    }
    let opts = json!({"cycles":10,"positive_adp":true,"wght":[0.1,0.0]});
    let fit = refine(&initial, d, &opts, None, cancel, None)?;
    let mut typed = m.clone();
    let mut relaxed = fit.model;
    let anisotropic =
        d.rows.len() > m.atoms.len() * 32 && relaxed.metrics.r1.is_some_and(|r| r < 0.21);
    if anisotropic {
        let mut aniso = relaxed.clone();
        for a in &mut aniso.atoms {
            a.aniso = Some(aniso.cell.cif_u(M::identity() * a.u.max(0.005)));
        }
        if let Ok(second) = refine(
            &aniso,
            d,
            &json!({"cycles":8,"wght":[0.075,0.05],"positive_adp":true}),
            None,
            cancel,
            None,
        ) {
            if second.model.metrics.r1.is_some_and(|r| r < 0.15) {
                relaxed = second.model
            }
        }
    }
    let mut observed = vec![];
    let unit = geometry::unit_sites(&relaxed);
    for ids in buckets.values() {
        let mut site_order = ids.clone();
        let mut elements = ids
            .iter()
            .map(|&i| m.atoms[i].el.clone())
            .collect::<Vec<_>>();
        elements.sort_by_key(|el| ELEMENTS[el].z);
        let mut strengths = BTreeMap::new();
        for &i in ids {
            let a = &relaxed.atoms[i];
            let mut cn = 0;
            let mut links = vec![];
            geometry::neighbors(&relaxed, &unit, a.p, 2.45, |q, len| {
                let b = &relaxed.atoms[q.site];
                if len < (a.cov() + b.cov() + 0.29).clamp(1.48, 2.45) {
                    cn += 1;
                    links.push((b.el.clone(), len))
                }
            });
            let mut strength = a.occ * a.z() as f64;
            if elements.iter().any(|e| e == "F") && cn >= 2 && strength > 8.4 {
                strength = 8.4
            }
            if a.z() <= 10
                && a.aniso.is_none()
                && cn >= 3
                && links.iter().all(|(el, _)| !ELEMENTS[el].metal)
            {
                strength -= 0.15
            }
            strengths.insert(i, (strength, cn));
        }
        site_order.sort_by(|i, j| strengths[i].0.total_cmp(&strengths[j].0));
        for (&i, el) in site_order.iter().zip(elements) {
            let a = &mut typed.atoms[i];
            let raw = &relaxed.atoms[i];
            let (z, cn) = strengths[&i];
            observed.push(json!({"index":i,"original":a.el,"assigned":el,"scattering_strength":z,"calibration_occupancy":raw.occ,"u":raw.u,"neighbors":cn}));
            a.p = raw.p;
            a.u = raw.u.clamp(0.006, 0.09);
            a.aniso = None;
            a.el = el;
        }
    }
    names(&mut typed);
    typed.validate()?;
    Ok(Assignment {
        model: typed,
        details: json!({"sites":observed,"relaxed_r1":relaxed.metrics.r1,"anisotropic":relaxed.atoms[0].aniso.is_some(),"light_reference":"N"}),
    })
}
