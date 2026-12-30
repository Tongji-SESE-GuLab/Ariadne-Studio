use anyhow::Result;
use ariadne_studio::{
    crystal::*,
    edit::{Session, select::atom_id},
    geometry::{self, Replica},
    io::{scoped, shelx},
    native::{
        params::{Point, Vars},
        restraint::Restraints,
    },
};
use nalgebra::DVector;
use serde_json::json;

const RES: &str = "TITL Residue test
CELL 0.71073 10 11 12 87 96 107
LATT -1
SFAC C O N
UNIT 2 2 1
FVAR 1 0.4
N1 3 0.4 0.3 0.4 11 .02
RESI 1 LIG
C1 1 0.1 0.2 0.3 21 .02
O1 2 0.24 0.2 0.3 21 .03
RESI LIG 2
C1 1 0.33 0.2 0.3 -21 .04
O1 2 0.49 0.2 0.3 -21 .05
RESI 0
HKLF 4
END";
fn session() -> Result<Session> {
    Ok(Session::new("test.res", shelx::read(RES)?, None))
}
#[test]
fn residue_lists_resolve_at_calculation_time_and_survive_export() -> Result<()> {
    let mut s = session()?;
    assert!(atom_id(&s.state.model, "C1").is_err());
    assert_eq!(atom_id(&s.state.model, "C1_2")?, 3);
    let out = s.command("DFIX_LIG 1.5 0.02 C1 O1")?;
    assert_eq!(
        out.payload["expanded"],
        json!(["DFIX 1.5 0.02 C1_1 O1_1", "DFIX 1.5 0.02 C1_2 O1_2"])
    );
    let out = s.command("DFIX_* 0.9 O1 C1_+")?;
    assert_eq!(out.payload["expanded"], json!(["DFIX 0.9 O1_1 C1_2"]));
    assert_eq!(
        scoped::expand(&s.state.model, "RIGU_2")?,
        vec!["RIGU C1_2 O1_2"]
    );
    assert_eq!(
        scoped::expand(&s.state.model, "DFIX_2 1.2 O1_- C1")?,
        vec!["DFIX 1.2 O1_1 C1_2"]
    );
    assert_eq!(
        scoped::expand(&s.state.model, "ISOR_Lig $O")?,
        vec!["ISOR O1_1", "ISOR O1_2"]
    );
    assert_eq!(
        scoped::expand(&s.state.model, "DFIX_LIG 1.9 N1_0 C1")?,
        vec!["DFIX 1.9 N1 C1_1", "DFIX 1.9 N1 C1_2"]
    );
    let text = shelx::write(&s.state.model, true)?;
    assert!(text.contains("DFIX_LIG 1.5 0.02 C1 O1\n"));
    assert!(!text.contains("C1_2"));
    let mut m = shelx::read(&text)?;
    m.cards = scoped::cards(&m)?;
    let restraint = Restraints::new(&m, true, &mut vec![])?;
    let values = restraint.eval(&Point::new(&m, vec![1.]));
    assert_eq!(values.len(), 3);
    for (x, y) in values.iter().zip([-5., 5., 0.]) {
        assert!((x - y).abs() < 1e-8)
    }
    for bad in [
        "DFIX_NOPE 1.2 C1 O1",
        "DFIX_* 1.2 C1 BAD",
        "DFIX 1.5 C1_2 O1_2 -bad",
    ] {
        assert!(s.command(bad).is_err(), "{bad}");
    }
    Ok(())
}
#[test]
fn connectivity_rules_apply_only_to_the_intended_pairs() -> Result<()> {
    let mut s = session()?;
    s.command("FREE_LIG C1 O1 >> BIND N1 O1_1 >> CONN 3 0.55 C1_1 >> BIND 1 2 3")?;
    let m = shelx::read(&shelx::write(&s.state.model, false)?)?;
    assert_eq!(m.exclude, [(1, 2), (3, 4)].into_iter().collect());
    assert!(m.bonds.contains(&(0, 2)));
    assert_eq!(m.metadata["bindpart.2.3"], "1");
    assert_eq!(m.metadata["maxbond.C1_1"], "3");
    assert_eq!(m.metadata["conn.C1_1"], "0.55");
    assert!(!geometry::direct_bonds(&m).contains(&(1, 2)));
    s.command("delins FREE")?;
    assert!(s.state.model.exclude.is_empty());
    assert!(s.state.model.bonds.contains(&(0, 2)));
    s.command("free U C1_1")?;
    assert!(s.state.model.exclude.is_empty());
    Ok(())
}
#[test]
fn bind_and_free_work_on_translated_copies_even_with_a_nonprimary_anchor() -> Result<()> {
    let mut s = session()?;
    s.pick(&[
        json!({"site":1,"shift":[1,1,0]}),
        json!({"site":2,"shift":[0,1,0]}),
    ])?;
    s.command("addbond")?;
    let text = shelx::write(&s.state.model, true)?;
    assert!(text.contains("BIND C1_1 O1_1_$1"));
    assert!(text.contains("EQIV $1 X-1,Y,Z"));
    let m = shelx::read(&text)?;
    let a = Replica::new(&m, 1, 0, [0, 0, 0]);
    let b = Replica::new(&m, 2, 0, [-1, 0, 0]);
    let c = Replica::new(&m, 2, 0, [0, 0, 0]);
    assert!(geometry::bonded(&m, &a, &b, (a.pos - b.pos).norm()));
    assert!(geometry::bonded(&m, &b, &a, (a.pos - b.pos).norm()));
    s.command("FREE C1_1 O1_1@1_455")?;
    assert!(!geometry::bonded(
        &s.state.model,
        &a,
        &b,
        (a.pos - b.pos).norm()
    ));
    assert!(geometry::bonded(
        &s.state.model,
        &a,
        &c,
        (a.pos - c.pos).norm()
    ));
    s.command("sort label >> name C1_1 C3")?;
    assert!(shelx::write(&s.state.model, true)?.contains("FREE C3_1 O1_1_$1"));
    s.command("delins FREE")?;
    assert!(s.state.model.image_bonds.is_empty());
    assert!(s.command("BIND C3_1 O1_1_$9").is_err());
    Ok(())
}
#[test]
fn fvar_updates_coordinates_occupancies_riders_and_partial_thermal_codes_together() -> Result<()> {
    let mut s = session()?;
    let src = RES
        .replace(
            "N1 3 0.4 0.3 0.4 11 .02",
            "N1 3 20.5 0.3 0.4 11 20.08 .04 10.025 .005 -20.004 0",
        )
        .replace("21 .02", "21 20.07");
    s.state.model = shelx::read(&src)?;
    s.command("FVAR 1.5 0.6")?;
    let check = |m: &Model, p: f64| {
        let n = &m.atoms[0];
        let c = &m.atoms[1];
        let u = n.aniso.unwrap();
        for (x, y) in [
            (n.p.x, 0.5 * p),
            (u[0], 0.08 * p),
            (u[2], 0.025),
            (u[4], 0.004 * (1. - p)),
            (u[5], 0.005),
            (c.occ, p),
            (c.u, 0.07 * p),
            (m.atoms[3].occ, 1. - p),
        ] {
            assert!((x - y).abs() < 1e-9, "{x} ≠ {y}");
        }
    };
    check(&s.state.model, 0.6);
    s.command("fvar set 2 0.48")?;
    assert!(s.command("FVAR 1").is_err());
    let mut m = shelx::read(&shelx::write(&s.state.model, false)?)?;
    check(&m, 0.48);
    let mut p = Point::new(&m, vec![1.]);
    let vars = Vars::new(&m, &mut p, &json!({}), &mut vec![])?;
    let mut dx = DVector::zeros(vars.names.len());
    dx[vars.fvars[0].0] = 0.1;
    let next = p.step(&vars, &dx, 1.);
    next.update(&mut m, &vars, None)?;
    check(&m, 0.58);
    for &(j, du) in &vars.sites[0].adp {
        let grad = m.cell.cif_u(du);
        assert!(grad[2].abs() < 1e-9);
        if j != vars.fvars[0].0 {
            assert!(grad[0].abs() < 1e-9 && grad[4].abs() < 1e-9)
        }
    }
    Ok(())
}

#[test]
fn rtab_codes_are_not_atom_references() -> Result<()> {
    let mut s = session()?;
    let v = s.command("RTAB_LIG C1 C1 O1")?.payload;
    assert_eq!(
        v["expanded"],
        json!(["RTAB C1 C1_1 O1_1", "RTAB C1 C1_2 O1_2"])
    );
    let mut s = Session::example()?;
    s.command("RTAB CO CO N21 >> RTAB C13 CO N21 >> name CO Co1 >> kill C13")?;
    assert!(s.state.model.cards.iter().any(|l| l == "RTAB CO Co1 N21"));
    assert!(s.state.model.cards.iter().any(|l| l == "RTAB C13 Co1 N21"));
    s.command("RTAB D1 Co1 N21@2_545 >> wrap")?;
    let row = s
        .state
        .model
        .cards
        .iter()
        .find(|l| l.starts_with("RTAB D1 "))
        .unwrap();
    assert!(row.contains("Co1 N21_$"));
    assert!(s.command("RTAB D2 Co1").is_err());
    Ok(())
}

#[test]
fn push_uses_whole_periodic_fragment_and_rebases_neighbour() {
    use ariadne_studio::{crystal::V, edit::Session, io};
    let m=io::read("a.ins","CELL 0.71073 10 10 10 90 90 90\nLATT -1\nSFAC C O\nUNIT 2 1\nC1 1 .98 .05 .05 11 .032\nC2 1 .11 .05 .05 11 .030\nO1 2 .62 .56 .54 11 .027\nHKLF 4\nEND").unwrap();
    let mut s = Session::new("a.ins", m, None);
    s.command("DFIX 6.4 .1 O1 C1").unwrap();
    s.command("push -1 0 0 C1 C2").unwrap();
    let m = &s.state.model;
    let p = m.atoms[0].p;
    assert!((p.x + 0.02).abs() < 1e-10);
    assert!((m.atoms[1].p.x + 0.89).abs() < 1e-10);
    assert_eq!(m.atoms[2].p, V::new(0.62, 0.56, 0.54));
    let label = m
        .cards
        .iter()
        .find(|l| l.starts_with("DFIX"))
        .unwrap()
        .split_whitespace()
        .last()
        .unwrap();
    let (k, g) = io::scoped::site_op(m, label).unwrap();
    assert_eq!(k, 0);
    assert!((g.apply(p).x - 0.98).abs() < 1e-9);
    s.command("undo").unwrap();
    s.command("sel C1 >> push '0 1/2 0'").unwrap();
    for a in &s.state.model.atoms[..2] {
        assert!((a.p.y - 0.55).abs() < 1e-9)
    }
    assert!(s.command("push 3 3 3 C1").is_err());
}
