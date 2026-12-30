use anyhow::Result;
use ariadne_studio::{crystal::*, edit::Session, io, scattering::Scatter};
use serde_json::json;

fn load() -> Result<Session> {
    let m = io::read(
        "ops.res",
        "CELL 0.71073 11 13 17 90 105 90
LATT 1
SYMM -X, Y, -Z+1/2
SFAC Cu C
UNIT 2 8
EQIV $1 -X+1,Y,-Z+1/2
DFIX 1.4 0.03 C1 C2_$1
FREE C1 C2_$1
Cu1 1 0.0 0.2 0.25 10.5 0.02 .024 .017 0 -.002 0
C1 2 0.169 0.875 0.352 11 .031 .041 .02 -.005 .002 .003
C2 2 1.22 -0.11 .059 11 .018 .024 .021 -.002 -.004 -.003
HKLF 4
END",
    )?;
    Ok(Session::new("ops.res", m, None))
}

fn restraint(m: &Model, kind: &str) -> Result<f64> {
    let line = m.cards.iter().find(|q| q.starts_with(kind)).unwrap();
    let mut p = vec![];
    for w in line.split_whitespace().rev().take(2) {
        let (i, op) = io::scoped::site_op(m, w)?;
        p.push(m.cell.a * op.apply(m.atoms[i].p));
    }
    Ok((p[0] - p[1]).norm())
}

#[test]
fn restraints_and_ellipsoids_follow_each_equivalent_position() -> Result<()> {
    let mut s = load()?;
    let before = s.state.model.clone();
    let old = Scatter::new(&before)?;
    let hkl = [[2, 3, 4], [1, 0, 3], [1, 7, 7], [-3, 0, 6]];
    for cmd in [
        "standardise",
        "standardise d",
        "wrap",
        "compaq",
        "origin .125 .166 .425",
        "inv 0.1 0.5 0.8",
    ] {
        s.command(cmd)?;
        let after = &s.state.model;
        for card in ["DFIX", "FREE"] {
            assert!(
                (restraint(after, card)? - restraint(&before, card)?).abs() < 1e-8,
                "{cmd} {card}"
            );
        }
        let current = Scatter::new(after)?;
        for h in hkl {
            assert!(
                (old.fc(h).norm() - current.fc(h).norm()).abs() < 1e-7,
                "{cmd} {h:?}"
            );
        }
        s.command("undo")?;
    }
    Ok(())
}

#[test]
fn special_positions_and_screw_classification() -> Result<()> {
    let mut s = load()?;
    let a = s.command("degen")?.payload;
    let cu = &a[0];
    assert_eq!(a.as_array().unwrap().len(), 1);
    assert_eq!(cu["atom"], "Cu1");
    assert_eq!(cu["degeneracy"], 2);
    assert_eq!(cu["free_xyz"], 1);
    assert_eq!(cu["free_uij"], 4);
    assert_eq!(cu["mult"], 2);
    assert_eq!(cu["sof_multiplier"], 0.5);
    let all = s.command("degen -all")?.payload;
    assert_eq!(all[1]["free_uij"], 6);
    let rows = s.command("SAInfo 21-- -21- --21")?.payload;
    assert!(
        rows.as_array()
            .unwrap()
            .iter()
            .any(|row| row["number"] == 19 && row["exact"] == true)
    );
    assert_eq!(s.command("removese -1")?.payload, "P2");
    let mut s = Session::example()?;
    assert_eq!(s.command("RemoveSE(-1)")?.payload, "P1");
    assert_eq!(s.command("Env(CO,atoms)")?.payload, "N21 N22 N11 N12");
    assert_eq!(s.command("LSM()")?.payload, "L.S.");
    s.command("lsm CGLS")?;
    assert_eq!(s.command("LSM()")?.payload, "CGLS");
    s.command("p1 >> origin 0.13 0.27 0.005")?;
    s.command("AddSE -1 -e=0.01")?;
    assert_eq!(s.state.model.group, "P -1");
    Ok(())
}

#[test]
fn reproducible_stability_check_skips_special_sites_and_fixed_parameters() -> Result<()> {
    let mut s = load()?;
    s.command("fix xyz C1")?;
    let before = s.state.model.clone();
    let line = "wigl 0.08 0.20 -seed=734";
    let result = s.command(line)?;
    assert_eq!(result.payload["seed"], "734");
    let after = s.state.model.clone();
    assert_eq!(before.atoms[0].p, after.atoms[0].p);
    assert_eq!(before.atoms[0].aniso, after.atoms[0].aniso);
    assert_eq!(before.atoms[1].p, after.atoms[1].p);
    assert_ne!(before.atoms[1].aniso, after.atoms[1].aniso);
    assert_ne!(before.atoms[2].p, after.atoms[2].p);
    for (a, b) in before.atoms.iter().zip(&after.atoms) {
        assert!((before.cell.a * (a.p - b.p)).amax() <= 0.08);
        assert!(b.u_cart(&after.cell).cholesky().is_some());
    }
    s.command("undo")?;
    s.command(line)?;
    assert_eq!(json!(after), json!(s.state.model));
    Ok(())
}
