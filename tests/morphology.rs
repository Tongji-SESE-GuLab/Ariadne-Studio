use anyhow::Result;
use ariadne_studio::{
    crystal::*,
    edit::{Session, transform},
    morphology::*,
};

fn cubic() -> Result<Model> {
    Ok(Model::new(
        "cubic",
        Cell::new([10., 10., 10., 90., 90., 90.])?,
        group_ops(group("Pm-3m").unwrap()),
    ))
}
#[test]
fn cubic_family_and_tetrahedral_surface_integrals() -> Result<()> {
    let m = cubic()?;
    let cube = build(&m, &[([1, 0, 0], 0.5)], true)?;
    assert_eq!(cube.faces.len(), 6);
    assert!((cube.volume - 1.).abs() < 1e-9 && (cube.area - 6.).abs() < 1e-9);
    assert!(cube.centroid.norm() < 1e-9);
    let oct = build(&m, &[([1, 1, 1], 1. / 3f64.sqrt())], true)?;
    assert_eq!(oct.faces.len(), 8);
    assert!((oct.volume - 4. / 3.).abs() < 1e-9 && (oct.area - 4. * 3f64.sqrt()).abs() < 1e-9);
    let mu = 3.;
    let forward = cube.transmission(V::x(), V::x(), mu, 1., 1024)?;
    assert!((forward - (-mu).exp()).abs() < 1e-12);
    let back = cube.transmission(V::x(), -V::x(), mu, 1., 131072)?;
    let sideways = cube.transmission(V::x(), V::y(), mu, 1., 131072)?;
    assert!(
        (back - (1. - (-2. * mu).exp()) / (2. * mu)).abs() < 0.0002,
        "{back}"
    );
    assert!(
        (sideways - ((1. - (-mu).exp()) / mu).powi(2)).abs() < 0.0002,
        "{sideways}"
    );
    Ok(())
}
#[test]
fn no_false_enclosure_and_no_implicit_millimetres() -> Result<()> {
    let mut m = cubic()?;
    assert!(
        build(
            &m,
            &[
                ([1, 0, 0], 1.),
                ([0, 1, 0], 1.),
                ([0, -1, 0], 1.),
                ([0, 0, 1], 1.),
                ([0, 0, -1], 1.)
            ],
            false
        )
        .is_err()
    );
    assert!(
        command(
            &mut m,
            "faces",
            &["-sym", "1", "0", "0", "1", "-rays=1,0,0,1,0,0"]
        )
        .is_err()
    );
    let out = command(
        &mut m,
        "faces",
        &[
            "-sym",
            "1",
            "0",
            "0",
            "1",
            "-rays=1,0,0,1,0,0",
            "-mm=0.1",
            "-mu=2",
        ],
    )?;
    assert!(
        (out.payload["transmission"]["value"].as_f64().unwrap() - (-0.4f64).exp()).abs() < 1e-10
    );
    Ok(())
}
#[test]
fn skew_cell_angles_and_change_of_basis_preserve_habit() -> Result<()> {
    let mut s = Session::example()?;
    let angle = s.command("faceangle 1 0 0 0 1 0")?.payload["normal_angle"]
        .as_f64()
        .unwrap();
    let matrix = s.state.model.cell.inv;
    assert!((angle - matrix.row(0).angle(&matrix.row(1)).to_degrees()).abs() < 1e-9);
    let shape = s
        .command("faces -sym -save 1 0 0 1 0 1 0 2 0 0 1 3 1 1 1 1.1")?
        .payload;
    let volume = shape["shape"]["volume"].as_f64().unwrap();
    transform::change_basis(&mut s.state, M::new(0., 1., 1., 0., 0., 1., 1., 0., 0.))?;
    let after = s.command("faces")?.payload;
    assert!((volume - after["shape"]["volume"].as_f64().unwrap()).abs() < 1e-8);
    Ok(())
}
