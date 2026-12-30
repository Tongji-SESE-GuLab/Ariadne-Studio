use anyhow::Result;
use ariadne_studio::{crystal::*, edit::Session, io};

const MMCIF: &str = "data_header
_cell.length_a 50
_cell.length_b 50
_cell.length_c 50
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
data_peptide
_cell.length_a 11
_cell.length_b 15
_cell.length_c 19
_cell.angle_alpha 91
_cell.angle_beta 111
_cell.angle_gamma 73
_cell.Z_PDB 2
_symmetry.space_group_name_H-M 'P 1'
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.pdbx_PDB_model_num
ATOM   14 C CA A ALA 31 A 1.5 1.8 2.3 0.6 2.2 ? 1
ATOM   16 C CA B ALA 31 A 1.1 1.2 2.1 0.4 2.9 ? 1
HETATM 28 Ca CA . CA 1 B 3.1 4.5 5.0 1.0 1.9 2 1
ATOM   31 C CA B ALA 31 A 1.3 1.5 8.1 1.0 5.9 ? 2
loop_
_atom_site_anisotrop.id
_atom_site_anisotrop.U[1][1]
_atom_site_anisotrop.U[1][2]
_atom_site_anisotrop.U[1][3]
_atom_site_anisotrop.U[2][2]
_atom_site_anisotrop.U[2][3]
_atom_site_anisotrop.U[3][3]
16 0.033 0.001 -0.014 0.036 0.019 0.046
14 0.031 -0.005 0.017 0.017 -0.008 0.029
";
#[test]
fn mmcif_pdb_joins_on_id_and_preserves_cartesian_tensors() -> Result<()> {
    let s = Session::open(vec![("input.cif".into(), MMCIF.as_bytes().to_vec())], None)?;
    let m = &s.state.model;
    assert_eq!(m.title, "peptide");
    assert_eq!(m.z, 2.);
    assert_eq!(m.atoms.len(), 3);
    for fmt in ["pdb", "mmcif"] {
        let raw = io::write(m, fmt)?;
        if fmt == "pdb" {
            assert!(
                raw.lines()
                    .filter(|l| l.starts_with("ANISOU"))
                    .all(|l| l.len() == 80)
            )
        }
        let out = io::read(fmt, &raw)?;
        assert_eq!(out.atoms.len(), 3);
        assert_eq!(out.atoms[0].label, "CA_14");
        assert!(out.atoms[0].exclusive(&out.atoms[1]));
        assert_eq!(out.atoms[0].pdb.as_ref().unwrap().seq, "31");
        assert_eq!(out.atoms[1].el, "C");
        assert_eq!(out.atoms[2].el, "Ca");
        assert_eq!(out.atoms[2].charge, 2);
        assert!(out.atoms[2].aniso.is_none());
        assert!((out.atoms[2].u - 1.9 / (8. * std::f64::consts::PI.powi(2))).abs() < 1e-9);
        let c0 = tensor([0.031, 0.017, 0.029, -0.005, 0.017, -0.008]);
        let c1 = tensor([0.033, 0.036, 0.046, 0.001, -0.014, 0.019]);
        for (i, u) in [c0, c1].into_iter().enumerate() {
            assert!((out.atoms[i].u_cart(&out.cell) - u).norm() < 1e-9);
            assert!((out.atoms[i].u - u.trace() / 3.).abs() < 1e-9)
        }
        assert!((out.cell.a * out.atoms[0].p - V::new(1.5, 1.8, 2.3)).norm() < 1e-9)
    }
    Ok(())
}
#[test]
fn rotated_scale_transforms_the_tensor_and_rejects_orphaned_anisou() -> Result<()> {
    let text = "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1
SCALE1      0.000000 -0.100000  0.000000        0.40000
SCALE2      0.100000  0.000000  0.000000        0.00000
SCALE3      0.000000  0.000000  0.100000        0.00000
HETATM    5  C1  MOL A   1       1.000   2.000   3.000  1.00  2.00           C\x20\x20
ANISOU    5  C1  MOL A   1      100    200    300     50    -30     10       C\x20\x20
END";
    let m = io::read("test.pdb", text)?;
    assert!((m.atoms[0].p - V::new(0.2, 0.1, 0.3)).norm() < 1e-10);
    let u = tensor([0.02, 0.01, 0.03, -0.005, -0.001, -0.003]);
    assert!((m.atoms[0].u_cart(&m.cell) - u).norm() < 1e-10);
    assert!(io::read("test.pdb", &text.replace("ANISOU    5", "ANISOU    1")).is_err());
    assert!(
        io::read(
            "test.pdb",
            &text.replace("ANISOU    5  C1 ", "ANISOU    5  C1A")
        )
        .is_err()
    );
    Ok(())
}
