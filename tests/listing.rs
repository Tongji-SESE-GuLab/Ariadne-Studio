use anyhow::Result;
use ariadne_studio::{edit::Session, io::listing, project};
use serde_json::json;

const SHELXL: &str = r#"+ SHELXL - CRYSTAL STRUCTURE REFINEMENT +
+ George M. Sheldrick Version 2025/1 +
REM Flack x = 0.5 from Parsons' quotients
V = 500.0 F(000) = 302.1 Mu = 1.33 mm-1 Cell Wt = 420 Rho = 1.202
10023 Reflections read, of which 0 rejected
4223 Unique reflections, of which 0 suppressed
R(int) = 0.039 R(sigma) = 0.037
wR2 = 0.093 before cycle 1 for 4223 data and 190 / 190 parameters
GooF = S = 1.1; Restrained GooF = 1.0 for 3 restraints
1 0.7 0.003 -0.032 OSF
3 0.55 0.02 0.7 FVAR 2
Mean shift/esd = 0.2 Maximum = -0.83 for U23 N12
Max. shift = 0.013 A for C19 Max. dU = 0.002 for N12
wR2 = 0.0812, GooF = S = 1.02, Restrained GooF = 1.01 for all data
R1 = 0.028 for 3897 Fo > 4sig(Fo) and 0.041 for all 4223 data
Flack x = 0.2(8) by classical fit to all intensities
-0.13(14) from 418 selected quotients (Parsons' method)
Principal mean square atomic displacements U
0.040 0.021 -0.002 C13
1 atoms may be split and 1 atoms NPD
Resolution(A) 0.78 0.91 inf
Number in group 2017. 2206.
GooF 1.0 1.1
K 0.984 1.003
R1 0.02 0.04
Recommended weighting scheme: WGHT 0.033 0.14
Most Disagreeable Reflections (* if suppressed or used for Rfree).
h k l Fo^2 Fc^2 Error/esd Fc/Fc(max) Resolution(A)
 1 -4 3  133.12 145.0 5.12 0.220 5.16*
 -2 0 1 120 88.2 4.8 0.185 8.02
R1 = 0.0324 for 3000 unique reflections after merging for Fourier
Highest peak 0.33 at 0.001 -0.112 0.003
Deepest hole -0.29 at 0.991 0.232 0.225
"#;
#[test]
fn named_listing_keeps_the_last_refinement_separate_from_map_residual() -> Result<()> {
    let x = listing::parse("alpha.lst", SHELXL)?;
    let p = &x["params"];
    assert_eq!(p["R1"], 0.028);
    assert_eq!(p["R1all"], 0.041);
    assert_eq!(p["R1_fourier"], 0.0324);
    assert_eq!(p["ref_total"], 10023);
    assert_eq!(p["max_shift/esd_object"], "N12");
    assert_eq!(p["Rsig"], 0.037);
    assert_eq!(p["S"], 1.02);
    assert_eq!(p["fvar_val2"], 0.55);
    assert_eq!(p["parson"], "-0.13(14)");
    assert_eq!(p["flack"], "0.2(8)");
    assert_eq!(x["cycles"][0]["shift_esd"], -0.83);
    let mut m = Session::example()?.state.model;
    ariadne_studio::quality::from_listing(&mut m, &x);
    assert_eq!(m.metrics.shift, Some(0.83));
    assert_eq!(m.metrics.flack.as_deref(), Some("-0.13(14)"));
    let r = m.metrics.fit_parameters.as_ref().unwrap();
    assert_eq!(r.find("Parsons").unwrap().value, -0.13);
    assert_eq!(r.find("FlackClassical").unwrap().value, 0.2);
    assert_eq!(r.quotients, Some(418));
    assert_eq!(x["axes"][0]["npd"], true);
    assert_eq!(x["outliers"][0]["hkl"], json!([1, -4, 3]));
    assert_eq!(x["outliers"][0]["flagged"], true);
    assert_eq!(x["shells"][1]["r1"], 0.04);
    assert_eq!(x["weight"], json!([0.033, 0.14]));
    assert_eq!(x["extrema"][1]["height"], -0.29);
    Ok(())
}
#[test]
fn listing_follows_the_version_but_preserves_originals_and_model_metrics() -> Result<()> {
    let mut s = Session::example()?;
    let before = s.state.model.metrics.r1;
    assert_eq!(s.command("Lst(R1)")?.message, "n/a");
    s.attach("alpha.lst", SHELXL.as_bytes().to_vec())?;
    assert_eq!(s.command("Lst(r1)")?.payload, 0.028);
    assert_eq!(s.command("lst Rho")?.payload, 1.202);
    assert_eq!(s.command("listing")?.payload["params"]["R1all"], 0.041);
    assert_eq!(s.state.model.metrics.r1, before);
    let mut s = project::restore(&project::serialize(&s)?)?;
    assert_eq!(s.command("Lst(parson)")?.payload, "-0.13(14)");
    s.command("undo")?;
    assert!(s.state.listing.is_none());
    assert_eq!(s.command("Lst(R1,alpha.lst)")?.payload, 0.028);
    Ok(())
}

#[test]
fn embedded_gof_and_restraint_details() {
    let m=ariadne_studio::io::read("job.res","TITL v\nCELL 0.71 10 10 10 90 90 90\nLATT -1\nSFAC C\nUNIT 1\nHKLF 4\nEND\nREM wR2 = 0.0647, GooF = S = 1.046, Restrained GooF = 1.041 for all data").unwrap();
    assert_eq!(m.metrics.gof, Some(1.046));
    let r=listing::parse("job.lst",&format!("{SHELXL}\nDisagreeable restraints before cycle    7\nObserved   Target    Error     Sigma     Restraint\n -0.002 0.004 RIGU zz N1 C1\n1.55 1.5 0.05 0.02 DFIX C1 C2")).unwrap();
    assert_eq!(r["restraints"][0]["z"], -0.5);
    assert_eq!(r["restraints"][1]["target"], 1.5);
    assert_eq!(r["restraints"][1]["z"], 2.5);
}

#[test]
fn all_reflection_r1_remains_distinct_from_threshold_value() {
    use ariadne_studio::{edit::Session, io};
    let s = Session::example().unwrap();
    let m = &s.state.model;
    assert_eq!(m.metrics.r1, Some(0.0312));
    assert_eq!(m.metrics.r1_all, Some(0.0410));
    for format in ["res", "cif"] {
        let text = io::write(m, format).unwrap();
        let back = io::read(format, &text).unwrap();
        assert_eq!(back.metrics.r1, m.metrics.r1);
        assert_eq!(back.metrics.r1_all, m.metrics.r1_all);
    }
    let text = io::write(m, "cif")
        .unwrap()
        .lines()
        .filter(|l| !l.to_ascii_lowercase().starts_with("_refine_ls_r_factor_gt"))
        .collect::<Vec<_>>()
        .join("\n");
    let r = io::read("cif", &text).unwrap();
    assert_eq!(r.metrics.r1_all, Some(0.041));
    assert_eq!(r.metrics.r1, None);
    assert!(
        !io::write(&r, "cif")
            .unwrap()
            .to_ascii_lowercase()
            .contains("_refine_ls_r_factor_gt")
    );
}

#[test]
fn displacement_and_residual_belong_to_the_same_resulting_model() -> Result<()> {
    let raw = SHELXL.replace(
        "wR2 = 0.0812,",
        "wR2 = 0.085 before cycle 2 for 4223 data and 190 / 190 parameters
GooF = S = 1.06; Restrained GooF = 1.04 for 3 restraints
Mean shift/esd = 0.005 Maximum = 0.024 for U22 O12
wR2 = 0.0812 before cycle 3 for 4223 data and 0 / 190 parameters
GooF = S = 1.02; Restrained GooF = 1.01 for 3 restraints
wR2 = 0.0812,",
    );
    let v = listing::parse("job.lst", &raw)?;
    let mut model = Session::example()?.state.model;
    ariadne_studio::quality::from_listing(&mut model, &v);
    let rows = &model.metrics.trace.unwrap().rows;
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0].wr2, Some(0.093));
    assert_eq!(rows[0].shift, None);
    assert_eq!(rows[1].wr2, Some(0.085));
    assert_eq!(rows[1].shift, Some(0.83));
    assert_eq!(rows[1].mean_shift, Some(0.2));
    assert_eq!(rows[1].shift_parameter.as_deref(), Some("N12 U23"));
    assert_eq!(rows[2].wr2, Some(0.0812));
    assert_eq!(rows[2].r1_gt, Some(0.028));
    assert_eq!(rows[2].shift_parameter.as_deref(), Some("O12 U22"));
    assert_eq!(rows[2].shift, Some(0.024));
    Ok(())
}
