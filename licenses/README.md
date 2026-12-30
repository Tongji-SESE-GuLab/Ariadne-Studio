# Third-party notices

| Component or data | Files and provenance | Licence |
| --- | --- | --- |
| Three.js | Offline WebGL modules in `ui/vendor` | [Three.js](three.txt) |
| Lucide | SVG subset in `ui/icons.js`, extracted with `tools/icons.py` | [Lucide](lucide.txt) |
| Gemmi | Space-group operations, reciprocal ASU, element and scattering tables, Cromer–Liberman dispersion values. See `tools/tables.py`, `tools/reciprocal_asu.py`, `tools/electron.py` and `tools/dispersion_grid.py`. | [Gemmi](gemmi.txt) |
| cctbx | Attenuation and van der Waals radii. See `tools/attenuation.py` and `tools/mask_radii.py`. | [cctbx](cctbx.txt) |
| OlexSys | Henke data, Gaussian coefficients and isotopic tables from the OlexSys Development Framework. See `tools/henke.py` and `tools/extract_isotopes.py`. The Co110 model and observations come from the Olex2 example set. | [OlexSys](OlexSys.txt) |
| Rust crates | Notices for the macOS and Linux binaries, with versions from Cargo.lock | [Rust dependency notices](rust-dependencies.txt) |

The X–H neutron-distance table cites F. H. Allen and I. J. Bruno, *Acta Crystallographica B* **66** (2010), 380–386. The input `examples/Co110.ins` provides cell and composition data for structure solution. The three-node model in `examples/sponge/nodes.ins` is synthetic.
