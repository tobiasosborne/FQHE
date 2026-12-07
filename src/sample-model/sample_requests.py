"""Build requests of the frozen sample models for the three named targets (node sample-model).

Every value is written out with its unit; `test/sample-model/test_sample_model.py` checks that each is the sheet's `central`
(or single declared) value.  Hypotheses that no sheet declares are given inline in full.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SHEETS = {"csathy-711": ROOT / "data/samples/csathy-711/sheet.toml",
          "chung-2021-n1.0": ROOT / "data/samples/chung-2021-n1.0/sheet.toml",
          "nakamura-2020": ROOT / "data/samples/nakamura-2020/sheet.toml"}
MATERIALS = {"m_star": "gaAs_band_edge_electron_mass", "epsilon_r": "gaAs_static_dielectric_low_temperature", "g_star": "gaAs_bulk_electron_g_factor"}

H_BORN = {"statement": ("Zero-field lifetimes are computed in the first Born approximation with T = 0 RPA screening (full static Lindhard "
                        "function, envelope form factor, no local-field correction), as implemented by dis-donors-2 (all_lifetimes)."),
          "basis": ["nodes/dis-donors.md, Statement and 'What was built' (Hwang-Das Sarma 2008 Eq. (1) at T = 0)",
                    "nodes/xv-mobility.md (draft): exact partial waves give mu x1.22-1.26 above Born where in-well background is present"],
          "error": ("Born is not controlled for the in-well background scatterers: xv-mobility (draft, under review) finds the exact "
                    "mobility 1.22-1.26 x the Born value where in-well background is present, i.e. a Born-calibrated n_bg biased low by "
                    "about x1.16-1.27. tau_q agrees between the two. Finite-temperature screening at the measurement temperature is neglected."),
          "independent_of_stated_mobility": True}

H_RATIO = {"statement": ("The uniform background ionised-impurity density in the AlGaAs barrier slabs is 2 x that in the GaAs well slab; "
                         "only the GaAs-well density is then calibrated."),
           "basis": ["C22 Fig. 2 caption (refs/chung-2022-understanding-limits-2206.13902/paper.txt): background impurity concentrations "
                     "1.25e13 and 2.5e13 /cm^3 for the GaAs QW and AlGaAs barriers",
                     "C22 Sec. V.1 'Residual background impurity scattering': Al regarded as a getter, so the AlGaAs barrier could have a "
                     "higher impurity concentration than the GaAs QW"],
           "error": ("The factor 2 is C22's assumption for its sample series, fitted to mu(n) of that family with a thin-layer formula; "
                     "it is not stated for this sample. The calibrated well density depends on it (fixed total transport rate)."),
           "independent_of_stated_mobility": False}

APPROX = {"hypothesis": "H_born_rpa", "value": "born_rpa_T0_no_local_field", "inline": H_BORN}
COMMON = {"materials": MATERIALS,
          "envelope": {"hypothesis": "H_envelope", "value": "infinite_square_well"},
          "donor_statistics": {"hypothesis": "H_donor_statistics", "value": "uncorrelated"},
          "donor_reduction": {"hypothesis": "H_donor_mirror", "value": "single_effective_sheet"},
          "roughness": {"hypothesis": "H_roughness_omitted", "value": "omitted"},
          "mechanisms": ["remote", "background"]}


def _copy(d):
    import copy
    return copy.deepcopy(d)


def csathy711(depth_nm=200.0, geometry_inline=None):
    """T-A: the complete set of central hypotheses for csathy-711; background pending calibration on the stated mu(B = 0)."""
    geom = {"hypothesis": "H_background_regions", "value": "well_slab_plus_barrier_slabs_both_sides",
            "barrier_depth_each_side": {"value": depth_nm, "unit": "nm"}}
    if geometry_inline is not None: geom = {**geom, **geometry_inline}
    return _copy({**COMMON,
                  "electron_density": "stated", "temperature": "stated",
                  "well_structure": {"value": "single_well", "stated": "structure.description"},
                  "donor_sheet_density": {"hypothesis": "H_donor_sheet", "value": 1.01e11, "unit": "cm^-2"},
                  "donor_setback": {"hypothesis": "H_spacer", "value": 256.595, "unit": "nm", "reference_plane": "well_edge"},
                  "background_geometry": geom,
                  "background": {"mode": "calibrate", "AlGaAs_over_GaAs": {"hypothesis": "H_bg_barrier_over_well", "value": 2.0, "inline": H_RATIO}},
                  "approximation": APPROX})


def chung2021(background="declared_pair"):
    """T-B: chung-2021-n1.0 at its central hypotheses.  background = 'declared_pair' uses the sheet's central declared pair (C22 Fig. 2
    caption values; the stated mobility then stays a CHECK); 'calibrate' leaves it pending calibration (no gate ruling for T-B yet)."""
    if background == "declared_pair":
        bg = {"mode": "declared_pair", "GaAs": {"hypothesis": "H_background_GaAs", "value": 1.25e13, "unit": "cm^-3"},
              "AlGaAs": {"hypothesis": "H_background_AlGaAs", "value": 2.5e13, "unit": "cm^-3"}}
    else:
        bg = {"mode": "calibrate", "AlGaAs_over_GaAs": {"hypothesis": "H_background_AlGaAs", "value": 2.0}}
    return _copy({**COMMON,
                  "electron_density": "stated", "temperature": "stated",
                  "well_structure": {"value": "single_well", "stated": "structure.description"},
                  "donor_sheet_density": {"hypothesis": "H_donor_sheet", "value": 1.0e11, "unit": "cm^-2"},
                  "donor_setback": {"hypothesis": "H_donor_plane", "value": 259.395, "unit": "nm", "reference_plane": "well_edge"},
                  "background_geometry": {"hypothesis": "H_background_regions", "value": "well_slab_plus_barrier_slabs_both_sides",
                                          "barrier_depth_each_side": {"value": 200.0, "unit": "nm"}},
                  "background": bg, "approximation": APPROX})


def nakamura2020():
    """T-C: nakamura-2020 under the single-well simplification (H_screening_wells_empty), with the sheet's modelled density
    (H_density) and temperature (H_temperature, central 22 mK) and its central declared background pair.  No mobility is stated:
    the model cannot be calibrated and has no mobility check."""
    return _copy({**COMMON,
                  "electron_density": {"hypothesis": "H_density", "value": 0.7e11, "unit": "cm^-2"},
                  "temperature": {"hypothesis": "H_temperature", "value": 22.0, "unit": "mK"},
                  "well_structure": {"value": "single_well_other_wells_empty", "hypothesis": "H_screening_wells_empty"},
                  "donor_sheet_density": {"hypothesis": "H_donor_sheet", "value": 0.7e11, "unit": "cm^-2"},
                  "donor_setback": {"hypothesis": "H_donor_plane", "value": 87.0, "unit": "nm", "reference_plane": "well_edge"},
                  "background_geometry": {"hypothesis": "H_background_regions", "value": "well_slab_plus_barrier_slabs_both_sides",
                                          "barrier_depth_each_side": {"value": 200.0, "unit": "nm"}},
                  "background": {"mode": "declared_pair", "GaAs": {"hypothesis": "H_background_GaAs", "value": 1.25e13, "unit": "cm^-3"},
                                 "AlGaAs": {"hypothesis": "H_background_AlGaAs", "value": 2.5e13, "unit": "cm^-3"}},
                  "approximation": APPROX})
