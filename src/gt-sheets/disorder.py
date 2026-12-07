"""gt-sheets -> dis-donors adapter: ONE specification of the disorder model, read from a sheet's hypotheses and used both by the
mobility check (mobility_check.py) and by the proposed dis_donors.load_sheet (see nodes/gt-sheets.md).

    import sys; sys.path.insert(0, "src/gt-sheets"); import disorder
    spec  = disorder.spec(sheets.load(path))                       # what the sheet declares (scans, regions, statistics); raises UnsupportedSample
    model = disorder.load_sheet(path, {"H_donor_sheet": 1.01e11, "H_spacer": 256.595,
                                       "H_background_GaAs": 1.25e13, "H_background_AlGaAs": 2.5e13})
    model.sheet            # dis_donors.Sheet (SI), n_bg = bg_slab = None (a Sheet has ONE slab; the regions are in model.bg_regions)
    model.bg_regions       # [(label, n_m3, z0_m, z1_m), ...]  the actual background regions
    model.provenance       # {quantity: {status: stated|calculated|hypothesis|calibrated, source, value}}
    disorder.rates(model)  # remote + all background regions, through dis_donors.lifetimes / S_remote / S_bg

Rules: nothing is defaulted; every choice names a hypothesis of the sheet and must lie in its declared scan (units of the sheet: nm, cm^-2,
cm^-3, mK) or be the explicit word "central"; a sheet that lacks any ingredient (square-well envelope, donor sheet, donor distance, background
regions and pairs, donor statistics, mirror reduction, roughness omitted) raises UnsupportedSample; a stated mobility is carried only as a
comparison value (`model.sheet.measured_mu_cm2Vs`).  `src/dis-donors/dis_donors.py` is imported read-only.
"""
from __future__ import annotations
import math, sys
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / "src/dis-donors"))
import sheets                                                   # noqa: E402
import dis_donors as dd                                          # noqa: E402

_MAT = None
def materials():
    global _MAT
    if _MAT is None: _MAT = dd.load_materials(str(ROOT / "data/materials/gaas.toml"))
    return _MAT


class UnsupportedSample(ValueError):
    """The sheet does not declare an ingredient the dis-donors model needs, or declares one it cannot represent."""


class ChoiceError(ValueError):
    """A caller choice is missing, undefined for the sheet, or outside the sheet's declared scan."""


BG_FILL = "structure.background_impurity_density_per_cm3"
Q_DIST, Q_BGG, Q_BGA = "donor_distance_from_well_edge_nm", "background_density_GaAs_per_cm3", "background_density_AlGaAs_per_cm3"


@dataclass(frozen=True)
class Spec:
    """What the sheet declares (read from stated inputs, calculated values and hypotheses; nothing chosen)."""
    sample: str
    well_width_nm: float
    donor_sheet: tuple          # (hypothesis name or None, scan list [cm^-2]) ; name None if stated
    distance: tuple             # (hypothesis name, scan list [nm] or None, calculated name or None)
    bg_pairs: tuple | None      # ((gaas, algaas) [cm^-3], ...) paired by index; None when a calibrated entry supplies it
    bg_names: tuple | None      # (GaAs hypothesis name, AlGaAs hypothesis name)
    bg_calibrated: str | None   # name of the calibrated entry that supplies the background, if any
    barrier_depth_nm: float
    donor_statistics: str
    reduction: str
    density: tuple              # (hypothesis name or None, scan list [cm^-2]) ; None when stated
    temperature: tuple          # (hypothesis name or None, scan list [mK])
    roughness: str
    carries: tuple              # names of hypotheses the model carries (assumptions that remain in force)


def _scan(h):
    return list(h.scan) if h.scan is not None else [h.value]


def _need(sh, quantity):
    h = sh.supplier_of(quantity)
    if h is None: raise UnsupportedSample(f"{sh.identity['name']}: no entry supplies {quantity!r}; the sheet cannot drive the disorder model")
    return h


def _positive(nm, what, values, allow_zero=False):
    """Every declared number must be a finite real (not bool) and > 0 (>= 0 when allow_zero): a sheet that declares an unphysical value is unsupported."""
    for v in values:
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v < 0 or (v == 0 and not allow_zero):
            raise UnsupportedSample(f"{nm}: {what} = {v!r} is not a physical value (finite and {'>= 0' if allow_zero else '> 0'} required)")


def spec(sh: sheets.Sheet) -> Spec:
    nm = sh.identity["name"]
    if sh.get_si("structure.well_width_nm") is None: raise UnsupportedSample(f"{nm}: well width not stated")
    env = sh.hypotheses.get("H_envelope")
    if env is None or not str(env.value).startswith("infinite square well"): raise UnsupportedSample(f"{nm}: needs H_envelope = infinite square well (the only envelope this adapter maps)")
    rough = sh.hypotheses.get("H_roughness_omitted")
    if rough is None or rough.value != "omitted": raise UnsupportedSample(f"{nm}: needs H_roughness_omitted (roughness parameters have no mapping)")
    carries = ["H_envelope", "H_roughness_omitted"]
    # donor sheet
    ps = "structure.donor_sheet_density_per_cm2"
    if ps in sh.inputs: ds = (None, [sh.input(ps)])
    else:
        hs = sh.hypotheses_for(ps)
        if len(hs) != 1: raise UnsupportedSample(f"{nm}: donor sheet density must be stated or filled by exactly one entry (found {[h.name for h in hs]})")
        ds = (hs[0].name, _scan(hs[0]))
    # donor distance
    hd = _need(sh, Q_DIST)
    dist = (hd.name, None if hd.uses_calculated else _scan(hd), hd.uses_calculated)
    # statistics and reduction
    hst = _need(sh, "donor_statistics"); hre = _need(sh, "donor_reduction"); hrg = _need(sh, "background_regions")
    if hst.params.get("model") != "uncorrelated": raise UnsupportedSample(f"{nm}: donor statistics {hst.params.get('model')!r} is not mapped (only 'uncorrelated')")
    if hre.params.get("reduction") != "single_effective_sheet": raise UnsupportedSample(f"{nm}: donor reduction {hre.params.get('reduction')!r} is not mapped")
    if hrg.params.get("pairing") != "by_index" or not isinstance(hrg.params.get("barrier_depth_nm"), (int, float)):
        raise UnsupportedSample(f"{nm}: background regions need params pairing = 'by_index' and a numeric barrier_depth_nm")
    _positive(nm, "H_background_regions params.barrier_depth_nm (physical slab depth)", [hrg.params["barrier_depth_nm"]])
    carries += [hst.name, hre.name, hrg.name, hd.name]
    # background densities: ONE fixed calibrated entry that matches the effective model, or the two scan hypotheses
    cal_all = list(sh.calibrated.values())
    cal = [h for h in cal_all if BG_FILL in h.fills or Q_BGG in h.supplies or Q_BGA in h.supplies]
    other_cal = [h.name for h in cal_all if h not in cal]
    if other_cal: raise UnsupportedSample(f"{nm}: calibrated entries {other_cal} do not concern the background and this adapter has no mapping for them (they would be dropped)")
    if cal:
        if len(cal) != 1: raise UnsupportedSample(f"{nm}: more than one calibrated background entry ({[h.name for h in cal]})")
        h = cal[0]
        rivals = [x.name for x in sh.hypotheses.values() if x is not h and (BG_FILL in x.fills or Q_BGG in x.supplies or Q_BGA in x.supplies)]
        if rivals:
            raise UnsupportedSample(f"{nm}: {h.name} is a FIXED calibrated background entry but {rivals} still fill or supply the same background quantities; "
                                    "the adapter will neither choose between them nor drop the calibrated entry")
        if not (Q_BGG in h.supplies and Q_BGA in h.supplies):
            raise UnsupportedSample(f"{nm}: {h.name} supplies {list(h.supplies)}: the sheet's H_background_regions declares AlGaAs barrier slabs, so a calibrated entry must supply both "
                                    f"{Q_BGG} and {Q_BGA} (a well-only / fills-only calibration describes a different model)")
        extra = set(h.params) - {"barrier_over_well", "barrier_depth_nm"}
        if extra: raise UnsupportedSample(f"{nm}: {h.name} params {sorted(extra)} have no mapping in this adapter")
        for key in ("barrier_over_well", "barrier_depth_nm"):
            if key not in h.params: raise UnsupportedSample(f"{nm}: a calibrated background entry must give params.{key} (the geometry it was calibrated for)")
        _positive(nm, f"{h.name} params.barrier_over_well", [h.params["barrier_over_well"]])
        _positive(nm, f"{h.name} params.barrier_depth_nm (physical slab depth)", [h.params["barrier_depth_nm"]])
        if not math.isclose(float(h.params["barrier_depth_nm"]), float(hrg.params["barrier_depth_nm"]), rel_tol=1e-9, abs_tol=0.0):
            raise UnsupportedSample(f"{nm}: {h.name} was calibrated for barrier slabs {h.params['barrier_depth_nm']!r} nm deep but H_background_regions declares {hrg.params['barrier_depth_nm']!r} nm; "
                                    "the calibrated density is a property of that geometry, so the model would not be the calibrated one")
        bg_pairs, bg_names, bg_cal = None, None, h.name
        carries.append(h.name)
    else:
        hg, ha = _need(sh, Q_BGG), _need(sh, Q_BGA)
        sg, sa = _scan(hg), _scan(ha)
        if len(sg) != len(sa): raise UnsupportedSample(f"{nm}: paired background scans must have equal length ({hg.name}: {len(sg)}, {ha.name}: {len(sa)})")
        bg_pairs, bg_names, bg_cal = tuple(zip(sg, sa)), (hg.name, ha.name), None
        carries += [hg.name, ha.name]
    _positive(nm, "well width (nm)", [sh.input("structure.well_width_nm")])
    _positive(nm, "donor sheet density (cm^-2)", ds[1])
    if dist[1] is not None: _positive(nm, "donor distance (nm)", dist[1])
    else: _positive(nm, "calculated donor distance (nm)", [sh.calculated(hd.uses_calculated).value])
    if bg_pairs is not None: _positive(nm, "background density (cm^-3)", [x for pr in bg_pairs for x in pr], allow_zero=True)
    else: _positive(nm, "calibrated background density (cm^-3)", [h.value, float(h.value) * h.params["barrier_over_well"]], allow_zero=True)
    # density, temperature
    pn = "electrons.n_per_cm2"
    if pn in sh.inputs: dens = (None, [sh.input(pn)])
    else:
        hs = sh.hypotheses_for(pn)
        if len(hs) != 1: raise UnsupportedSample(f"{nm}: electron density must be stated or filled by exactly one entry")
        dens = (hs[0].name, _scan(hs[0]))
    pt = "measurement.temperature_mK"
    if pt in sh.inputs: temp = (None, [sh.input(pt)])
    else:
        hs = sh.hypotheses_for(pt)
        if len(hs) != 1: raise UnsupportedSample(f"{nm}: temperature must be stated or filled by exactly one entry")
        temp = (hs[0].name, _scan(hs[0]))
    _positive(nm, "electron density (cm^-2)", dens[1]); _positive(nm, "temperature (mK)", temp[1], allow_zero=True)
    for extra in ("H_screening_wells_empty",):
        if extra in sh.hypotheses: carries.append(extra)
    return Spec(nm, sh.input("structure.well_width_nm"), ds, dist, bg_pairs, bg_names, bg_cal, float(hrg.params["barrier_depth_nm"]),
                hst.params["model"], hre.params["reduction"], dens, temp, rough.value, tuple(carries))


SEGMENT_M = 200e-9      # barrier slabs are integrated in segments of this depth (the depth integral of dis_donors.S_bg uses 120 nodes per slab)


def background_regions(w, depth, n_gaas_m3, n_algaas_m3, segment=SEGMENT_M):
    """The actual background regions: the well slab (0, w) at the GaAs density; AlGaAs barrier slabs of total depth `depth` on EACH side, as
    consecutive segments of at most `segment` (z < 0 in front of the well, z > w behind it), at the AlGaAs density.  [(label, n_m3, z0, z1), ...]"""
    if not (isinstance(depth, (int, float)) and math.isfinite(depth) and depth > 0): raise ValueError(f"barrier slab depth must be a finite number > 0 (got {depth!r}); a non-positive depth would silently drop both barriers")
    if not (isinstance(w, (int, float)) and math.isfinite(w) and w > 0): raise ValueError(f"well width must be > 0 (got {w!r})")
    regs = [("GaAs well", n_gaas_m3, 0.0, w)]
    n_seg = max(1, math.ceil(depth / segment * (1 - 1e-12)))          # every positive depth keeps at least one slab; no sliver from rounding
    for k in range(n_seg):
        a, b = k * segment, min((k + 1) * segment, depth)
        regs.append((f"AlGaAs barrier front [{-b*1e9:g},{-a*1e9:g}] nm", n_algaas_m3, -b, -a))
        regs.append((f"AlGaAs barrier back [{(w+a)*1e9:g},{(w+b)*1e9:g}] nm", n_algaas_m3, w + a, w + b))
    return regs


def model_from_numbers(n_cm2, w_nm, d_s_nm, n_d_cm2, gaas_cm3, algaas_cm3, depth_nm=200.0, name="numbers"):
    """A DisorderModel from explicit numbers (NOT from a sheet: for the normalisation / depth-cutoff studies; carries no provenance)."""
    w = w_nm * 1e-9
    sheet = dd.Sheet(name=name, n=n_cm2 * 1e4, d_s=d_s_nm * 1e-9, n_d=n_d_cm2 * 1e4, n_bg=None, bg_slab=None, temperature_K=0.0,
                     subband_type="square-well", width=w, corr_model="uncorrelated")
    return DisorderModel(name, sheet, background_regions(w, depth_nm * 1e-9, gaas_cm3 * 1e6, algaas_cm3 * 1e6), {}, (), None, {})


@dataclass
class DisorderModel:
    sample: str
    sheet: "dd.Sheet"
    bg_regions: list
    provenance: dict
    assumptions: tuple
    spec: Spec
    choices: dict = field(default_factory=dict)        # the RESOLVED value of every choice the model actually uses (scan values; 'central' replaced by its value)
    requested: dict = field(default_factory=dict)      # the caller's words, as given


def _member(name, value, scan, rel_tol=0.0):
    """The scan value that `value` equals EXACTLY (float equality; `rel_tol` > 0 only for a value the sheet calculates), else ChoiceError.  The ONE
    membership check every choice passes, 'central' included.  The returned number is the scan's own value (identical to what was asked for)."""
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ChoiceError(f"{name}: {value!r} is not a finite number")
    for s in scan:
        if float(value) == float(s) or (rel_tol > 0 and math.isclose(float(value), float(s), rel_tol=rel_tol, abs_tol=0.0)): return float(s)
    raise ChoiceError(f"{name}: {value!r} is not one of the declared scan values {scan}; the sheet allows exactly those values (or 'central')")


def _resolve(name, value, scan, central, rel_tol=0.0):
    """A choice value: a number EXACTLY equal to a declared scan value or the word 'central'.  'central' is resolved to the sheet's `central` (or the only
    scan value) and then passes the SAME scan-membership check as an explicit number: a `central` outside the scan is refused, never loaded."""
    if isinstance(value, str):
        if value != "central": raise ChoiceError(f"{name}: choice {value!r} is not a number or 'central'")
        if central is None and len(scan) != 1: raise ChoiceError(f"{name}: has no `central` value; choose a number from its scan {scan}")
        try: return _member(f"{name} (central)", central if central is not None else scan[0], scan, rel_tol), True
        except ChoiceError as e: raise ChoiceError(f"{e}; the sheet's `central` must lie in its declared scan") from None
    return _member(name, value, scan, rel_tol), False


def _index(value, scan):
    for i, s in enumerate(scan):
        if float(value) == float(s): return i
    raise ChoiceError(f"{value!r} not in {scan}")


def load_sheet(path, choices: dict | None = None) -> DisorderModel:
    """Build the dis-donors Sheet + background regions from sheet `path` (or a loaded sheets.Sheet) and EXPLICIT caller choices
    {hypothesis name: value or 'central'}.  Raises UnsupportedSample / ChoiceError; never defaults."""
    sh = path if isinstance(path, sheets.Sheet) else sheets.load(path)      # a loaded (validated) Sheet is accepted too
    sp = spec(sh); requested = dict(choices or {}); choices = dict(requested)
    used: set = set(); prov: dict = {}; resolved: dict = {}
    for cname in sh.calibrated:                 # a calibrated entry is FIXED: it takes no caller value (not even a repetition of its own)
        if cname in choices:
            raise ChoiceError(f"{sp.sample}: {cname} is a calibrated entry (fixed, kind = 'calibrated'); a caller value {choices[cname]!r} is refused, not recorded and not replaced")

    def pick(hname, scan, quantity, unit):
        if hname is None: raise AssertionError
        if hname not in choices: raise ChoiceError(f"{sp.sample}: choose {hname} ({quantity}) from its scan {scan} {unit} or 'central'; nothing is defaulted")
        h = sh.hypothesis(hname)
        v, central = _resolve(hname, choices[hname], scan, h.central)
        used.add(hname); resolved[hname] = v; return v, h, central

    def hyp_prov(h, v, central):
        return dict(status="hypothesis", source=h.name, value=v, note=("central of the declared scan" if central else "explicit choice from the declared scan"))

    # electron density
    if sp.density[0] is None:
        n_cm2 = sp.density[1][0]; prov["n"] = dict(status="stated", source=sh.input_record("electrons.n_per_cm2").source, value=n_cm2)
    else:
        n_cm2, h, c = pick(sp.density[0], sp.density[1], "electron density", "cm^-2"); prov["n"] = hyp_prov(h, n_cm2, c)
    # temperature (dis-donors uses T = 0 screening; the value is carried for tr-local)
    if sp.temperature[0] is None:
        t_mK = sp.temperature[1][0]; prov["temperature"] = dict(status="stated", source=sh.input_record("measurement.temperature_mK").source, value=t_mK)
    else:
        t_mK, h, c = pick(sp.temperature[0], sp.temperature[1], "temperature", "mK"); prov["temperature"] = hyp_prov(h, t_mK, c)
    # donor sheet
    if sp.donor_sheet[0] is None:
        nd_cm2 = sp.donor_sheet[1][0]; prov["n_d"] = dict(status="stated", source="inputs.structure.donor_sheet_density_per_cm2", value=nd_cm2)
    else:
        nd_cm2, h, c = pick(sp.donor_sheet[0], sp.donor_sheet[1], "total donor sheet density", "cm^-2"); prov["n_d"] = hyp_prov(h, nd_cm2, c)
    # donor distance: calculated from stated layers, or a chosen scan value
    hname, dscan, calc = sp.distance
    if calc is not None:
        d_nm = sh.calculated(calc).value
        prov["d_s"] = dict(status="calculated", source=f"calculated.{calc} (through {hname})", value=d_nm,
                           note=sh.calculated(calc).reference_plane)
        used.add(hname)
        if hname in choices:
            resolved[hname] = _resolve(hname, choices[hname], [d_nm], d_nm, rel_tol=1e-12)[0]    # a given choice must equal the calculated value (rel 1e-12: it is a sum of floats)
    else:
        d_nm, h, c = pick(hname, dscan, "donor distance from the well edge", "nm"); prov["d_s"] = hyp_prov(h, d_nm, c)
    # background densities
    if sp.bg_calibrated is not None:
        hc = sh.hypothesis(sp.bg_calibrated)
        gaas, algaas = float(hc.value), float(hc.value) * float(hc.params["barrier_over_well"])
        prov["background"] = dict(status="calibrated", source=f"calibrated on {hc.calibrated_on['label']} ({hc.calibrated_on['quantity']}; {hc.calibrated_on['source']})",
                                  value=(gaas, algaas), note="the calibrated quantity is no longer a check for this sample")
        used.add(sp.bg_calibrated)
    else:
        gname, aname = sp.bg_names
        for nme in (gname, aname):
            if nme not in choices: raise ChoiceError(f"{sp.sample}: choose {nme} (a PAIR is needed: both {gname} and {aname}); nothing is defaulted")
        (gaas, cg), (algaas, ca) = _resolve(gname, choices[gname], [p[0] for p in sp.bg_pairs], sh.hypothesis(gname).central), \
                                   _resolve(aname, choices[aname], [p[1] for p in sp.bg_pairs], sh.hypothesis(aname).central)
        ig, ia = _index(gaas, [p[0] for p in sp.bg_pairs]), _index(algaas, [p[1] for p in sp.bg_pairs])
        if ig != ia: raise ChoiceError(f"{sp.sample}: {gname}={gaas:g} and {aname}={algaas:g} are not a declared pair (pairs by index: {list(sp.bg_pairs)})")
        used.update((gname, aname)); resolved[gname], resolved[aname] = gaas, algaas
        prov["background"] = dict(status="hypothesis", source=f"{gname}, {aname}", value=(gaas, algaas), note=f"declared pair index {ig} of {list(sp.bg_pairs)}")
    unknown = set(choices) - used
    if unknown:
        raise ChoiceError(f"{sp.sample}: choices {sorted(unknown)} do not name a choosable hypothesis of this sheet (choosable here: "
                          f"{sorted(x for x in (sp.density[0], sp.temperature[0], sp.donor_sheet[0], sp.distance[0], *(sp.bg_names or ())) if x)})")
    w = sh.get_si("structure.well_width_nm")
    regions = background_regions(w, sp.barrier_depth_nm * 1e-9, gaas * 1e6, algaas * 1e6)
    sheet = dd.Sheet(name=sp.sample, n=n_cm2 * 1e4, d_s=d_nm * 1e-9, n_d=nd_cm2 * 1e4, n_bg=None, bg_slab=None, temperature_K=t_mK * 1e-3,
                     subband_type="square-well", width=w, corr_model=sp.donor_statistics,
                     measured_mu_cm2Vs=sh.input("electrons.mobility_cm2_per_Vs") if "electrons.mobility_cm2_per_Vs" in sh.inputs else None,
                     measured_tau_q_ps=sh.input("electrons.quantum_lifetime_ps") if "electrons.quantum_lifetime_ps" in sh.inputs else None)
    return DisorderModel(sp.sample, sheet, regions, prov, sp.carries, sp, resolved, requested)


# ----------------------------------------------------------------------------------------------- rates (dis-donors, imported)
_UNIT = {}
def _unit_rates(kind, s, region=None):
    """(rate_t, rate_q) per unit density for the remote sheet (per m^-2) or one background region (per m^-3); rates are linear in density."""
    import copy
    mat = materials()
    key = (kind, round(s.n, 3), round(s.width * 1e12), None if kind == "remote" else (region[2], region[3]),
           round(s.d_s * 1e12) if kind == "remote" else None, s.corr_model)
    if key not in _UNIT:
        if kind == "remote":
            lt = dd.lifetimes(lambda q: dd.S_remote(q, s, mat, n_d=1e15), s, mat); unit = 1e15
        else:
            sb = copy.copy(s); sb.bg_slab = (region[2], region[3]); unit = 1e20
            lt = dd.lifetimes(lambda q: dd.S_bg(q, sb, mat, n_bg=unit), sb, mat)
        _UNIT[key] = (lt["rate_t"] / unit, lt["rate_q"] / unit)
    return _UNIT[key]


def rates(model: DisorderModel, direct=False):
    """Remote + every background region.  Returns total/remote/background transport mobility [cm^2/Vs] and tau_q [ps] with the per-term rates.
    `direct=True` evaluates each term at its actual density (no linearity shortcut) — used by the tests to confirm the shortcut."""
    import copy
    mat = materials(); s = model.sheet; terms = {}
    if direct:
        lt = dd.lifetimes(lambda q: dd.S_remote(q, s, mat), s, mat); terms["remote"] = (lt["rate_t"], lt["rate_q"])
        for (lab, nbg, z0, z1) in model.bg_regions:
            sb = copy.copy(s); sb.n_bg = nbg; sb.bg_slab = (z0, z1)
            lt = dd.lifetimes(lambda q: dd.S_bg(q, sb, mat), sb, mat); terms[lab] = (lt["rate_t"], lt["rate_q"])
    else:
        rt, rq = _unit_rates("remote", s); terms["remote"] = (rt * s.n_d, rq * s.n_d)
        for reg in model.bg_regions:
            rt, rq = _unit_rates("bg", s, reg); terms[reg[0]] = (rt * reg[1], rq * reg[1])
    tot_t = sum(t[0] for t in terms.values()); tot_q = sum(t[1] for t in terms.values())
    bg_t = sum(v[0] for k, v in terms.items() if k != "remote")
    mu = lambda r: dd.E / (mat["m_star"] * r) * 1e4
    return dict(mu_total=mu(tot_t), mu_remote=mu(terms["remote"][0]), mu_bg=mu(bg_t) if bg_t > 0 else float("inf"), tau_q_ps=1e12 / tot_q,
                tau_q_remote_ps=1e12 / terms["remote"][1], remote_fraction_t=terms["remote"][0] / tot_t, terms=terms)
