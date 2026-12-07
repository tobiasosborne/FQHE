"""Signed finite-kappa residuals and first sampled margin crossings."""

import csv

from run import OUT, write_rows


def read(name):
    with (OUT/name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def predictions(rows, kappa, particles, ordered, gap):
    central = [float(r["energy_E_C"])+kappa*float(r["slope_E_C"]) for r in rows]
    lower = [e-kappa*float(r["slope_tail_minus"] or 0.) for e,r in zip(central, rows)]
    upper = [e+kappa*float(r["slope_tail_plus"] or 0.) for e,r in zip(central, rows)]
    angular = [int(r["angular_momentum"]) for r in rows]
    if ordered:
        angular = [l for _,l in sorted(zip(central, angular))]
        central.sort()
        lower.sort()
        upper.sort()
    if gap:
        return central[1]-central[0], lower[1]-upper[0], upper[1]-lower[0], angular[1]
    return central[0]/particles, lower[0]/particles, upper[0]/particles, angular[0]


def main():
    branches = {}
    for row in read("perturbative-branches.csv"):
        branches.setdefault((row["particles"], row["max_ll"]), []).append(row)
    bounds = {(r["particles"], float(r["kappa"])): r
              for r in read("finite-kappa-bounds.csv")}
    pairs = (("ground_energy_per_particle", "ground_E_C_per_particle", 0.0005),
             ("neutral_gap", "neutral_gap_E_C", 0.001))
    comparison, crossings = [], []
    for path in sorted(OUT.glob("direct-nmax-*.csv")):
        for direct in read(path.name):
            kappa = float(direct["kappa"])
            n, top = direct["particles"], direct["max_ll"]
            refined = bounds.get((n,kappa), direct) if top == "4" else direct
            for model, cutoff in (("matched_cutoff", top), ("sphere_48", "48"), ("mapped_plane", "-1")):
                for ordered in (False, True):
                    for quantity, base, margin in pairs:
                        gap = quantity == "neutral_gap"
                        linear, line_lower, line_upper, angular = predictions(
                            branches[(n,cutoff)], kappa, int(n), ordered, gap)
                        direct_value = float(direct[base])
                        error = direct_value-linear
                        if model == "matched_cutoff":
                            lower = upper = error
                        else:
                            if gap:
                                direct_minus = float(refined["gap_trunc_error_minus_E_C"])
                                direct_plus = float(refined["gap_trunc_error_plus_E_C"])
                            else:
                                direct_minus = float(refined["ground_trunc_upper_error_E_C_per_particle"])
                                direct_plus = 0.
                            lower = direct_value-direct_minus-line_upper
                            upper = direct_value+direct_plus-line_lower
                        comparison.append(dict(
                            filling=direct["filling"], particles=n, flux=direct["flux"], max_ll=top,
                            kappa=kappa, model=model, reorder_linear_levels=ordered,
                            observable=quantity, perturbative=linear, perturbative_L=angular,
                            direct=direct_value, direct_minus_perturbative=error,
                            residual_lower=lower, residual_upper=upper, absolute_margin=margin,
                            exceeds_margin=abs(error) >= margin,
                            enclosure_exceeds_margin=(lower > margin or upper < -margin)))
    if not comparison:
        raise RuntimeError("no direct spectra to summarize")
    grouped = {}
    for row in comparison:
        key = tuple(row[name] for name in
                    ("filling", "max_ll", "model", "reorder_linear_levels", "observable"))
        grouped.setdefault(key, []).append(row)
    for (filling, top, model, ordered, observable), rows in grouped.items():
        rows.sort(key=lambda row: row["kappa"])
        hit = next((i for i,row in enumerate(rows) if row["exceeds_margin"]), None)
        certified = next((r["kappa"] for r in rows if r["enclosure_exceeds_margin"]), "")
        crossings.append(dict(filling=filling, max_ll=top, model=model,
                              reorder_linear_levels=ordered, observable=observable,
                              margin=rows[0]["absolute_margin"],
                              last_sample_before_crossing=rows[hit-1]["kappa"] if hit else "",
                              first_sample_exceeding_margin=rows[hit]["kappa"] if hit is not None else "",
                              first_sample_exceeding_with_bound=certified,
                              scan_maximum=rows[-1]["kappa"]))
    write_rows(OUT/"comparison.csv", comparison)
    write_rows(OUT/"crossings.csv", crossings)


if __name__ == "__main__":
    main()
