"""Run independent chains and save per-block sufficient statistics."""
import argparse

import numpy as np

from sphere import ROOT, autocorrelation_factor, exact_energy, mean_error, radius, sample, write_csv


def run(args):
    output = ROOT / "runs/xv-cheap"
    for m in args.m:
        for n in args.sizes:
            groups = []
            for chain in range(args.chains):
                seed = args.seed + 100_000*m + 100*n + chain
                groups.append(sample(n, m, seed, args.burn, args.blocks,
                                     args.block_size, args.stride, args.dr))
            values, hist, accept = map(np.concatenate, zip(*groups))
            lengths = np.minimum(np.arange(hist.shape[1]+1)*args.dr, 2*radius(n,m))
            seeds = [args.seed + 100_000*m + 100*n + chain for chain in range(args.chains)]
            means = values.mean(axis=1)
            summary, error = mean_error(means)
            metadata = f"m={m}; N={n}; 2Q={m*(n-1)}; R={radius(n,m):.16g}; seeds={seeds}; "
            metadata += (f"burn_sweeps={args.burn}; chains={args.chains}; "
                         f"blocks_per_chain={args.blocks}; samples_per_block={args.block_size}; "
                         f"stride_sweeps={args.stride}; chord_bin_width={args.dr}; "
                         f"gaussian_proposal_sigma_times_R=1.15; "
                         f"energy_variance_inflation={autocorrelation_factor(values)[0]:.6g}; "
                         f"energy_se_32_64_128_256="
                         f"{[float(f'{mean_error(values[:, :, 0].reshape(-1, size).mean(axis=1))[1]:.6g}') for size in (32,64,128,256) if args.block_size % size == 0]}")
            write_csv(output / f"blocks-m{m}-n{n}.csv", "src/xv-cheap/run_mc.py + sphere.py",
                      metadata, "energy in E_C/electron; S1, S2, counts dimensionless; chord in ell_B",
                      ["chain", "block", "energy", "S1", "S2", "accepted",
                       *[f"pair_count_[{a:.8f},{b:.8f})" for a,b in zip(lengths[:-1], lengths[1:])]],
                      ([i//args.blocks, i%args.blocks, *row, a, *counts]
                       for i, (row, a, counts) in enumerate(zip(means, accept, hist))))
            exact = f", exact E={exact_energy(n,m):.9f}" if n <= 3 else ""
            print(f"m={m} N={n}: E={summary[0]:.9f}±{error[0]:.2g}{exact}, "
                  f"S1={summary[1]:.7f}±{error[1]:.2g}, "
                  f"acceptance={accept.sum()/(n*values.size/3*args.stride):.3f}, "
                  f"inefficiency={autocorrelation_factor(values)[0]:.2f}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m", nargs="+", type=int, default=[3,5])
    parser.add_argument("--sizes", nargs="+", type=int, required=True)
    parser.add_argument("--seed", type=int, default=128971)
    parser.add_argument("--chains", type=int, default=4)
    parser.add_argument("--burn", type=int, default=2000)
    parser.add_argument("--blocks", type=int, default=32)
    parser.add_argument("--block-size", type=int, default=256)
    parser.add_argument("--stride", type=int, default=2)
    parser.add_argument("--dr", type=float, default=0.08)
    run(parser.parse_args())
