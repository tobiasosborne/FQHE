"""Estimate an apparent SdH lifetime from the Chung Fig. 3(a) low-field trace."""

import numpy as np
from scipy.constants import e, h, hbar, k
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from scipy.stats import linregress

from calibrate_chung import RUN, SAMPLE, disorder, sheets

TRACE = SAMPLE.with_name("rxx.csv")
PEAK_WINDOW = (0.091, 0.139)
FIT_WINDOWS = ((0.094, 0.133), (0.096, 0.128), (0.103, 0.133), (0.094, 0.120))


def oscillation_envelope(field, resistance, frequency):
    peaks, _ = find_peaks(resistance, prominence=0.11)
    lo, hi = PEAK_WINDOW
    peaks = peaks[(lo < field[peaks]) & (field[peaks] < hi)]
    cycles = np.arange(len(peaks))[::-1]

    def phase_residual(parameters):
        offset, phase = parameters
        return frequency / (field[peaks] - offset) - phase - cycles

    phase_fit = least_squares(phase_residual, (0.0, 0.0))
    offset = phase_fit.x[0]
    rms_corrected = np.sqrt(np.mean(phase_fit.fun**2))
    rms_nominal = np.std(frequency / field[peaks] - cycles)

    field_centres, amplitudes, harmonic_amplitudes = [], [], []
    for left, peak, right in zip(peaks, peaks[1:], peaks[2:]):
        lo = left + np.argmin(resistance[left:peak])
        hi = peak + np.argmin(resistance[peak:right])
        centre = field[peak]
        baseline = np.interp(centre, field[[lo, hi]], resistance[[lo, hi]])
        field_centres.append(centre)
        amplitudes.append((resistance[peak] - baseline) / 2)

        inv_field = 1 / (field[lo:hi + 1] - offset) - 1 / (centre - offset)
        phase = 2 * np.pi * frequency * inv_field
        design = np.column_stack((np.ones_like(phase), inv_field, np.cos(phase), np.sin(phase)))
        _, _, cosine, sine = np.linalg.lstsq(design, resistance[lo:hi + 1], rcond=None)[0]
        harmonic_amplitudes.append(np.hypot(cosine, sine))

    return (np.array(field_centres), np.array(amplitudes), np.array(harmonic_amplitudes),
            offset, rms_corrected, rms_nominal)


def dingle_fit(field, amplitude, window, offset, mass, temperature):
    lo, hi = window
    mask = (lo <= field) & (field <= hi)
    x = 1 / (field[mask] - offset)
    thermal = 2 * np.pi**2 * k * temperature * mass * x / (hbar * e)
    y = np.log(amplitude[mask] * np.sinh(thermal) / thermal)
    regression = linregress(x, y)
    lifetime = -np.pi * mass / (e * regression.slope) * 1e12
    stderr = lifetime * abs(regression.stderr / regression.slope)
    return x, y, regression, lifetime, stderr


def save_plot(x, y, fit, lifetime, stderr, *, offset):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.3, 3.5), layout="constrained")
    ax.set(title="Chung T-B low-field SdH envelope",
           xlabel=rf"$1/(B-{offset * 1e3:.1f}\,\mathrm{{mT}})$  (T$^{{-1}}$)",
           ylabel=r"$\ln[A\,\sinh(X)/(X\,\Omega)]$")
    ax.scatter(x, y, label="Peak-to-trough amplitudes", color="#173f74", zorder=3)
    x_fit = np.array([x.min(), x.max()])
    ax.plot(x_fit, fit.intercept + fit.slope * x_fit, color="#b84a28",
            label=rf"Linear fit, $\tau_{{q,\mathrm{{app}}}}$ = {lifetime:.2f} ± {stderr:.2f} ps")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", frameon=False)
    fig.savefig(RUN / "dingle.png", dpi=170)
    plt.close(fig)


def main():
    sheet = sheets.load(SAMPLE)
    mass = disorder.materials()["m_star"]
    temperature = sheet.input_si("measurement.temperature_mK")
    frequency = h * sheet.input_si("electrons.n_per_cm2") / (2 * e)
    with TRACE.open() as trace:
        next(line for line in trace if not line.startswith("#"))
        field, resistance = np.loadtxt(trace, delimiter=",", unpack=True)

    centres, envelope, harmonic, offset, rms_corrected, rms_nominal = oscillation_envelope(
        field, resistance, frequency
    )
    print(f"F = {frequency:.5f} T, fitted field offset = {offset * 1e3:.3f} mT")
    print(f"Phase RMS in cycles: corrected {rms_corrected:.4f}, nominal {rms_nominal:.4f}")
    print("B window (T)   A method           offset (mT)   N     slope (T)     R²     tau_q ± SE (ps)")
    for window in FIT_WINDOWS:
        for label, amplitude, shift in (
            ("peak-to-trough", envelope, offset), ("local sinusoid", harmonic, offset),
            ("peak-to-trough", envelope, 0.0),
        ):
            x, y, fit, tau, se = dingle_fit(centres, amplitude, window, shift, mass, temperature)
            print(f"{window[0]:.3f}–{window[1]:.3f}    {label:15} {shift * 1e3:11.3f}   {len(x):2}"
                  f"  {fit.slope:11.4f}  {fit.rvalue**2:6.3f}     {tau:.3f} ± {se:.3f}")

    save_plot(*dingle_fit(centres, envelope, FIT_WINDOWS[0], offset, mass, temperature), offset=offset)


if __name__ == "__main__":
    main()
