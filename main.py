
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# band: (left shoulder, centre, right shoulder) in micrometres
BANDS = {
    "BD1400": (1.33, 1.42, 1.52), "BD1900": (1.85, 1.93, 2.07),
    "BD2100": (1.93, 2.13, 2.25), "BD2200": (2.12, 2.21, 2.26),
    "BD2300": (2.23, 2.31, 2.37), "BD2400": (2.30, 2.42, 2.54),
    "BD2500": (2.38, 2.51, 2.60),
}
# mineral: (bands that must be present, bands that must be absent)
RULES = {
    "Al phyllosilicate":    (["BD1900", "BD2200"], ["BD2300", "BD2100"]),
    "Fe/Mg smectite":       (["BD1900", "BD2300"], ["BD2500", "BD2200"]),
    "Mg carbonate":         (["BD2300", "BD2500"], ["BD2200"]),
    "Monohydrated sulfate": (["BD2100", "BD2400"], ["BD2200", "BD2300"]),
    "Polyhydrated sulfate": (["BD1900", "BD2400"], ["BD2100", "BD2200", "BD2300"]),
}

def window(wl, cube, centre, n=5):
    """Median of the n channels nearest `centre`."""
    idx = np.argsort(np.abs(wl - centre))[:n]
    if np.abs(wl[idx] - centre).min() > 0.02:
        raise ValueError(f"data do not cover {centre} um")
    return np.nanmedian(cube[..., idx], axis=-1), wl[idx].mean()

def band_depth(wl, cube, left, centre, right):
    """1 - R_centre / R_continuum, with a straight-line continuum."""
    (rl, wl_l), (rc, wl_c), (rr, wl_r) = (window(wl, cube, w) for w in (left, centre, right))
    frac = (wl_c - wl_l) / (wl_r - wl_l)
    return 1 - rc / (rl * (1 - frac) + rr * frac)

def classify(wl, cube, min_depth=0.015):
    """cube has shape (..., n_bands). Returns band depths and mineral masks."""
    use = (wl >= 1.0) & (wl <= 2.65)
    wl, cube = wl[use], cube[..., use]
    # Per-pixel noise from second differences (robust to smooth features)
    d2 = np.diff(cube, n=2, axis=-1) / np.nanmedian(cube, axis=-1, keepdims=True)
    noise = 1.4826 * np.nanmedian(np.abs(d2), axis=-1) / np.sqrt(6)
    threshold = np.maximum(min_depth, 3 * noise * np.sqrt(np.pi / 2 / 5 * 1.5))
    depth = {k: band_depth(wl, cube, *v) for k, v in BANDS.items()}
    present = {k: v > threshold for k, v in depth.items()}
    masks = {}
    for mineral, (need, veto) in RULES.items():
        m = np.ones(cube.shape[:-1], bool)
        for b in need:
            m &= present[b]
        for b in veto:
            m &= ~present[b]
        masks[mineral] = m
    return depth, masks

def synthetic():
    wl = np.arange(1.0, 2.65, 0.00655)
    feats = {  # (centre, sigma, depth)
        "Al phyllosilicate":    [(1.41, .025, .05), (1.92, .035, .09), (2.21, .022, .08)],
        "Fe/Mg smectite":       [(1.42, .025, .04), (1.92, .035, .09), (2.31, .025, .07)],
        "Mg carbonate":         [(1.92, .035, .05), (2.31, .030, .08), (2.51, .035, .09)],
        "Monohydrated sulfate": [(2.13, .060, .10), (2.42, .050, .07)],
        "Polyhydrated sulfate": [(1.43, .030, .06), (1.94, .045, .12), (2.43, .060, .07)],
        "Bland surface":        [],
    }
    rng = np.random.default_rng(1)
    spectra = []
    for f in feats.values():
        r = 0.22 + 0.01 * (wl - 1.8)
        for c, s, d in f:
            r = r * (1 - d * np.exp(-0.5 * ((wl - c) / s) ** 2))
        spectra.append(r + rng.normal(0, 0.0005, wl.size))
    return wl, np.array(spectra), list(feats)

def plot_spectra(wl, spectra, names, out="spectra.png"):
    plt.figure(figsize=(9, 6))
    for i, (s, name) in enumerate(zip(spectra, names)):
        plt.plot(wl, s / np.nanmedian(s) - 0.15 * i, label=name)
    plt.xlabel("wavelength [µm]"); plt.ylabel("scaled reflectance (offset)")
    plt.legend(fontsize=8); plt.tight_layout(); plt.savefig(out, dpi=150)

def report(name, depth, masks, i=()):
    found = [m for m, v in masks.items() if v[i]]
    bands = ", ".join(f"{k}={v[i]:.3f}" for k, v in depth.items() if v[i] > 0.015)
    print(f"{name:<22} -> {', '.join(found) or 'no match'}  [{bands}]")

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv"); ap.add_argument("--cube")
    ap.add_argument("--min-depth", type=float, default=0.015)
    a = ap.parse_args()

    if a.cube:
        import spectral
        img = spectral.open_image(a.cube)
        wl = np.array(img.metadata["wavelength"], float)
        if wl.max() > 100:                      # nanometres to micrometres
            wl /= 1000
        cube = np.array(img.load(), dtype=np.float32)
        cube[(cube >= 65000) | (cube <= 0)] = np.nan     # CRISM no-data
        _, masks = classify(wl, cube, a.min_depth)
        fig, axes = plt.subplots(1, len(masks), figsize=(4 * len(masks), 5))
        for ax, (name, m) in zip(axes, masks.items()):
            ax.imshow(m, cmap="magma", vmin=0, vmax=1, interpolation="nearest")
            ax.set_title(f"{name}\n{m.sum()} px", fontsize=9); ax.axis("off")
        fig.tight_layout(); fig.savefig("mineral_maps.png", dpi=200)
        print("Saved mineral_maps.png")
    elif a.csv:
        wl, r = np.loadtxt(a.csv, delimiter=",", skiprows=1, unpack=True)
        r[(r >= 65000) | (r <= 0)] = np.nan
        report(a.csv, *classify(wl, r, a.min_depth))
        plot_spectra(wl, [r], [a.csv])
    else:
        wl, spectra, names = synthetic()
        depth, masks = classify(wl, spectra, a.min_depth)
        for i, name in enumerate(names):
            report(name, depth, masks, i)
        plot_spectra(wl, spectra, names)

if __name__ == "__main__":
    main()
