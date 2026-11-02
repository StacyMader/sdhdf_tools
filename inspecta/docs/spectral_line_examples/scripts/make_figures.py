"""Figures for the worked examples, from the outputs in $WORK.

usage: make_figures.py <figure directory>
"""
import csv
import os
import sys

import matplotlib
import matplotlib.dates

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

W = os.environ["WORK"]
OUT = sys.argv[1]
C1, C2, INK, MUTED = "#2a78d6", "#eb6834", "#222222", "#888888"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.grid": True, "grid.color": "#e5e5e5", "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.2,
                     "legend.frameon": False, "savefig.bbox": "tight"})


def load_model(name):
    """sdhdf_lineFit -model: blocks of 'freq x data model residual'."""
    d = np.loadtxt(name, comments="#")
    return d[:, 1], d[:, 2], d[:, 3]


def save(fig, name):
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)


# Example 2: S_cal from this session's 1934-638 against the nearest published table
sys.path.insert(0, os.path.dirname(__file__))
own = fits.open(f"{W}/ex02/uwl_221018_033825.fluxcal")["FLUX_CAL"].data[0]
pubname = open(f"{W}/ex02/compare.txt").readline().split("published:")[1].split()[0]
pub = fits.open(os.path.join(os.environ["SDHDF_RUNTIME"], "observatory/parkes/calibration/UWL", pubname))["FLUX_CAL"].data[0]
fig, axs = plt.subplots(1, 5, figsize=(7.2, 2.3), sharey=True, gridspec_kw={"wspace": 0.08})
for ax, lo in zip(axs, (704, 1344, 1600, 3136, 3264)):
    for t, col, lab in ((pub, C2, f"published ({pubname[4:17]})"), (own, C1, "this session (Example 2)")):
        f = t["DAT_FREQ"]
        s = np.asarray(t["S_CAL"], float).reshape(2, len(f)).mean(0) / 1000
        m = (t["DAT_WTS"] > 0) & (f >= lo) & (f < lo + 128)
        ax.plot(f[m], s[m], ".", ms=2.5, color=col, label=lab)
    ax.set_xlim(lo, lo + 128)
    ax.set_xticks([lo + 32, lo + 96])
axs[0].set_ylabel("S$_{cal}$ (Jy, mean of AA, BB)")
axs[0].set_ylim(0.6, 2.0)
axs[2].set_xlabel("Frequency (MHz)")
h, l = axs[1].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=2, fontsize=7, markerscale=3, bbox_to_anchor=(0.5, 1.08))
save(fig, "fluxcal.pdf")

# Example 3: OH 1667 and CH 3335 towards g300.85-8.89
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6))
for ax, name, title in zip(axs, ("oh", "ch"), ("OH 1667 MHz", "CH 3335 MHz")):
    x, y, m = load_model(f"{W}/ex03/{name}.model")
    ax.step(x, y, where="mid", color=C1, lw=0.8, label="ON$-$OFF, 10 pairs")
    ax.plot(x, m, color=C2, label="Gaussian fit")
    ax.set_xlim(-6, 12)
    ax.set_title(title, fontsize=9, color=INK)
    ax.set_xlabel("v$_{LSR}$ (km/s, radio)")
axs[0].set_ylabel("Flux density (Jy)")
axs[0].legend(fontsize=7)
save(fig, "uwl_lines.pdf")

# Example 8: HI
x, y, m = load_model(f"{W}/ex08/hi.model")
fig, ax = plt.subplots(figsize=(4.6, 2.6))
ax.step(x, y, where="mid", color=C1, lw=0.8, label="g302.13$-$8.33, 3 min")
ax.plot(x, m, color=C2, label="two Gaussians")
ax.set_xlabel("v$_{LSR}$ (km/s, radio)")
ax.set_ylabel("T$_A$ (K)")
ax.legend(fontsize=7)
save(fig, "hi.pdf")

# Example 5: NH3 (1,1) + (2,2), joint hyperfine fit, main-beam temperature
x, y, m = load_model(f"{W}/ex05/nh3_tmb.model")
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), sharey=True, gridspec_kw={"width_ratios": [1, 1]})
off22 = 299792.458 * (1 - 23722.6333 / 23694.4955)  # (2,2) on the (1,1) velocity axis
for ax, c, title in zip(axs, (0.0, off22), ("NH$_3$(1,1)", "NH$_3$(2,2)")):
    sel = np.abs(x - c - 5) < 30
    ax.step(x[sel] - c, y[sel], where="mid", color=C1, lw=0.8, label="MMS10, 3 epochs")
    ax.plot(x[sel] - c, m[sel], color=C2, label="joint hyperfine fit")
    ax.set_title(title, fontsize=9, color=INK)
    ax.set_xlabel("v$_{LSR}$ (km/s, radio)")
axs[0].set_ylabel("T$_{MB}$ (K)")
axs[0].legend(fontsize=7, loc="upper left")
save(fig, "nh3.pdf")

# Example 6: 1934-638 beam widths and efficiencies (1.4-3.3 GHz; SB0 is RFI-dominated)
rows = []
summ = False
for line in open(f"{W}/ex06/beamfit.txt"):
    if line.startswith("# Summary"):
        summ = True
    elif summ and not line.startswith("#") and line.strip():
        p = line.split()
        rows.append((float(p[0]), p[1], float(p[2]), float(p[3]), float(p[11]), float(p[12])))
rows = [r for r in rows if r[0] > 1000]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6))
f = np.array([r[0] for r in rows])
fl = np.linspace(1300, 3450, 50)
axs[0].plot(fl, 1.22 * 299.792458 / fl / 64 * 180 / np.pi * 60, color=MUTED, lw=0.8, ls="--", label="1.22 $\\lambda$/64 m")
axs[0].plot(f, [r[2] for r in rows], "o", ms=4, color=C1, label="EW (RA)")
axs[0].plot(f, [r[3] for r in rows], "s", ms=4, mfc="none", color=C2, label="NS (Dec)")
axs[0].set_ylabel("FWHM (arcmin)")
axs[1].plot(f, [r[4] for r in rows], "o", ms=4, color=C1, label="$\\eta_A$")
axs[1].plot(f, [r[5] for r in rows], "s", ms=4, mfc="none", color=C2, label="$\\eta_{MB}$")
axs[1].set_ylim(0, 1)
for ax in axs:
    ax.set_xlabel("Frequency (MHz)")
    ax.legend(fontsize=7)
save(fig, "beam_uwl.pdf")

# Example 4: Jupiter Jy/K per epoch
rows = list(csv.DictReader(open(f"{W}/ex04/jupiter_jy.csv")))
fig, ax = plt.subplots(figsize=(4.6, 2.5))
for fq, col, mk in (("23769.984", C1, "o"), ("24139.996", C2, "s")):
    r = [x for x in rows if x["freq_mhz"] == fq]
    t = [np.datetime64(x["epoch"]) for x in r]
    ax.plot(t, [float(x["factor_avg_jy_per_k"]) for x in r], mk, ms=4, color=col, mfc=col if mk == "o" else "none",
            label=f"{float(fq) / 1000:.2f} GHz")
ax.set_ylabel("Jy / K")
ax.set_ylim(0, 15)
ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%m-%d"))
ax.set_xlabel("2010 (UT date)")
ax.legend(fontsize=7)
save(fig, "jupiter.pdf")

# Example 7: MMS13 H2O map, peak channel, and the spectrum at the peak
h = fits.open(f"{W}/ex07/mms13_h2o_eq.fits")[0]
d = np.nan_to_num(h.data.squeeze())
k, j, i = np.unravel_index(np.argmax(d), d.shape)
w = WCS(h.header)
fig = plt.figure(figsize=(7.2, 3.0))
ax = fig.add_subplot(1, 2, 1, projection=w.celestial)
im = ax.imshow(np.where(h.data.squeeze()[k] == 0, np.nan, h.data.squeeze()[k]), origin="lower", cmap="Blues")
ax.coords[0].set_axislabel("RA (J2000)")
ax.coords[1].set_axislabel("Dec (J2000)")
ax.grid(False)
fig.colorbar(im, ax=ax, label="Jy/beam", shrink=0.8)
spec = w.spectral.pixel_to_world_values(np.arange(d.shape[0]))
v = 299792.458 * (1 - np.asarray(spec) / 22235.080e6)
ax2 = fig.add_subplot(1, 2, 2)
ax2.step(v, d[:, j, i], where="mid", color=C1, lw=0.8)
ax2.set_xlabel("v$_{LSR}$ (km/s, radio)")
ax2.set_ylabel("Jy")
ax2.set_xlim(-20, 25)
fig.subplots_adjust(wspace=0.45)
save(fig, "map_h2o.pdf")
# Example 9: UWL map of 1934-638 in the Az/El frame, two bands, in dB below the peak
if os.path.exists(f"{W}/ex09/map1934_SB0.fits"):
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3))
    for ax, band, label in zip(axs, ("SB0", "SB7"), ("1344-1472 MHz", "2240-2368 MHz")):
        h = fits.open(f"{W}/ex09/map1934_{band}.fits")[0]
        d = h.data.squeeze().astype(float)
        img = np.nanmedian(np.where(np.isfinite(d) & (d != 0), d, np.nan), axis=0)
        ny, nx = img.shape
        x0 = (1 - h.header["CRPIX1"]) * h.header["CDELT1"] * 60
        x1 = (nx - h.header["CRPIX1"]) * h.header["CDELT1"] * 60
        y0 = (1 - h.header["CRPIX2"]) * h.header["CDELT2"] * 60
        y1 = (ny - h.header["CRPIX2"]) * h.header["CDELT2"] * 60
        db = 10 * np.log10(np.clip(img / np.nanmax(img), 1e-3, None))
        im = ax.imshow(db, origin="lower", extent=(x0, x1, y0, y1), cmap="viridis", vmin=-25, vmax=0)
        ax.contour(db, levels=[-20, -10, -3], colors="w", linewidths=0.5, origin="lower", extent=(x0, x1, y0, y1))
        ax.set_xlim(-60, 60)
        ax.set_ylim(-60, 60)
        ax.set_title(label, fontsize=9)
        ax.set_xlabel("cross-elevation offset (arcmin)")
    axs[0].set_ylabel("elevation offset (arcmin)")
    fig.colorbar(im, ax=axs, label="dB below the peak", shrink=0.85)
    save(fig, "map_1934.pdf")

# Example 10: Orion KL H2O masers (13mm): the peak channel, and the spectrum at the peak
if os.path.exists(f"{W}/ex10/orionkl_h2o.fits"):
    h = fits.open(f"{W}/ex10/orionkl_h2o.fits")[0]
    d = h.data.squeeze().astype(float)
    w = WCS(h.header)
    k, j, i = np.unravel_index(np.nanargmax(d), d.shape)
    fig = plt.figure(figsize=(7.2, 3.0))
    ax = fig.add_subplot(1, 2, 1, projection=w.celestial)
    im = ax.imshow(d[k], origin="lower", cmap="Blues")
    ax.coords[0].set_axislabel("RA (J2000)")
    ax.coords[1].set_axislabel("Dec (J2000)")
    ax.grid(False)
    fig.colorbar(im, ax=ax, label="Jy/beam", shrink=0.8)
    v = np.asarray(w.spectral.pixel_to_world_values(np.arange(d.shape[0]))) / 1e3
    ax2 = fig.add_subplot(1, 2, 2)
    ax2.step(v, d[:, j, i], where="mid", color=C1, lw=0.8)
    ax2.set_xlabel("v$_{LSR}$ (km/s, radio)")
    ax2.set_ylabel("Jy")
    ax2.set_xlim(-30, 40)
    fig.subplots_adjust(wspace=0.45)
    save(fig, "map_orionkl.pdf")

# Example 11: 1934-638 rise to set: flux/model against elevation, Q/I and U/I against parallactic
# angle, per band (mean of the ON-R1 and ON-R2 results of each scan)
if os.path.exists(f"{W}/ex11/riseset.csv"):
    rows = list(csv.DictReader(open(f"{W}/ex11/riseset.csv")))
    bands = sorted({r["band"] for r in rows}, key=lambda b: float(next(r["freq_mhz"] for r in rows if r["band"] == b)))
    cols = plt.cm.Blues(np.linspace(0.35, 1.0, len(bands)))
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw={"wspace": 0.38})
    for band, col in zip(bands, cols):
        per = {}
        for r in rows:
            if r["band"] == band:
                per.setdefault(r["scan"], []).append(r)
        el = np.array([float(v[0]["el"]) for v in per.values()])
        pa = np.array([float(v[0]["pa"]) for v in per.values()])
        mean = lambda k: np.array([np.mean([float(x[k]) for x in v]) for v in per.values()])
        lab = f"{float(per[next(iter(per))][0]['freq_mhz']):.0f} MHz"
        axs[0].plot(el, mean("I_over_model"), "o", ms=2.5, color=col, label=lab)
        o = np.argsort(pa)
        axs[1].plot(pa[o], 100 * mean("Q_over_I")[o], "-o", ms=2, lw=0.6, color=col)
        axs[2].plot(pa[o], 100 * mean("U_over_I")[o], "-o", ms=2, lw=0.6, color=col)
    axs[0].set_xlabel("elevation (deg)")
    axs[0].set_ylabel("S / Reynolds (1994) model")
    axs[0].set_ylim(0.95, 1.05)
    for ax, t in zip(axs[1:], ("Q/I (%)", "U/I (%)")):
        ax.set_xlabel("parallactic angle (deg)")
        ax.set_ylabel(t)
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=len(bands), fontsize=7,
               markerscale=2, bbox_to_anchor=(0.5, 1.06), handletextpad=0.2, columnspacing=0.8)
    save(fig, "riseset_1934.pdf")

print("figures written to", OUT)
