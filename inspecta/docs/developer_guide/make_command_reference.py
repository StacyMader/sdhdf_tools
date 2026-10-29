"""Generate commands.tex, the command reference of the INSPECTA guide, from the tools themselves.

usage: python3 make_command_reference.py   (needs the installed tools in ../../bin, SDHDF_RUNTIME
                                            set or ../../runtime, rpfits2sdhdf and sdhdf_grid)

Each tool is run with -h and with no arguments; the output that lists more options is kept, with
start-up chatter, version/author lines and HDF5 error traces removed. The grouping and the one-line
summaries below are written by hand; the option text is the tool's own, so it stays current when
this script is rerun after a change. Tools with no usable help get the options their source
accepts (SOURCE_OPTS).
"""
import os
import re
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
INSPECTA = os.path.abspath(os.path.join(HERE, "..", ".."))
BIN = os.path.join(INSPECTA, "bin")
TOOLS = os.path.abspath(os.path.join(INSPECTA, ".."))
ENV = dict(os.environ, SDHDF_RUNTIME=os.environ.get("SDHDF_RUNTIME", os.path.join(INSPECTA, "runtime")))

# (group, [(tool, summary, status)]); status: "" | "legacy" | "project" | "do not use"
GROUPS = [
    ("Inspecting files", [
        ("sdhdf_describe", "Header and band summary of one or more files (-band, -cal, -dump, -history ...).", ""),
        ("sdhdf_checkFile", "Quick check of a file's metadata and data layout.", ""),
        ("sdhdf_quickdump", "Writes spectra (or noise-source data) as text.", ""),
        ("sdhdf_statistics", "Statistics of the spectra (mean, rms ...) per band.", ""),
        ("sdhdf_identify", "Selects files by source, receiver, position ... and pairs ON/OFF pointings.", ""),
        ("sdhdf_listLines", "Lists the rest frequencies of spectral lines in a frequency range.", ""),
    ]),
    ("Selecting and reshaping data", [
        ("sdhdf_extractBand", "Extracts sub-bands (-b, repeatable) or a frequency range (-zoom) into a new file.", ""),
        ("sdhdf_extractDump", "Extracts selected spectral dumps.", ""),
        ("sdhdf_modify", "Time/frequency averaging (-T, -fav ...), LSR/barycentric Doppler correction (-lsr_regrid, -lsr_regrid_sinc ...), Apollo/scale fixes.", ""),
        ("sdhdf_join", "Joins files (e.g. bands recorded in separate files) into one.", ""),
        ("sdhdf_joinBands", "Joins one band recorded in separate time chunks.", ""),
        ("sdhdf_joinFiles", "Combines files into one, changing only the metadata.", ""),
        ("sdhdf_weightSpectra", "Spectrum at a sky position (-ra, -dec) from scanning data: the dumps averaged with a Gaussian beam weight.", ""),
    ]),
    ("Flagging", [
        ("sdhdf_autoFlag", "Automatic flagging: persistent and transient RFI lists from the runtime directory, band edges.", ""),
        ("sdhdf_flag", "Interactive flagging of spectra (PGPLOT).", ""),
        ("sdhdf_rfiTime", "RFI occupancy as a function of time.", ""),
    ]),
    ("Calibration", [
        ("sdhdf_calibrate", "Noise-source calibration: to Jy with a .fluxcal file (-fluxcal auto|nearest|file) or to K with the noise-source Tcal (-tcal); flags and interpolates over bad noise-source channels; optional ITU-R opacity correction.", ""),
        ("sdhdf_primaryFluxCal", "Makes a .fluxcal file from ON/OFF pointings of 1934-638/0407-658 (or a model), or measures a source against one (-scal).", ""),
        ("sdhdf_fetchFluxcal", "Downloads the published Parkes UWL .fluxcal files into the runtime directory.", ""),
        ("sdhdf_referenced", "Signal/reference calibration of RPFITS conversions: (S-R)/R x Tsys per dump, from the RPFITS reference dumps and system temperature.", ""),
        ("sdhdf_fluxScale", "Multiplies each band and polarisation by a factor from a CSV (nearest epoch, receiver and frequency): Jy/K, 1/eta_MB (T_MB) or opacity.", ""),
        ("sdhdf_beamFit", "Gaussian fits to cross scans: beam widths, pointing offsets, gain, efficiencies, SEFD; Jy/K and 1/eta_MB tables (-csv, -csvTmb); planets with disk dilution; -plot.", ""),
        ("sdhdf_applyCal", "Applies a stored calibration solution.", ""),
        ("sdhdf_fluxDensity", "Flux-density scaling factors from a primary calibrator.", ""),
        ("sdhdf_gainCurve", "Gain as a function of elevation.", ""),
        ("sdhdf_tsys", "Processes and views the noise-source data (system temperature).", "legacy"),
        ("sdhdf_calibrateOld", "Earlier calibration program, kept for reference.", "legacy"),
        ("sdhdf_calProc", "Noise-source processing test code.", "do not use"),
    ]),
    ("Combining and analysing spectra", [
        ("sdhdf_onoff", "ON-OFF difference (-subtract) or (ON-OFF)/OFF quotient; OFF bands matched by frequency.", ""),
        ("sdhdf_sum", "Sums or averages spectra: mean (-divN), rms weighting over line-free ranges, per-channel clipping; bands matched by frequency.", ""),
        ("sdhdf_fitBaseline", "Baseline removal: polynomial families, arPLS, multi-sine; line ranges excluded; per dump or time-averaged.", ""),
        ("sdhdf_lineFit", "Gaussian and hyperfine line fits (NH3, joint (1,1)+(2,2) with Trot/Tkin), in velocity or frequency; model output for plotting.", ""),
        ("sdhdf_model", "Models spectra and baselines.", ""),
        ("sdhdf_pointing", "Pointing offsets from five-point/cross observations.", "legacy"),
    ]),
    ("Mapping", [
        ("sdhdf_map", "Quick-look map of scanning data (power per dump on a grid).", ""),
        ("sdhdf_plotScan", "Plots a scanning observation.", ""),
    ]),
    ("Plotting", [
        ("sdhdf_plotSpectrum", "Interactive spectrum plot.", ""),
        ("sdhdf_plotMultiSpec", "Several spectra on one plot, with baselines and Stokes options.", ""),
        ("sdhdf_plotWide", "The full UWL band (all sub-bands) in one plot.", ""),
        ("sdhdf_plotNoiseCal", "Plots the noise-source (calibrator) data.", ""),
        ("sdhdf_quicklook", "Quick look at a spectrum.", ""),
        ("sdhdf_waterfall", "Waterfall (time-frequency) plots.", ""),
    ]),
    ("Format conversion", [
        ("sdhdf_convertTo", "SDHDF to SDFITS (and other formats).", ""),
        ("sdhdf_convertFromFITS", "FITS to SDHDF.", ""),
        ("sdhdf_convertFromPsr", "Filterbank or PSRFITS to SDHDF.", ""),
        ("sdhdf_convertToPSRFITS", "SDHDF to PSRFITS.", ""),
        ("sdhdf_convertPulsarSearchMode", "Pulsar search-mode data to SDHDF.", ""),
        ("sdhdf_plotPulsar", "Plots a pulsar signal.", ""),
        ("sdhdf_plotPulsarSearch", "Plots pulsar search-mode data.", ""),
    ]),
    ("Simulation and project-specific", [
        ("sdhdf_simulate", "Simulates SDHDF files from a parameter file.", ""),
        ("sdhdf_processBWS", "Spectral-line processing of the Baade's Window survey.", "project"),
    ]),
]

EXTERNAL = [
    ("rpfits2sdhdf", os.path.join(TOOLS, "rpfits2sdhdf", "bin", "rpfits2sdhdf"),
     "RPFITS to SDHDF 4.0 (Parkes legacy data): per-dump J2000 positions from the RPFITS u,v, "
     "system temperature (legacy_tsys) and signal/reference flags (legacy_obstype) for sdhdf_referenced, "
     "DFB3/DFB4 renormalisation, receiver from $RECEIVER_CONFIG_CSV. Not in inspecta/bin: built in "
     "sdhdf_tools/rpfits2sdhdf."),
    ("sdhdf_grid", os.path.join(TOOLS, "sdhdf_grid", ".venv", "bin", "sdhdf_grid"),
     "Python gridder (gridzilla-style): grids scanning data into FITS cubes (equatorial, Galactic or "
     "Az/El), with a YAML configuration (beam, kernel, statistic, spectral axis). In sdhdf_tools/sdhdf_grid."),
]

SOURCE_OPTS = {
    "sdhdf_join": "-o <file> (output); input files on the command line.",
    "sdhdf_joinBands": "-o <file> (output); input files on the command line.",
    "sdhdf_joinFiles": "-o <file> (output); input files on the command line.",
    "sdhdf_plotPulsar": "-f <file>.",
    "sdhdf_plotPulsarSearch": "-f <file>.",
    "sdhdf_pointing": "-raf, -rab, -decf, -decb (the four offset files), -i.",
    "sdhdf_tsys": "-sb / -b <band>; files on the command line.",
    "sdhdf_calProc": "files on the command line.",
    "sdhdf_processBWS": "none (reads cleanRegions.dat and the files of the survey).",
    "sdhdf_gainCurve": "files on the command line.",
    "sdhdf_weightSpectra": "-ra, -dec (the position), -band <n>, -o <file>; files on the command line.",
}

NOISE = re.compile(r"^(Starting|Allocating memory|Checking -h|Number of files|Opening file|Unable to open|"
                   r"WARNING: We do not have|INSPECTA version|sdhfProc version|[Aa]uthors?:|HDF5-DIAG|\s+#\d+:|"
                   r"\s+major:|\s+minor:)")


def run(cmd):
    try:
        # in a scratch directory: some programs run with no arguments write files
        with tempfile.TemporaryDirectory() as tmp:
            p = subprocess.run(cmd, capture_output=True, timeout=20, env=ENV, stdin=subprocess.DEVNULL, cwd=tmp)
        return (p.stdout + p.stderr).decode("utf-8", "replace")
    except (subprocess.TimeoutExpired, FileNotFoundError):
        return ""


def nopts(text):
    if re.search(r"HDF5-DIAG|nable to open", text):
        return -1
    return sum(1 for line in text.splitlines() if re.match(r"^\s*-\w", line))


def helptext(path, flag="-h"):
    a, b = run([path, flag]), run([path])
    text = a if nopts(a) >= nopts(b) else b
    lines = [l.rstrip().replace(BIN + "/", "").replace(path, os.path.basename(path)).replace("\t", "    ")
             for l in text.splitlines() if not NOISE.match(l)]
    # drop leading blank lines and the "name vX.Y" banner; squeeze blank runs
    out = []
    for l in lines:
        if not out and (not l.strip() or re.match(r"^\S+:?\s+v\d", l)):
            continue
        if not l.strip() and out and not out[-1].strip():
            continue
        out.append(l)
    while out and not out[-1].strip():
        out.pop()
    text = "\n".join(out)
    # keep only a real help text: options listed, or a usage line (not run-time output)
    return text if nopts(text) > 0 or re.search(r"[Uu]sage|^Use:", text, re.M) else ""


def tex(s):
    return (s.replace("\\", r"\textbackslash{}").replace("&", r"\&").replace("%", r"\%").replace("$", r"\$")
            .replace("#", r"\#").replace("_", r"\_").replace("{", r"\{").replace("}", r"\}")
            .replace("~", r"\textasciitilde{}").replace("^", r"\textasciicircum{}")
            .replace("<", r"\textless{}").replace(">", r"\textgreater{}"))


def entry(name, summary, status, text, src_opts=None):
    badge = {"legacy": " \\emph{(legacy)}", "project": " \\emph{(project-specific)}",
             "do not use": " \\emph{(do not use)}"}.get(status, "")
    s = [f"\\subsection*{{\\texttt{{{tex(name)}}}{badge}}}", f"\\addcontentsline{{toc}}{{subsection}}{{{tex(name)}}}",
         tex(summary)]
    if text:
        s += ["\\begin{lstlisting}", text, "\\end{lstlisting}"]
    elif src_opts:
        s += [f"\\par\\noindent\\emph{{No help text; options accepted (from the source):}} \\texttt{{{tex(src_opts)}}}"]
    else:
        s += ["\\par\\noindent\\emph{No help text.}"]
    return "\n".join(s) + "\n"


listed = {t for _, tools in GROUPS for t, _, _ in tools}
missing = sorted(set(os.listdir(BIN)) - listed)
out = ["% Generated by make_command_reference.py - do not edit by hand\n"]
for group, tools in GROUPS:
    out.append(f"\\section{{{group}}}\n")
    for name, summary, status in tools:
        path = os.path.join(BIN, name)
        if not os.path.exists(path):
            continue
        out.append(entry(name, summary, status, helptext(path), SOURCE_OPTS.get(name)))
out.append("\\section{Outside inspecta/bin}\n")
for name, path, summary in EXTERNAL:
    out.append(entry(name, summary, "", helptext(path, "--help" if name == "sdhdf_grid" else "-h")))
if missing:
    out.append("\\section{Other tools}\n")
    for name in missing:
        out.append(entry(name, "(not yet described)", "", helptext(os.path.join(BIN, name))))
open(os.path.join(HERE, "commands.tex"), "w").write("\n".join(out))
print(f"wrote commands.tex: {len(listed)} grouped tools, {len(missing)} ungrouped: {missing}")
