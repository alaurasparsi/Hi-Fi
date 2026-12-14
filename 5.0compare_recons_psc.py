#!/usr/bin/env python
# to be used as follows:
# python compare_recons_psc.py --subs 01 02 06 15 --recon d0p5_r2p5 d1_r10 d0p5_d2p5 --bins 40 --atlas ../derivatives/templates/Schaefer200_MNI.nii.gz

"""Overlay the visual-network PSC of one subject across different recon parameters.

One set of outputs per subject:
  *_VIS_network.png    mean over visual ROIs (+/- SEM across ROIs), one panel per binning, one line per recon
  *_VIS_topN.png       the top visual ROIs (rows) x binnings (columns), one line per recon
  *_VIS_topN.csv       ROI ranking and peak PSC for every recon and binning
  *_VIS_timecourses.csv

The same parcels are used for every recon and binning, so differences between lines are not caused by
different ROIs.

"""
import argparse
import csv
import re
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]     # one colour per recon
RECON_RE = re.compile(r"^d\d+(?:p\d+)?_[rd]\d+(?:p\d+)?$")           # e.g. d1_r10, d0p5_r2p5, d0p5_d2p5


# ----------------------------------------------------------------------------- files and labels
def psc_file(deriv, sub, recon, b):
    return (Path(deriv) / f"sub-{sub}" / "reg" /
            f"sub-{sub}_GRE_phase-binned_{recon}_bins-{b}_bold_200Schaefer_psc.txt")


def bold_atlas_file(deriv, sub, recon, b):
    return (Path(deriv) / f"sub-{sub}" / "reg" /
            f"sub-{sub}_GRE_phase-binned_{recon}_bins-{b}_bold_Schaefer2bold.nii.gz")


def read_label_table(path):
    """Schaefer label table -> (ids, names)."""
    ids, names = [], []
    for line in Path(path).read_text().splitlines():
        p = line.split()
        if len(p) >= 2 and p[0].isdigit() and not p[1].isdigit():
            ids.append(int(p[0]))
            names.append(p[1])
        elif len(p) == 1 and "Networks_" in p[0]:
            ids.append(len(ids) + 1)
            names.append(p[0])
    if not ids:
        raise SystemExit(f"no parcel labels found in {path}")
    return np.array(ids), names


def network_of(name):
    p = name.split("_")
    return p[2] if len(p) > 2 else "NA"


def short_name(name):
    p = name.split("_")
    return " ".join(p[1:]) if len(p) > 2 else name


# ----------------------------------------------------------------------------- data
def column_ids(n_cols, all_ids, bold_atlas):
    """Label id of every PSC column. fslmeants --label writes one column per label present, ascending."""
    if n_cols == len(all_ids):
        return np.asarray(all_ids)
    if Path(bold_atlas).exists():
        import nibabel as nib
        b = np.rint(np.asarray(nib.load(str(bold_atlas)).dataobj)).astype(int)
        ids = np.unique(b[b > 0])
        ids = ids[np.isin(ids, all_ids)]
        if len(ids) == n_cols:
            return ids
        raise ValueError(f"{n_cols} columns but {len(ids)} labels in {bold_atlas}")
    raise ValueError(f"{n_cols} columns but {len(all_ids)} labels, and {bold_atlas} was not found "
                     "to tell which parcels were lost")


def load_recon(sub, bins, recon, deriv, all_ids):
    """All binnings of one recon -> {bin: {'psc': (time, roi), 'ids': label ids}}."""
    data = {}
    for b in bins:
        f = psc_file(deriv, sub, recon, b)
        if not f.exists() or f.stat().st_size == 0:
            raise ValueError(f"missing {f}")
        psc = np.loadtxt(f)
        psc = psc[:, None] if psc.ndim == 1 else psc
        data[b] = {"psc": psc, "ids": column_ids(psc.shape[1], all_ids, bold_atlas_file(deriv, sub, recon, b))}
    return data


def columns_of(entry, roi_ids):
    """PSC columns of the given label ids, in that order -> (time, len(roi_ids))."""
    idx = {int(i): k for k, i in enumerate(entry["ids"])}
    return entry["psc"][:, [idx[i] for i in roi_ids]]


def select_top(data, recons, bins, name_of, args):
    """Parcels of the network that are usable in every recon and binning, ranked by peak PSC."""
    common = None
    for r in recons:
        for b in bins:
            finite = np.isfinite(data[r][b]["psc"]).any(axis=0)
            s = {int(i) for i, ok in zip(data[r][b]["ids"], finite)
                 if ok and network_of(name_of[int(i)]).startswith(args.network)}
            common = s if common is None else common & s
    common = sorted(common)
    if not common:
        raise ValueError(f"no '{args.network}' parcels are present in all recons and binnings")

    peaks = {}
    for r in recons:
        for b in bins:
            x = columns_of(data[r][b], common)
            peaks[r, b] = np.nanmax(np.abs(x) if args.score == "abs" else x, axis=0)

    # fall back to all recons if the requested one is missing for this subject
    rank_recons = [args.rank_recon] if args.rank_recon in recons else recons
    rank_bins = bins if args.rank_by == "all" else [args.rank_by]
    score = np.mean([peaks[r, b] for r in rank_recons for b in rank_bins], axis=0)
    order = np.argsort(-score)[:args.n_top]
    return {"common": common, "peaks": peaks, "score": score, "order": order,
            "top_ids": [common[i] for i in order]}


# ----------------------------------------------------------------------------- plotting
def style_axes(ax, duration):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
        ax.spines[s].set_linewidth(0.8)
    ax.tick_params(colors=INK2, labelsize=9, length=3)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.set_facecolor(SURFACE)
    ax.axhline(0, color=INK2, lw=0.8, alpha=0.6, zorder=1)
    ax.set_xlim(0, duration)
    ax.set_xticks(np.arange(0, duration + 1e-9, 5 if duration <= 60 else duration / 8))


def add_header(fig, title, recons, colours):
    """Title and one legend shared by all panels, placed at a fixed distance (inches) from the top."""
    h = fig.get_figheight()
    fig.text(0.02, 1 - 0.15 / h, title, color=INK, fontsize=13, ha="left", va="top")
    handles = [Line2D([0], [0], color=colours[r], lw=2, label=r) for r in recons]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 1 - 0.45 / h), ncol=len(recons),
               frameon=False, fontsize=10, labelcolor=INK2)


def make_brain_drawer(atlas_path):
    import nibabel as nib
    from nilearn import plotting
    img = nib.load(str(atlas_path))
    data = np.rint(np.asarray(img.dataobj)).astype(int)

    def draw(ax, roi_id):
        vol = (data == roi_id).astype(np.float32)
        if not vol.any():
            raise ValueError(f"label {roi_id} not found in {atlas_path}")
        plotting.plot_glass_brain(
            nib.Nifti1Image(vol, img.affine), axes=ax, display_mode="xz", cmap=ListedColormap([INK]),
            vmin=0, vmax=1, threshold=0.5, colorbar=False, plot_abs=False, annotate=False, alpha=0.3,
            resampling_interpolation="nearest")
    return draw


def fig_network(sub, recons, bins, data, sel, colours, args):
    """One panel per binning: network mean of every recon."""
    n = len(bins)
    height = 2.8 * n + 1.6
    fig, axes = plt.subplots(n, 1, figsize=(11, height), sharex=True, sharey=True, squeeze=False,
                             facecolor=SURFACE)
    fig.subplots_adjust(left=0.08, right=0.97, top=1 - 1.15 / height, bottom=0.65 / height, hspace=0.3)
    add_header(fig, f"sub-{sub}  -  visual network PSC, mean of {len(sel['common'])} ROIs", recons, colours)
    for ax, b in zip(axes[:, 0], bins):
        style_axes(ax, args.duration)
        for r in recons:
            x = columns_of(data[r][b], sel["common"])
            t = np.arange(len(x)) * args.duration / len(x)    # each file sets its own time step
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                m = np.nanmean(x, axis=1)
                sem = np.nanstd(x, axis=1) / np.sqrt(np.maximum(np.isfinite(x).sum(axis=1), 1))
            if not args.no_sem:
                ax.fill_between(t, m - sem, m + sem, color=colours[r], alpha=0.12, lw=0, zorder=2)
            ax.plot(t, m, color=colours[r], lw=1.6, zorder=3)
        ax.set_title(f"{b} bins", loc="left", color=INK2, fontsize=10)
        ax.set_ylabel("PSC (%)", color=INK2, fontsize=10)
    axes[-1, 0].set_xlabel("Time (s)", color=INK2, fontsize=10)
    return fig


def fig_top_rois(sub, recons, bins, data, sel, colours, name_of, args, draw_brain):
    """Rows: top ROIs. Columns: (glass brain,) binnings. Lines: recons."""
    rows, nb = len(sel["top_ids"]), len(bins)
    brain = 1 if draw_brain else 0
    width = 3.2 * brain + max(5.0 * nb, 8.0)
    height = 2.1 * rows + 1.6
    fig = plt.figure(figsize=(width, height), facecolor=SURFACE)
    ratios = [0.65] * brain + [1] * nb
    gs = fig.add_gridspec(rows, brain + nb, width_ratios=ratios, left=(0.1 if brain else 0.7) / width,
                          right=1 - 0.25 / width, top=1 - 1.25 / height, bottom=0.65 / height,
                          hspace=0.45, wspace=0.22)
    add_header(fig, f"sub-{sub}  -  PSC of the {rows} visual ROIs with the highest peak", recons, colours)
    first = None
    for k, (rid, o) in enumerate(zip(sel["top_ids"], sel["order"])):
        label = f"#{k + 1}  {short_name(name_of[rid])}"
        if brain:
            axb = fig.add_subplot(gs[k, 0])
            axb.axis("off")
            try:
                draw_brain(axb, rid)
            except ValueError as err:
                print(f"  WARNING: {err}")
        for j, b in enumerate(bins):
            ax = fig.add_subplot(gs[k, brain + j], sharex=first, sharey=first)
            first = first or ax
            style_axes(ax, args.duration)
            for r in recons:
                y = columns_of(data[r][b], [rid])[:, 0]
                ax.plot(np.arange(len(y)) * args.duration / len(y), y, color=colours[r], lw=1.4, zorder=3)
            ax.set_title(f"{label}  -  {b} bins", loc="left", color=INK2, fontsize=10)
            if j == 0:
                ax.set_ylabel("PSC (%)", color=INK2, fontsize=10)
            if k == rows - 1:
                ax.set_xlabel("Time (s)", color=INK2, fontsize=10)
    return fig


# ----------------------------------------------------------------------------- tables
def write_tables(stem, recons, bins, data, sel, name_of, args):
    n_top = len(sel["top_ids"])
    with open(f"{stem}_VIS_top{n_top}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["rank", "label_id", "name", "recon", "bins", "peak_psc", "score_used_for_rank"])
        for k, (rid, o) in enumerate(zip(sel["top_ids"], sel["order"])):
            for r in recons:
                for b in bins:
                    w.writerow([k + 1, rid, name_of[rid], r, b, f"{sel['peaks'][r, b][o]:.4f}",
                                f"{sel['score'][o]:.4f}"])
    with open(f"{stem}_VIS_timecourses.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["recon", "bins", "time_s", "series", "label_id", "name", "psc_percent"])
        for r in recons:
            for b in bins:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    mean = np.nanmean(columns_of(data[r][b], sel["common"]), axis=1)
                roi = columns_of(data[r][b], sel["top_ids"])
                times = np.arange(len(mean)) * args.duration / len(mean)
                for ti, v in zip(times, mean):
                    w.writerow([r, b, f"{ti:.3f}", "visual_network_mean", "", "", f"{v:.5f}"])
                for k, rid in enumerate(sel["top_ids"]):
                    for ti, v in zip(times, roi[:, k]):
                        w.writerow([r, b, f"{ti:.3f}", f"top{k + 1}", rid, name_of[rid], f"{v:.5f}"])


# ----------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--subs", nargs="+", default=["01"], help="subject numbers")
    ap.add_argument("--recon", nargs="+", required=True,
                    help=f"recon parameters to overlay (2 to {len(SERIES)}), e.g. d0p5_r2p5 d1_r10")
    ap.add_argument("--bins", nargs="+", default=["40"], help="binnings; each gets its own panel")
    ap.add_argument("--deriv", default="../derivatives")
    ap.add_argument("--labels", default="../derivatives/templates/Schaefer2018_200Parcels_7Networks_order.txt")
    ap.add_argument("--atlas", help="Schaefer atlas in MNI space (for the glass brains)")
    ap.add_argument("--network", default="Vis", help="network name prefix (default Vis)")
    ap.add_argument("--n-top", type=int, default=5)
    ap.add_argument("--score", choices=["peak", "abs"], default="peak")
    ap.add_argument("--rank-recon", default="all", help="'all' (default) or one of --recon")
    ap.add_argument("--rank-by", default="all", help="'all' (default) or one of --bins")
    ap.add_argument("--no-sem", action="store_true", help="hide the SEM bands")
    ap.add_argument("--duration", type=float, default=40.0, help="paradigm length in s (default 40)")
    ap.add_argument("--outdir", default="../derivatives")
    ap.add_argument("--dpi", type=int, default=200)
    args = ap.parse_args(argv)

    recons, bins = list(dict.fromkeys(args.recon)), list(dict.fromkeys(args.bins))
    bad = [r for r in recons if not RECON_RE.match(r)]
    if bad:
        ap.error(f"unrecognised recon parameter(s) {bad}; expected d<N>_r<N> or d<N>_d<N>")
    if not 2 <= len(recons) <= len(SERIES):
        ap.error(f"--recon needs 2 to {len(SERIES)} different values")
    if args.rank_recon != "all" and args.rank_recon not in recons:
        ap.error("--rank-recon must be 'all' or one of --recon")
    if args.rank_by != "all" and args.rank_by not in bins:
        ap.error("--rank-by must be 'all' or one of --bins")
    if args.n_top < 1:
        ap.error("--n-top must be at least 1")

    all_ids, names = read_label_table(args.labels)
    name_of = dict(zip(all_ids.tolist(), names))
    Path(args.outdir).mkdir(parents=True, exist_ok=True)

    draw_brain = None
    if args.atlas:
        try:
            draw_brain = make_brain_drawer(args.atlas)
        except ImportError as err:
            print(f"WARNING: {err}; glass brains skipped (pip install nibabel nilearn)")

    colours = dict(zip(recons, SERIES))    # a recon keeps its colour even if another is missing
    done, failed = 0, 0
    for sub in args.subs:
        data = {}
        for r in recons:
            try:
                data[r] = load_recon(sub, bins, r, args.deriv, all_ids)
            except (ValueError, OSError) as err:
                print(f"sub-{sub} [{r}]: left out ({err})")
        found = [r for r in recons if r in data]
        if len(found) < 2:
            print(f"sub-{sub}: skipped (fewer than 2 recons to compare)")
            failed += 1
            continue
        try:
            sel = select_top(data, found, bins, name_of, args)
        except ValueError as err:
            print(f"sub-{sub}: skipped ({err})")
            failed += 1
            continue
        if args.rank_recon != "all" and args.rank_recon not in found:
            print(f"sub-{sub}: WARNING {args.rank_recon} is missing, ranking over all available recons")

        tag = f"{'-'.join(found)}_bins-{'-'.join(bins)}"
        stem = str(Path(args.outdir) / f"sub-{sub}_GRE_phase-binned_recons-{tag}")
        figures = {
            "network": fig_network(sub, found, bins, data, sel, colours, args),
            f"top{len(sel['top_ids'])}": fig_top_rois(sub, found, bins, data, sel, colours, name_of, args,
                                                      draw_brain),
        }
        for suffix, fig in figures.items():
            fig.savefig(f"{stem}_VIS_{suffix}.svg", dpi=args.dpi, facecolor=SURFACE)
            plt.close(fig)
        write_tables(stem, found, bins, data, sel, name_of, args)
        print(f"sub-{sub}: overlaid {', '.join(found)} ({len(sel['common'])} shared {args.network} ROIs)")
        done += 1
    print(f"finished: {done} subject(s) done, {failed} skipped; files in {args.outdir}")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
