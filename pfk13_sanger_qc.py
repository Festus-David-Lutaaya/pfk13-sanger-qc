#!/usr/bin/env python3
"""
pfk13_sanger_qc.py - Reproducible QC, trimming, mixed-peak detection and
variant calling for Plasmodium falciparum kelch13 (PfK13, PF3D7_1343700)
Sanger sequencing traces (.ab1).

Every decision is made by a fixed, stated rule. Parameters are read from a
TOML config file (config/default.toml by default) and can be overridden on
the command line. No manual trimming or by-eye editing is involved.

Pipeline, per trace:
  1. Read the unedited KB basecaller calls (PBAS2), per-base Phred quality
     values (PCON2), peak locations (PLOC2) and the four raw dye channels
     (DATA9-12, order given by FWO_).
  2. Quality-trim both ends with the modified-Richardson / Mott algorithm
     (as in phred -trim_alt, Geneious, Biopython): per-base score
     = error_limit - 10^(-Q/10); keep the maximum-scoring contiguous segment.
  3. Align the trimmed read to the reference CDS (local Smith-Waterman, both
     strands tried) and map every read base to a CDS coordinate.
  4. At every mapped base measure the four channel peak heights at the
     called peak position and compute the secondary/primary peak-height
     ratio. A base is called MIXED when the ratio >= mixed_ratio, the
     secondary signal is a true local peak, and the ratio is at least
     noise_fold x the local background ratio (median over +/-noise_window
     bases).
  5. For each codon in [codon_start, codon_end]: assemble the trace codon,
     require all three bases covered with Phred >= min_q, compare with the
     reference, classify synonymous / non-synonymous, and, for mixed bases,
     derive the minor-allele codon so that mixed wild-type/mutant infections
     are reported explicitly.
  6. Draw the chromatogram around every reported codon (variant, synonymous
     or mixed) for confirmation, and a Phred heat-map of all codons.

Usage:
  python3 pfk13_sanger_qc.py --ab1-dir TRACES/ --out RESULTS/
  python3 pfk13_sanger_qc.py --ab1-dir TRACES/ --out RESULTS/ --config my.toml --mixed-ratio 0.25
"""
import argparse
import glob
import json
import os
import re
import sys
import tomllib

import numpy as np
import pandas as pd
from Bio import Align, SeqIO
from Bio.Seq import Seq

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

__version__ = "1.0.0"
HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CONFIG = os.path.join(HERE, "config", "default.toml")
DEFAULT_REF = os.path.join(HERE, "reference", "PF3D7_1343700_K13_CDS_3D7.fasta")

# Built-in fallbacks; the values actually used come from the config file
# and command line, and are written to run_parameters.json on every run.
DEFAULTS = dict(
    error_limit=0.01, min_trim_len=300,
    min_q=20, codon_start=453, codon_end=714,
    mixed_ratio=0.30, noise_fold=3.0, noise_window=10, max_mixed_sites=2,
    sensitivity_ratios=[0.20, 0.25, 0.30, 0.33, 0.50],
    dye_blob_start=60, dye_blob_end=90,
    match_score=2, mismatch_score=-3, open_gap_score=-5, extend_gap_score=-2,
    sample_id_regex="",
)
BASES = "ACGT"
COLORS = {"A": "#1a9850", "C": "#2c7bb6", "G": "#222222", "T": "#d7301f"}


def load_config(path):
    """Flatten a TOML config ([section] key = value) into one dict and check
    that every key is a known parameter."""
    with open(path, "rb") as fh:
        raw = tomllib.load(fh)
    flat = {}
    for k, v in raw.items():
        if isinstance(v, dict):
            flat.update(v)
        else:
            flat[k] = v
    unknown = set(flat) - set(DEFAULTS)
    if unknown:
        sys.exit("unknown parameter(s) in %s: %s" % (path, ", ".join(sorted(unknown))))
    return flat


# --------------------------------------------------------------------------
def read_trace(path):
    rec = SeqIO.read(path, "abi")
    raw = rec.annotations["abif_raw"]
    calls = raw["PBAS2"].decode()
    qual = np.array(raw["PCON2"] if isinstance(raw["PCON2"], (list, tuple))
                    else list(raw["PCON2"]), dtype=int)
    ploc = np.array(raw["PLOC2"], dtype=int)
    order = raw["FWO_1"].decode()
    chans = {b: np.array(raw["DATA%d" % (9 + i)], dtype=float)
             for i, b in enumerate(order)}
    meta = dict(instrument=raw.get("MODL1", b"").decode(errors="ignore"),
                basecaller=raw.get("PDMF1", b"").decode(errors="ignore"),
                run_date=str(raw.get("RUND1", "")))
    return calls, qual, ploc, chans, meta


def mott_trim(qual, limit):
    """Modified-Richardson (Mott) trimming. Returns [start, end) of the
    maximum-scoring segment where score_i = limit - 10^(-Q_i/10)."""
    score = limit - np.power(10.0, -qual / 10.0)
    best, best_s, best_e = 0.0, 0, 0
    run, run_s = 0.0, 0
    for i, s in enumerate(score):
        if run <= 0:
            run, run_s = s, i
        else:
            run += s
        if run > best:
            best, best_s, best_e = run, run_s, i + 1
    return best_s, best_e


def peak_heights(chans, ploc, n):
    """Height of each channel at each called peak (max within +/- 1/3 of
    the local inter-peak spacing) and whether it is a local maximum."""
    L = len(next(iter(chans.values())))
    H = np.zeros((n, 4))
    is_peak = np.zeros((n, 4), dtype=bool)
    sp = np.diff(ploc)
    for i in range(n):
        s = sp[min(max(i - 1, 0), len(sp) - 1)] if len(sp) else 12
        w = max(2, int(round(s / 3.0)))
        a, b = max(0, ploc[i] - w), min(L, ploc[i] + w + 1)
        for j, base in enumerate(BASES):
            seg = chans[base][a:b]
            k = int(np.argmax(seg))
            H[i, j] = seg[k]
            g = a + k
            left = chans[base][g - 1] if g > 0 else -1
            right = chans[base][g + 1] if g + 1 < L else -1
            # a true peak: local maximum that is not at the window edge
            # (edge maxima are shoulders of neighbouring peaks)
            is_peak[i, j] = (seg[k] > 0 and 0 < k < len(seg) - 1
                             and seg[k] >= left and seg[k] >= right)
    return H, is_peak


def align_to_ref(ref, read, P=None):
    P = P or DEFAULTS
    al = Align.PairwiseAligner(mode="local", match_score=P["match_score"],
                               mismatch_score=P["mismatch_score"],
                               open_gap_score=P["open_gap_score"],
                               extend_gap_score=P["extend_gap_score"])
    best = None
    for strand, s in (("+", read), ("-", str(Seq(read).reverse_complement()))):
        a = al.align(ref, s)[0]
        if best is None or a.score > best[1].score:
            best = (strand, a)
    return best


def build_map(aln, read_len, strand):
    """Map CDS position (0-based) -> read index (0-based, original read
    orientation). Also count indels."""
    m, ins, dele = {}, 0, 0
    for k in range(aln.coordinates.shape[1] - 1):
        r0, r1 = aln.coordinates[0, k], aln.coordinates[0, k + 1]
        q0, q1 = aln.coordinates[1, k], aln.coordinates[1, k + 1]
        if r1 - r0 == q1 - q0:
            for d in range(r1 - r0):
                qi = q0 + d
                m[r0 + d] = qi if strand == "+" else read_len - 1 - qi
        elif r1 == r0:
            ins += q1 - q0
        else:
            dele += r1 - r0
    return m, ins, dele


COMP = str.maketrans("ACGTN", "TGCAN")


def sample_id(path, regex):
    """Sample ID from a file name: whole stem, or the regex match/group 1."""
    stem = os.path.splitext(os.path.basename(path))[0]
    if not regex:
        return stem
    m = re.search(regex, stem)
    if not m:
        return stem
    return m.group(1) if m.groups() else m.group(0)


def analyse_sample(path, ref, P, plotdir):
    sid = sample_id(path, P["sample_id_regex"])
    calls, qual, ploc, chans, meta = read_trace(path)
    n = len(calls)
    ts, te = mott_trim(qual, P["error_limit"])
    trimmed = calls[ts:te]
    H, is_peak = peak_heights(chans, ploc, n)

    # primary / secondary channel at every base
    order = np.argsort(-H, axis=1)
    prim_h = H[np.arange(n), order[:, 0]]
    sec_idx = order[:, 1]
    sec_h = H[np.arange(n), sec_idx]
    ratio = np.where(prim_h > 0, sec_h / np.maximum(prim_h, 1e-9), 0)
    # local background ratio
    bg = np.array([np.median(np.delete(ratio[max(0, i - P["noise_window"]):
                                             i + P["noise_window"] + 1],
                                       min(i, P["noise_window"])))
                   for i in range(n)])

    def is_mixed(i, thr):
        return (ratio[i] >= thr and is_peak[i, sec_idx[i]]
                and ratio[i] >= P["noise_fold"] * max(bg[i], 0.02))

    row = dict(sample=sid, file=os.path.basename(path), raw_length=n,
               raw_mean_q=round(float(qual.mean()), 1),
               raw_bases_q20=int((qual >= 20).sum()),
               trim_start=ts + 1, trim_end=te, trimmed_length=te - ts,
               trimmed_mean_q=round(float(qual[ts:te].mean()), 1) if te > ts else 0,
               **meta)
    sample_codons, events = [], []
    if te - ts < P["min_trim_len"]:
        row.update(status="FAILED (trimmed length < %d)" % P["min_trim_len"],
                   strand="", cds_start=None, cds_end=None, n_insertions=None,
                   n_deletions=None)
        return row, sample_codons, events, None

    strand, aln = align_to_ref(ref, trimmed, P)
    cmap_t, ins, dele = build_map(aln, len(trimmed), strand)
    cmap = {k: v + ts for k, v in cmap_t.items()}  # -> untrimmed read index
    cds_cov = sorted(cmap)
    row.update(strand=strand, cds_start=cds_cov[0] + 1, cds_end=cds_cov[-1] + 1,
               first_codon=cds_cov[0] // 3 + 1, last_codon=(cds_cov[-1]) // 3 + 1,
               n_insertions=ins, n_deletions=dele,
               align_identity=round(sum(1 for k, v in cmap.items()
                                        if (calls[v] if strand == "+" else calls[v].translate(COMP)) == ref[k])
                                    / max(1, len(cmap)), 4))

    def base_at(ci):
        ri = cmap[ci]
        b = calls[ri]
        pb = BASES[order[ri, 0]]
        sb = BASES[sec_idx[ri]]
        if strand == "-":
            b, pb, sb = (x.translate(COMP) for x in (b, pb, sb))
        return ri, b, pb, sb

    n_called = n_lowq = n_uncov = 0
    for codon in range(P["codon_start"], P["codon_end"] + 1):
        c0 = (codon - 1) * 3
        refc = ref[c0:c0 + 3]
        refaa = str(Seq(refc).translate())
        if not all(c0 + d in cmap for d in range(3)):
            n_uncov += 1
            sample_codons.append(dict(sample=sid, codon=codon, ref_codon=refc,
                                      ref_aa=refaa, status="not_covered"))
            continue
        info = [base_at(c0 + d) for d in range(3)]
        ris = [x[0] for x in info]
        qc = "".join(x[1] for x in info)
        qs = [int(qual[r]) for r in ris]
        rats = [float(ratio[r]) for r in ris]
        mixed_pos = [d for d in range(3) if is_mixed(ris[d], P["mixed_ratio"])]
        minq = min(qs)
        aa = str(Seq(qc).translate()) if set(qc) <= set(BASES) else "X"
        status = "called" if minq >= P["min_q"] else "low_quality"
        if status == "called":
            n_called += 1
        else:
            n_lowq += 1
        # minor (secondary-peak) codon for mixed bases
        minor = list(qc)
        for d in mixed_pos:
            minor[d] = info[d][3] if info[d][3] != qc[d] else info[d][2]
        minor = "".join(minor)
        minor_aa = str(Seq(minor).translate()) if mixed_pos and set(minor) <= set(BASES) else ""
        if qc == refc:
            vclass = "reference"
        elif aa == refaa:
            vclass = "synonymous"
        else:
            vclass = "non-synonymous"
        mixed_class = ""
        if mixed_pos:
            alleles = {refaa: "WT"}
            if minor_aa == aa:
                mixed_class = "mixed, synonymous (no aa change)"
            elif refaa in (aa, minor_aa):
                mut = minor_aa if aa == refaa else aa
                mixed_class = "mixed WT/mutant (%s%d%s)" % (refaa, codon, mut)
            else:
                mixed_class = "mixed mutant/mutant"
        d = dict(sample=sid, codon=codon, ref_codon=refc, ref_aa=refaa,
                 trace_codon=qc, trace_aa=aa, q1=qs[0], q2=qs[1], q3=qs[2],
                 min_q=minq, read_pos=ris[1] + 1,
                 sec_ratio_max=round(max(rats), 3),
                 mixed_bases=";".join(str(c0 + x + 1) for x in mixed_pos),
                 minor_codon=minor if mixed_pos else "",
                 minor_aa=minor_aa, status=status, **{"class": vclass},
                 mixed_class=mixed_class)
        for t in P["sensitivity_ratios"]:
            d["mixed_at_%.2f" % t] = int(any(is_mixed(r, t) for r in ris))
        sample_codons.append(d)
        if vclass != "reference" or mixed_pos:
            ev = dict(d)
            ev["change"] = ("%s%d%s" % (refaa, codon, aa)) if vclass != "reference" else ""
            ev["nt_change"] = ";".join("c.%d%s>%s" % (c0 + k + 1, refc[k], qc[k])
                                       for k in range(3) if qc[k] != refc[k])
            ev["read_length"] = n
            ev["trimmed_length"] = te - ts
            ev["plot"] = plot_codon(sid, codon, c0, refc, info, qual, ploc, chans,
                                    calls, strand, ratio, plotdir, ev,
                                    min_q=P["min_q"])
            events.append(ev)

    # K13 propeller is highly conserved: more than max_mixed_sites mixed bases
    # in one read indicates a noisy / contaminated trace, not biology.
    n_mixed = sum(len(c["mixed_bases"].split(";")) for c in sample_codons
                  if c.get("mixed_bases"))
    noisy = n_mixed > P["max_mixed_sites"]
    ndom = P["codon_end"] - P["codon_start"] + 1
    status = ("PASS" if n_called == ndom else
              ("PARTIAL" if n_called > 0 else "FAILED"))
    if noisy:
        status = "NOISY"
    row.update(codons_in_domain=ndom, codons_called=n_called,
               codons_low_quality=n_lowq, codons_not_covered=n_uncov,
               n_mixed_sites=n_mixed, status=status)
    for ev in events:
        flags = []
        if ev["status"] != "called":
            flags.append("Phred<%d" % P["min_q"])
        if noisy:
            flags.append("noisy trace")
        if ev["mixed_bases"] and P["dye_blob_start"] <= ev["read_pos"] <= P["dye_blob_end"]:
            flags.append("dye-blob region")
        ev["flags"] = "; ".join(flags)
        if flags:
            ev["final_call"] = "not scored (" + ev["flags"] + ")"
        elif ev["mixed_class"].startswith("mixed WT/mutant"):
            ev["final_call"] = "mixed WT/mutant"
        elif ev["mixed_class"].startswith("mixed mutant/mutant"):
            ev["final_call"] = "mixed mutant/mutant"
        elif ev["mixed_class"]:
            ev["final_call"] = "mixed synonymous"
        elif ev["class"] == "non-synonymous":
            ev["final_call"] = "pure mutant"
        else:
            ev["final_call"] = "synonymous"
    qprof = {c["codon"]: c.get("min_q", np.nan) for c in sample_codons}
    return row, sample_codons, events, qprof


def plot_codon(sid, codon, c0, refc, info, qual, ploc, chans, calls, strand,
               ratio, plotdir, ev, flank=8, min_q=20):
    ris = [x[0] for x in info]
    lo, hi = min(ris) - flank, max(ris) + flank
    lo, hi = max(lo, 0), min(hi, len(ploc) - 1)
    x0, x1 = ploc[lo] - 6, ploc[hi] + 6
    fig, (ax, axq) = plt.subplots(2, 1, figsize=(9, 4.2), sharex=True,
                                  gridspec_kw=dict(height_ratios=[4, 1]))
    xs = np.arange(x0, x1)
    for b in BASES:
        ax.plot(xs, chans[b][x0:x1], color=COLORS[b], lw=1.2, label=b)
    ymax = max(chans[b][x0:x1].max() for b in BASES) * 1.18
    ax.axvspan(ploc[min(ris)] - 6, ploc[max(ris)] + 6, color="#ffe680", alpha=0.5)
    for i in range(lo, hi + 1):
        ax.text(ploc[i], ymax * 0.93, calls[i], ha="center", fontsize=9,
                color=COLORS.get(calls[i], "k"), fontweight="bold" if i in ris else None)
        axq.bar(ploc[i], qual[i], width=8,
                color="#4575b4" if qual[i] >= min_q else "#d73027")
    for r in ris:
        if ratio[r] >= 0.15:
            ax.text(ploc[r], ymax * 0.84, "%.2f" % ratio[r], ha="center", fontsize=7)
    axq.axhline(min_q, color="grey", ls="--", lw=0.8)
    axq.set_ylabel("Phred")
    axq.set_ylim(0, 65)
    ax.set_ylim(0, ymax)
    ax.set_ylabel("signal")
    ax.legend(ncol=4, fontsize=7, loc="upper right", bbox_to_anchor=(1, 0.8))
    title = "%s  codon %d  ref %s (%s)  trace %s (%s)  Q=%s" % (
        sid, codon, refc, ev["ref_aa"], ev["trace_codon"], ev["trace_aa"],
        "/".join(str(ev[k]) for k in ("q1", "q2", "q3")))
    if ev["mixed_class"]:
        title += "\n" + ev["mixed_class"] + "  minor codon %s (%s)" % (ev["minor_codon"], ev["minor_aa"])
    if strand == "-":
        title += "  [read is reverse strand]"
    ax.set_title(title, fontsize=9)
    axq.set_xlabel("scan (read position %d-%d)" % (min(ris) + 1, max(ris) + 1))
    fig.tight_layout()
    fn = os.path.join(plotdir, "%s_codon%d.png" % (sid, codon))
    fig.savefig(fn, dpi=130)
    plt.close(fig)
    return os.path.relpath(fn, os.path.dirname(os.path.dirname(plotdir)))


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ab1-dir", required=True, help="folder with .ab1 trace files")
    ap.add_argument("--out", required=True, help="output folder (tables/ and figures/ are created)")
    ap.add_argument("--ref", default=DEFAULT_REF,
                    help="reference CDS FASTA (default: bundled 3D7 PfK13 CDS)")
    ap.add_argument("--config", default=DEFAULT_CONFIG,
                    help="TOML parameter file (default: config/default.toml)")
    ap.add_argument("--no-plots", action="store_true",
                    help="skip chromatogram and heat-map figures (faster)")
    ap.add_argument("--version", action="version", version="%(prog)s " + __version__)
    for k, v in DEFAULTS.items():
        flag = "--" + k.replace("_", "-")
        if isinstance(v, list):
            ap.add_argument(flag, type=float, nargs="+", default=None)
        else:
            ap.add_argument(flag, type=type(v), default=None)
    a = ap.parse_args(argv)
    P = dict(DEFAULTS)
    if a.config:
        P.update(load_config(a.config))
    for k in DEFAULTS:  # command line wins over config file
        v = getattr(a, k)
        if v is not None:
            P[k] = v
    if P["codon_start"] > P["codon_end"]:
        sys.exit("codon_start must be <= codon_end")
    return a, P


def main(argv=None):
    a, P = parse_args(argv)
    ref = str(next(SeqIO.parse(a.ref, "fasta")).seq).upper()
    tabdir = os.path.join(a.out, "tables")
    figdir = os.path.join(a.out, "figures")
    plotdir = os.path.join(figdir, "chromatograms")
    os.makedirs(tabdir, exist_ok=True)
    os.makedirs(plotdir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.ab1_dir, "*.ab1")))
    if not files:
        sys.exit("no .ab1 files in " + a.ab1_dir)
    global plot_codon
    if a.no_plots:
        plot_codon = lambda *args, **kw: ""  # noqa: E731

    rows, codons, events, qprofs = [], [], [], {}
    for f in files:
        r, c, e, q = analyse_sample(f, ref, P, plotdir)
        rows.append(r)
        codons += c
        events += e
        if q:
            qprofs[r["sample"]] = q
        print("%-24s %-8s trimmed %4d bp  called %3s codons  events %d" % (
            r["sample"], r["status"][:8], r["trimmed_length"],
            r.get("codons_called", 0), len(e)))

    S = pd.DataFrame(rows)
    C = pd.DataFrame(codons)
    E = pd.DataFrame(events)
    if len(E):
        # how many samples share the same mixed base (recurrent artefact check)
        mb = E[E.mixed_bases != ""].groupby("mixed_bases")["sample"].nunique()
        E["n_samples_mixed_same_base"] = E.mixed_bases.map(mb).fillna(0).astype(int)
        E["mutation"] = [
            (m.split("(")[1].rstrip(")") if m.startswith("mixed WT/mutant") else ch)
            for m, ch in zip(E.mixed_class, E.change)]
    S.to_csv(os.path.join(tabdir, "per_sample_qc.tsv"), sep="\t", index=False)
    C.to_csv(os.path.join(tabdir, "per_codon_calls.tsv"), sep="\t", index=False)
    E.to_csv(os.path.join(tabdir, "variant_and_mixed_events.tsv"), sep="\t", index=False)

    # ---- prevalence --------------------------------------------------------
    # Denominator: samples that passed QC (not FAILED/NOISY) with the codon
    # called at Phred >= min_q. Primary estimate counts a mixed WT/mutant
    # infection as mutant (carrying the resistance allele); the pure-only
    # estimate is given as a sensitivity analysis.
    good = set(S[S.status.isin(["PASS", "PARTIAL"])]["sample"])
    called = C[(C.status == "called") & C["sample"].isin(good)] if len(C) else C
    prev, qsum = [], []
    if len(E):
        ns = E[E.mutation != ""]
        for (codon, mut), g in ns.groupby(["codon", "mutation"]):
            denom = int((called.codon == codon).sum())
            pure = g[g.final_call == "pure mutant"]
            mixed = g[g.final_call == "mixed WT/mutant"]
            notsc = g[g.final_call.str.startswith("not scored")]
            k = len(pure) + len(mixed)
            prev.append(dict(
                codon=codon, mutation=mut, n_scored=denom,
                n_pure_mutant=len(pure), n_mixed_wt_mutant=len(mixed),
                n_mutant_total=k, n_flagged_not_scored=len(notsc),
                flagged_samples=";".join(notsc["sample"]),
                prevalence_pct_mixed_as_mutant=round(100 * k / denom, 1) if denom else None,
                prevalence_pct_pure_only=round(100 * len(pure) / denom, 1) if denom else None,
                mutant_samples=";".join(pd.concat([pure, mixed])["sample"])))
            cq = called[called.codon == codon]
            mq = pd.concat([pure, mixed])
            qsum.append(dict(
                codon=codon, mutation=mut,
                cds_nt="%d-%d" % ((codon - 1) * 3 + 1, codon * 3),
                n_samples_called=len(cq),
                codon_minQ_all_samples_min=int(cq.min_q.min()) if len(cq) else None,
                codon_minQ_all_samples_median=float(cq.min_q.median()) if len(cq) else None,
                read_position_range="%d-%d" % (cq.read_pos.min(), cq.read_pos.max()) if len(cq) else "",
                mutant_codon_Q=";".join("%s:%d/%d/%d" % (r["sample"], r.q1, r.q2, r.q3)
                                        for _, r in mq.iterrows()),
                mutant_min_Q=int(mq.min_q.min()) if len(mq) else None))
    pd.DataFrame(prev).to_csv(os.path.join(tabdir, "mutation_prevalence.tsv"),
                              sep="\t", index=False)
    pd.DataFrame(qsum).to_csv(os.path.join(tabdir, "variant_position_quality.tsv"),
                              sep="\t", index=False)
    # synonymous changes that passed all filters
    syn = E[E.final_call.isin(["synonymous", "mixed synonymous"])] if len(E) else E
    syn.to_csv(os.path.join(tabdir, "synonymous_changes.tsv"), sep="\t", index=False)

    # sensitivity of mixed-call count to ratio threshold (QC-passed samples)
    sens = []
    for t in P["sensitivity_ratios"]:
        col = "mixed_at_%.2f" % t
        ok = len(called) and col in called
        sens.append(dict(threshold=t,
                         codons_with_mixed_peak=int(called[col].sum()) if ok else 0,
                         samples_with_any_mixed=int(called[called[col] == 1]["sample"].nunique()) if ok else 0))
    pd.DataFrame(sens).to_csv(os.path.join(tabdir, "mixed_threshold_sensitivity.tsv"),
                              sep="\t", index=False)

    # ---- Phred heat-map of codon min-Q ----
    if qprofs and not a.no_plots:
        Q = pd.DataFrame(qprofs).T.sort_index()
        fig, ax = plt.subplots(figsize=(12, max(4, 0.12 * len(Q))))
        im = ax.imshow(Q.values.astype(float), aspect="auto", cmap="RdYlBu",
                       vmin=0, vmax=60, interpolation="nearest")
        ax.set_yticks(range(len(Q)))
        ax.set_yticklabels(Q.index, fontsize=5)
        cols = list(Q.columns)
        xt = [c for c in cols if c % 20 == 0 or c in (cols[0], cols[-1])]
        ax.set_xticks([cols.index(c) for c in xt])
        ax.set_xticklabels(xt, fontsize=7)
        ax.set_xlabel("codon")
        ax.set_title("Minimum Phred quality per codon (white/grey = not covered)")
        fig.colorbar(im, ax=ax, label="min Phred of codon")
        fig.tight_layout()
        fig.savefig(os.path.join(figdir, "codon_quality_heatmap.png"), dpi=150)
        plt.close(fig)

    with open(os.path.join(tabdir, "run_parameters.json"), "w") as fh:
        json.dump(dict(pipeline_version=__version__, parameters=P,
                       config=os.path.abspath(a.config) if a.config else None,
                       reference=os.path.basename(a.ref), n_files=len(files),
                       python=sys.version.split()[0],
                       biopython=__import__("Bio").__version__,
                       numpy=np.__version__, pandas=pd.__version__),
                  fh, indent=2)
    # all tables in one Excel workbook for convenience (needs openpyxl)
    try:
        with pd.ExcelWriter(os.path.join(tabdir, "all_tables.xlsx")) as xw:
            for f in sorted(glob.glob(os.path.join(tabdir, "*.tsv"))):
                try:
                    t = pd.read_csv(f, sep="\t")
                except pd.errors.EmptyDataError:
                    t = pd.DataFrame()
                t.to_excel(xw, sheet_name=os.path.basename(f)[:-4][:31], index=False)
    except ImportError:
        print("openpyxl not installed: Excel workbook skipped")
    print("\nwrote tables to", tabdir, "and figures to", figdir)


if __name__ == "__main__":
    main()
