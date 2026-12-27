#!/usr/bin/env python3
"""Combine Run 3 systematics for the current and matched projections.

The CSVs store absolute yield, statistical and BR errors. Every column from
mass_window through total is a relative uncertainty (fraction). BR is reported
separately from the quadrature sum of signal extraction and tracking.
"""
import argparse
from contextlib import ExitStack
import csv
import math
from pathlib import Path
from tempfile import NamedTemporaryFile

import ROOT

SIGNAL = {"mass_window": "masswindow", "fit_range": "fitrange", "residual_bkg": "residualbkg"}
TRACK = ("DCA", "TPCkaisquare", "TPCncls", "PID")
FIELDS = ("axis", "cent_low", "cent_high", "pt_low", "pt_high", "yield", "stat", "br",
          *SIGNAL, *TRACK, "signal", "tracking", "total")


def get(directory, name):
    obj = directory.Get(name)
    if not obj:
        raise ValueError(f"Missing {directory.GetPath()}/{name}")
    return obj


def same(left, right, name):
    if not math.isclose(left, right, rel_tol=1e-8, abs_tol=1e-14):
        raise ValueError(f"{name}: expected {right}, found {left}")


def bin_index(hist, low, high):
    axis = hist.GetXaxis()
    i = axis.FindFixBin((low + high) / 2)
    if not 1 <= i <= hist.GetNbinsX() or (
        abs(low - axis.GetBinLowEdge(i)) > 1e-9 or abs(high - axis.GetBinUpEdge(i)) > 1e-9
    ):
        raise ValueError(f"{hist.GetDirectory().GetPath()}/{hist.GetName()} has no [{low}, {high}] bin")
    return i


def value(directory, name, low, high, error=False):
    hist = get(directory, name)
    i = bin_index(hist, low, high)
    result = hist.GetBinError(i) if error else hist.GetBinContent(i)
    if not math.isfinite(result):
        raise ValueError(f"Nonfinite value in {name} [{low}, {high}]")
    return result


def complete_scan(stack, path, directory):
    source = get(stack.enter_context(ROOT.TFile.Open(str(path))), directory)
    if get(source, "ScanComplete").GetVal() != 1:
        raise ValueError(f"Incomplete scan in {path}")
    return source


def centers_for_scan(nominal, csv_path, matched, br_fraction):
    """Match the independently saved yields by projection and bin edges."""
    published = {}
    with csv_path.open() as source:
        for r in csv.DictReader(source):
            axis = r["raw_histogram"].split("/")[1]
            key = (axis, *(float(r[k]) for k in FIELDS[1:5]))
            if key in published:
                raise ValueError(f"Duplicate yield bin {key} in {csv_path}")
            published[key] = r

    rows = []
    spectra = get(nominal, "pT")
    for key in spectra.GetListOfKeys():
        _, cl, ch = key.GetName().split("_")
        cl, ch = float(cl), float(ch)
        h = get(spectra, f"{key.GetName()}/yield")
        for i in range(1, h.GetNbinsX() + 1):
            pl, ph = h.GetXaxis().GetBinLowEdge(i), h.GetXaxis().GetBinUpEdge(i)
            axis = "pT" if matched or h.GetNbinsX() > 1 else "centrality"
            selection = (axis, cl, ch, pl, ph)
            r = published.get(selection)
            if not r or r["valid_yield"] != "1":
                raise ValueError(f"Missing or invalid yield for {selection} in {csv_path}")
            if matched:
                y, stat = float(r["d2NdydpT"]), float(r["d2NdydpT_stat_error"])
                br = float(r["dNdy_BR_error"]) / (ph - pl)
            else:
                # Keep the original current central values from the signal-extraction study.
                # A one-bin pT spectrum contains a density. Integrating gives dN/dy.
                width = 1.0 if axis == "pT" else ph - pl
                y, stat = h.GetBinContent(i) * width, h.GetBinError(i) * width
                br = abs(y) * br_fraction
                quantity = "d2NdydpT" if axis == "pT" else "dNdy"
                same(y, float(r[quantity]), f"Nominal yield at {selection}")
                same(stat, float(r[quantity + "_stat_error"]), f"Nominal stat at {selection}")
            rows.append((*selection, y, stat, br))
    return rows


def corrected_tracking(scan, variations, spectrum, pl, ph):
    """Remove the variance-difference estimate of statistical fluctuations from RMS²."""
    key = f"nominal/{spectrum}/yield"
    y0, s0 = value(scan, key, pl, ph), value(scan, key, pl, ph, error=True)
    if y0 <= 0 or not variations:
        raise ValueError(f"Invalid tracking nominal or variations in {scan.GetPath()}")
    shift2, noise2 = [], []
    for directory in variations:
        key = f"{directory}/{spectrum}/yield"
        yi, si = value(scan, key, pl, ph), value(scan, key, pl, ph, error=True)
        shift2.append(((yi - y0) / y0) ** 2)
        noise2.append(abs((si - s0) * (si + s0)) / y0**2)
    observed2 = math.fsum(shift2) / len(variations)
    same(math.sqrt(observed2), value(scan, f"yield_systematics/{spectrum}/relativeRMS", pl, ph),
         f"Observed tracking RMS in {scan.GetPath()}/{spectrum} [{pl},{ph}]")
    return math.sqrt(max(0, observed2 - math.fsum(noise2) / len(variations)))


def combine(mode, output):
    matched = mode == "matched"
    scans = output / "systematics" / mode
    yields = output / "yields" / mode
    with ExitStack() as stack:
        def open_root(path):
            return stack.enter_context(ROOT.TFile.Open(str(path)))

        signals = {}
        for source, stem in SIGNAL.items():
            signals[source] = complete_scan(stack, scans / f"{stem}.root", source)

        if matched:
            tracks, variations = {}, {}
            for source in TRACK:
                tracks[source] = complete_scan(stack, scans / f"{source}.root", f"track_sys/{source}")
                variations[source] = [k.GetName() for k in tracks[source].GetListOfKeys()
                                      if k.GetName().startswith("variation_")]
            nominal = get(signals["mass_window"], "nominal")
            br_fraction = None
        else:
            combined = open_root(scans / "signalextraction.root")
            tracking = open_root(scans / "corrected_track_sys.root")
            published = open_root(yields / "yields.root")
            br_fraction = get(published, "BRError").GetVal() / get(published, "BR").GetVal()
            nominal = combined

        centers = centers_for_scan(nominal, yields / "yields.csv", matched, br_fraction)

        rows = []
        for axis, cl, ch, pl, ph, y, stat, br in centers:
            spectrum = f"pT/cent_{cl:g}_{ch:g}"
            row = dict(zip(FIELDS[:8], (axis, cl, ch, pl, ph, y, stat, br)))
            width = ph - pl if axis == "centrality" else 1.
            for source, scan in signals.items():
                nominal_key = f"nominal/{spectrum}/yield"
                same(width * value(scan, nominal_key, pl, ph), y, f"{source}/{spectrum} nominal yield")
                same(width * value(scan, nominal_key, pl, ph, error=True), stat, f"{source}/{spectrum} nominal stat")
                row[source] = value(scan, f"yield_systematics/{spectrum}/relativeRMS", pl, ph)
            row["signal"] = math.hypot(*(row[s] for s in SIGNAL))
            if not matched:
                same(row["signal"], value(combined, f"{spectrum}/relativeRMS", pl, ph), "Signal quadrature")

            for source in TRACK:
                if matched:
                    row[source] = corrected_tracking(tracks[source], variations[source], spectrum, pl, ph)
                else:
                    prefix = f"{source}/{axis.lower()}"
                    selection = (f"Centrality {cl:g}-{ch:g}%" if axis == "pT"
                                 else f"p_{{T}} {pl:g}-{ph:g} GeV/c")
                    if get(tracking, f"{prefix}/IntegratedSelection").GetTitle() != selection:
                        raise ValueError(f"Tracking selection at {prefix} differs from {selection}")
                    low, high = (pl, ph) if axis == "pT" else (cl, ch)
                    row[source] = value(tracking, f"{prefix}/rms_excess", low, high) / 100.
            row["tracking"] = math.hypot(*(row[s] for s in TRACK))
            row["total"] = math.hypot(row["signal"], row["tracking"])
            if any(not math.isfinite(row[k]) or row[k] < 0 for k in FIELDS[5:]):
                raise ValueError(f"Invalid yield or uncertainty at {spectrum} [{pl}, {ph}]")
            rows.append(row)
        if not rows or len({tuple(r[k] for k in FIELDS[:5]) for r in rows}) != len(rows):
            raise ValueError("Empty or duplicate output bins")
        return rows


def write(rows, path):
    with NamedTemporaryFile(dir=path.parent, mode="w", newline="", delete=False) as tmp:
        writer = csv.DictWriter(tmp, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    Path(tmp.name).replace(path)
    print(f"{len(rows)} bins saved to {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=["current", "matched"])
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="directory containing the yields and systematics subdirectories")
    args = parser.parse_args()
    for kind in ("current", "matched"):
        if args.only in (None, kind):
            write(combine(kind, args.output_dir), args.output_dir / "systematics" / f"{kind}_bins.csv")
