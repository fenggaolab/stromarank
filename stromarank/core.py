#!/usr/bin/env python3
"""StromaRank compares two fixed senescence-related gene panels with and without stromal filtering."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

VERSION = "1.0.1"
ROOT = Path(__file__).resolve().parent
HASHES = {
    "panels.tsv": "298e2c78b17dbff1067d8d5b0ec00e122d6af3a8ca750378458ffaed10c0828c",
    "rank_scale.tsv": "017285578d996523f6404bdb8999f9ad612040e9b85a331362e625e827a2ee33",
    "rank_background.tsv": "be37a519814dba9ef6d4c770a35e5561370eda857f496068c59b189977979725",
    "reference.tsv": "420d3bff4aa67154d6d904285cf32608ef6770ad395ce3ef04f77bae2b52a55a",
    "shared_background.tsv": "c2ef49e63ca2ea240ec423a009fa3191c1649687eeb683cd2e5c7613843a8974",
}


class AuditError(ValueError):
    """A condition preventing an interpretable P/U comparison."""


def check(condition, message):
    if not condition:
        raise AuditError(message)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ids(values, label, unique=True):
    x = pd.Index(values)
    check(len(x) and all(isinstance(s, str) and s and s == s.strip()
                         and s.lower() not in {"na", "nan", "null", "none", "<na>"}
                         and not any(c in s for c in "\n\r\t") for s in x),
          f"Missing or invalid {label}. Supply nonempty text identifiers without edge whitespace.")
    check(not unique or x.is_unique, f"Duplicate {label}.")
    return x


def read_tsv(path):
    """Inspect raw headers before a parser can rename repeated sample IDs."""
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        header = ids(next(rows, []), "column header")
        for i, row in enumerate(rows, start=2):
            check(len(row) == len(header), f"Incorrect field count in TSV record {i}.")
    # Strings preserve leading zeros in identifiers and precise input for rank ties.
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, encoding="utf-8-sig")


def read_expression(path):
    raw = read_tsv(path)
    check(raw.shape[1] > 1 and raw.columns[0] == "Gene", "First column must be Gene.")
    return raw.set_index("Gene")


def parameters():
    folder = ROOT / "frozen_parameters"
    for name, expected in HASHES.items():
        check(digest(folder / name) == expected, f"Frozen file changed: {name}")
    panel = read_tsv(folder / "panels.tsv")
    check(len(panel) == 40 and not panel.duplicated(["Gene", "model"]).any(),
          "Expected two panels of 20 distinct genes each.")
    genes = pd.Index(panel.Gene.unique())
    beta = (panel.pivot(index="Gene", columns="model", values="Pooled_Coef")
            .reindex(index=genes, columns=["P", "U"]).astype(float).fillna(0))
    shared = beta.ne(0).all(axis=1)
    check(len(genes) == 37 and beta.ne(0).sum().eq(20).all()
          and set(genes[shared]) == {"PLAUR", "FOSL1", "SUN1"}
          and beta.P[shared].equals(beta.U[shared]), "Frozen panel structure mismatch.")
    table = read_tsv(folder / "shared_background.tsv")
    domain = pd.Index(table.loc[table.isPbg == "True", "Gene"])
    cal = read_tsv(folder / "reference.tsv").set_index("Gene").loc[genes, ["mu", "sig"]].astype(float)
    check(domain.is_unique and len(domain) == 16943 and genes.isin(domain).all()
          and cal.index.is_unique and np.isfinite(cal.values).all() and cal.sig.gt(0).all(),
          "Frozen rank calibration mismatch.")
    return beta, domain, cal


def inputs(expression, metadata, scale, mode):
    check(isinstance(expression, pd.DataFrame) and isinstance(metadata, pd.DataFrame),
          "Expression and metadata must be pandas DataFrames.")
    check(scale == "normalized" or (mode == "tissue" and scale == "gene-counts"),
          "Cohort analysis requires normalized expression. Only tissue ranks accept gene-counts.")
    ids(expression.index, "gene")
    samples = ids(expression.columns, "assay sample")
    ids(metadata.columns, "metadata column")
    required = {"sample", "patient"} | ({"eligible", "time", "event"} if mode == "cohort"
                                        else {"compartment"})
    check(required.issubset(metadata), f"Missing metadata fields: {sorted(required-set(metadata))}")
    check(set(ids(metadata["sample"], "metadata sample")) == set(samples),
          "Metadata must contain exactly one row for every measured sample.")
    ids(metadata["patient"], "patient", unique=mode == "cohort")
    m = metadata.set_index("sample").loc[samples].copy()
    beta, domain, cal = parameters()
    missing = beta.index.difference(expression.index)
    check(not len(missing), "Require 20/20 genes in both panels. Missing: " + ", ".join(missing))
    observed = beta.index if mode == "cohort" else domain.intersection(expression.index)
    if mode == "tissue":
        check(10 * len(observed) >= 9 * len(domain),
              f"Common rank background coverage {len(observed)}/{len(domain)} is below 90%.")
    try:
        x = expression.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise AuditError("Provide a numeric gene-by-sample matrix.") from exc
    check(np.isfinite(x).all(), "Expression is missing or non-finite.")
    if scale == "gene-counts":
        check((x >= 0).all() and (x == np.floor(x)).all(), "Counts must be non-negative integers.")
    x = pd.DataFrame(x, index=expression.index, columns=samples).loc[observed]
    varying = x.loc[beta.index].nunique(axis=1).gt(1)
    check(varying.all(), "Constant panel gene(s): " + ", ".join(varying.index[~varying]))
    cov = pd.DataFrame([dict(panel=p, input_scale=scale, assay_samples=len(samples),
                        scoring="assay_gene_z" if mode == "cohort" else "common_rank",
                        features_observed=int(beta[p].ne(0).sum()), features_required=20,
                        domain_observed=len(observed) if mode == "tissue" else None,
                        domain_size=len(domain) if mode == "tissue" else None,
                        matched_patients=m.patient.nunique()) for p in ["P", "U"]])
    return m, x, beta, cal, cov


def summarize_pairs(scores, followup, assay):
    """At most one vector of later patients per index event. No pairwise inference."""
    t = followup.time.to_numpy(float)
    e = followup.event.to_numpy(float)
    p, u = scores.loc[followup.index, ["P", "U"]].to_numpy(float).T
    den = ps = us = po = uo = hp = hu = bt = 0
    earlier = np.flatnonzero((e == 1) & (t <= 5))
    for i in earlier:
        later = t > t[i]
        # Twice the score credit keeps all tie identities integral.
        a = (p[i] > p[later]).astype(int) - (p[i] < p[later]).astype(int) + 1
        b = (u[i] > u[later]).astype(int) - (u[i] < u[later]).astype(int) + 1
        diff = a - b
        den += len(a)
        ps += int(a.sum())
        us += int(b.sum())
        po += int((diff == 2).sum())
        uo += int((diff == -2).sum())
        hp += int((diff == 1).sum())
        hu += int((diff == -1).sum())
        bt += int(((a == 1) & (b == 1)).sum())
    check(den > 0, "No comparable pairs. The survival contrast is unavailable.")
    check(ps-us == 2*(po-uo)+hp-hu, "Inconsistent tie accounting.")
    rev = po + uo
    return pd.DataFrame([dict(assay=assay, clinical=len(t), deaths5=len(earlier), risk5=int((t>=5).sum()),
                         den=den, Ponly=po, Uonly=uo, halfP=hp, halfU=hu, bothTie=bt,
                         strict_reversals=rev, reverse=rev/den, Pwin=po/rev if rev else np.nan,
                         P_prop=po/den, U_prop=uo/den, P=ps/(2*den), U=us/(2*den),
                         D1=(ps-us)/(2*den))])


def score_output(z, beta, m):
    # Preserve panel-specific sums without rescaling the resulting total.
    q = z.T @ beta
    check(np.isfinite(q.values).all(), "Non-finite score. Check the assay scale.")
    q = q[["P", "U"]].copy()
    q["patient"] = m.patient
    return q.rename_axis("sample")


def cohort(expression, metadata, *, scale):
    """Data 15b and 15g descriptive endpoints. Include the entire assay in both inputs."""
    m, x, beta, _, coverage = inputs(expression, metadata, scale, "cohort")
    keep = pd.to_numeric(m.eligible, errors="coerce")
    check(keep.isin([0, 1]).all(), "Eligibility must be 0/1 for every patient.")
    # Moments precede the outcome mask.
    mu, sd = x.mean(axis=1), x.std(axis=1, ddof=1)
    check(np.isfinite(mu).all() and np.isfinite(sd).all() and (sd>0).all(),
          "Require finite gene means and positive sample SDs.")
    z = x.sub(mu, axis=0).div(sd, axis=0)
    scores = score_output(z, beta, m)
    scores["eligible"] = keep.astype(int)
    eligible = m.loc[keep.eq(1)].copy()
    check(len(eligible) >= 2, "Fewer than two eligible patients.")
    for col in ("time", "event"):
        eligible[col] = pd.to_numeric(eligible[col], errors="coerce")
    check(np.isfinite(eligible.time).all() and eligible.time.gt(0).all(),
          "Eligible time must be positive, untruncated follow-up in years.")
    check(eligible.event.isin([0, 1]).all(), "Eligible death status must be 0/1.")
    pairs = summarize_pairs(scores, eligible, len(m))
    movement = scores.loc[eligible.index, ["patient"]].copy()
    for p in ("P","U"):
        movement[p+"_percentile"] = (scores.loc[eligible.index, p].rank(method="average")-.5)/len(eligible)
    movement["signed"] = movement.P_percentile - movement.U_percentile
    movement["absolute"] = movement.signed.abs()
    a = movement.absolute
    summary = pd.DataFrame([dict(assay=len(m), clinical=len(eligible), q25=a.quantile(.25),
                           median=a.median(), q75=a.quantile(.75), mean_abs=a.mean())])
    return dict(coverage=coverage, scores=scores.reset_index(), pairs=pairs,
                movement=movement.rename_axis("sample").reset_index(), movement_summary=summary,
                gene_scale=pd.DataFrame({"mean":mu, "sd":sd}).rename_axis("Gene").reset_index())


def tissue(expression, metadata, *, scale):
    """Paired epithelial minus stromal scores using Data 6i and 6j common ranks."""
    m, x, beta, cal, coverage = inputs(expression, metadata, scale, "tissue")
    check(m.compartment.isin(["epithelial", "stroma"]).all()
          and not m.duplicated(["patient", "compartment"]).any()
          and len(m) == 2*m.patient.nunique(), "Each patient needs one epithelial and one stroma sample.")
    q = (x.rank(axis=0, method="average").loc[beta.index]-.5)/len(x)
    z = q.sub(cal.mu, axis=0).div(cal.sig, axis=0)
    scores = score_output(z, beta, m)
    scores["compartment"] = m.compartment
    ix = m.rename_axis("sample").reset_index().pivot(index="patient", columns="compartment", values="sample")
    shifts = ix.copy()
    for p in ("P", "U"):
        shifts[p] = scores.loc[ix.epithelial,p].values - scores.loc[ix.stroma,p].values
    shifts["panel_shift"] = shifts.P-shifts.U
    summary = pd.DataFrame([dict(metric=k, estimate=shifts[k].median(), n=len(shifts),
                            positive=int(shifts[k].gt(0).sum())) for k in ("P","U","panel_shift")])
    return dict(coverage=coverage, scores=scores.reset_index(), tissue=summary,
                tissue_pairs=shifts.reset_index())


def main(argv=None):
    parser = argparse.ArgumentParser(prog="stromarank", description=__doc__)
    parser.add_argument("--version", action="version", version="StromaRank " + VERSION)
    commands = parser.add_subparsers(dest="mode", required=True)
    for mode in ("cohort", "tissue"):
        sub = commands.add_parser(mode, help="patient ranks and five-year mortality concordance" if mode=="cohort" else "paired epithelial and stromal scores")
        sub.add_argument("--matrix", type=Path, required=True, help="gene-by-sample TSV with Gene as the first header")
        sub.add_argument("--metadata", type=Path, required=True, help="sample, patient, eligible, time and event" if mode=="cohort" else "sample, patient and compartment")
        sub.add_argument("--scale", choices=["normalized"] if mode=="cohort" else ["normalized","gene-counts"], required=True)
        sub.add_argument("--out", type=Path, required=True, help="new output directory")
    a = parser.parse_args(argv)
    try:
        check(not a.out.exists(), "Use a new output directory. Existing paths are never overwritten.")
        paths = {"matrix":a.matrix, "metadata":a.metadata}
        hashes = {k:digest(v) for k,v in paths.items()}
        action = cohort if a.mode == "cohort" else tissue
        tables = action(read_expression(a.matrix), read_tsv(a.metadata), scale=a.scale)
        check(hashes == {k:digest(v) for k,v in paths.items()}, "An input changed while reading.")
        a.out.mkdir(parents=True, exist_ok=False, mode=0o700)
        for name, table in tables.items():
            table.to_csv(a.out / (name+".tsv"), sep="\t", index=False, na_rep="NA")
        run = dict(tool="StromaRank", version=VERSION, mode=a.mode, scale=a.scale, python=sys.version.split()[0],
                   numpy=np.__version__, pandas=pd.__version__, input_sha256=hashes,
                   code_sha256=digest(__file__), parameters_sha256=HASHES,
                   outputs_sha256={n:digest(a.out/(n+".tsv")) for n in tables})
        (a.out/"run.json").write_text(json.dumps(run, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    except (ArithmeticError, OSError, ValueError, TypeError, csv.Error) as exc:
        print("StromaRank:", exc, file=sys.stderr)
        return 2
    if a.mode == "cohort":
        row = tables["pairs"].iloc[0]
        print(f"StromaRank | {int(row.clinical)} eligible patients | "
              f"{int(row.strict_reversals)} of {int(row.den)} comparable pairs ranked in opposite orders | "
              f"C(P) - C(U) = {row.D1:.4f}")
    else:
        row = tables["tissue"].set_index("metric").loc["panel_shift"]
        print(f"StromaRank | {int(row.positive)} of {int(row.n)} paired samples with a larger "
              f"epithelial minus stromal contrast under P | median shift = {row.estimate:.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
