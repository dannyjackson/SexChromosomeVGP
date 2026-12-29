#!/usr/bin/env python3
"""
PAR / non-PAR repeat density on BOTH the sex-shared (X/Z) and the sex-limited
(Y/W) chromosome, for every species in a PAR boundary table, in one local run.

Replaces the per-species SLURM array call of repeats_calc_PAR_nonPAR_windows_v3.py:
  * one command, all species, run in parallel with --jobs
  * no bedtools needed (interval merging / coverage done in numpy)
  * only the rows for the needed chromosomes are kept from each BED, so memory
    stays small even for large mammal BEDs
  * resumable: species whose output already exists are skipped (--overwrite to redo)

Repeat sets (density = merged, non-overlapping repeat bp / region bp):
  All repeats                       (all divergences)
  All TEs  (LINE/PLE, SINE, LTR, DNA, RC, Retroposon; NOT Unknown)   x  All, <15%, <10%
  LINEs/PLEs, SINEs, LTRs, DNA                                       x  All, <15%, <10%
Divergence = column 4 of the reduced BEDs (% divergence); "<10%" means div < 10.

Regions per sex chromosome: PAR, nonPAR (complement on the same molecule), whole.
Optional autosome control: first N assembled autosomes (whole + pooled).

PAR table (tab-separated, one header line, 8 columns, positional):
  Lineage  Species  SexShared_Accession  Start  End  SexLimited_Accession  Start  End
Coordinates are 0-based, end-exclusive (BED style). A "?" on a coordinate is
stripped and recorded in PAR_uncertain.

Usage:
  python3 par_nonpar_repeat_density.py \
      --par_table PARboundaries_mammal_birds.txt \
      --bed_dir ../RepMasker_BEDs_compressed \
      --seq_report_dir ../seq_report_tsv ../seq_report_tsv/chr_level_ncbi/NCBI_refs_reports \
      --out_dir PAR_density_out --jobs 4

  Add --check_only first: resolves every accession / file / PAR coordinate
  without reading any BED (takes seconds) and writes PAR_input_check.tsv.
"""
import argparse
import difflib
import os
import re
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Repeat classes
# ---------------------------------------------------------------------------
TE_CLASSES = ["LINEs/PLEs", "SINEs", "LTRs", "DNA"]
ALL_TE_COMPONENTS = {"LINEs/PLEs", "SINEs", "LTRs", "DNA", "RC", "Retroposon"}  # same as box plots
DIV_CUTOFFS = [None, 15.0, 10.0]           # None = all divergences

STRUCTURAL_RNA_HEADS = {"RNA", "snRNA", "rRNA", "tRNA", "scRNA", "srpRNA"}
CLASS_RE = re.compile(
    r"^(DNA|SINE|LINE|LTR|RC|Retroposon|PLE|Simple_repeat|Low_complexity|Satellite|"
    r"Unknown|Unspecified|Other|ARTEFACT|rRNA|tRNA|snRNA|scRNA|srpRNA|RNA)([?/]|$)"
)

## Same BED source preference as the landscape script
BED_SOURCE_OVERRIDE = {
    "meles_meles": "earlGrey",
    "urocitellus_parryii": "earlGrey",
    "anniella_stebbinsi": "earlGrey",
}

## Haplotype is optional in filenames, e.g.
##   Species_GCA_123.1_hap1.repeatMasker.out.reduced.bed.gz      (RepeatMasker)
##   Species_GCA_123.1_hap1.filteredRepeats.reduced.bed.gz       (EarlGrey)
##   Species_GCA_123.1.filteredRepeats.reduced.bed.gz            (EarlGrey, no haplotype)
BED_RE = re.compile(
    r"^(?P<species>.+?)_(?P<acc>GC[AF]_\d+\.\d+)(?:_(?P<hap>hap[12]))?\."
    r"(?P<src>repeatMasker\.out|filteredRepeats)\.reduced\.bed\.gz$"
)
SEQREP_RE = re.compile(
    r"^(?P<species>.+?)_(?P<acc>GC[AF]_\d+\.\d+)(?:[._](?P<hap>hap[12]))?_seq_report\.tsv$"
)
NO_HAP = "no_hap"     # label used when a filename has no hap1/hap2
SEQ_ACC_RE = re.compile(r"^([A-Z]{1,2}_?[0-9]+)\.[0-9]+$")    # CM078494.1 / NC_088642.1


def major_category(rtype):
    if rtype is None or (isinstance(rtype, float) and np.isnan(rtype)) or str(rtype).strip() == "":
        return "Unknown"
    s = str(rtype).strip()
    if s == "ARTEFACT":
        return None
    head = s.split("/", 1)[0].rstrip("?")
    if head in STRUCTURAL_RNA_HEADS:
        return "Structural_RNAs"
    if head in {"PLE", "LINE"}:
        return "LINEs/PLEs"
    if head == "LTR":
        return "LTRs"
    if head == "SINE":
        return "SINEs"
    if head in {"DNA", "RC", "Retroposon", "Satellite", "Simple_repeat", "Low_complexity", "Unknown"}:
        return head
    return "Unknown"


def acc_core(acc):
    return re.sub(r"^GC[AF]_", "", acc)


def natural_chr_sort_key(chr_label):
    core = chr_label[3:] if chr_label.startswith("Chr") else chr_label
    if re.fullmatch(r"[0-9]+", core):
        return (0, int(core), "")
    m = re.fullmatch(r"([0-9]+)([A-Za-z]+)", core)
    if m:
        return (1, int(m.group(1)), m.group(2))
    return (2, 10**9, core)


def is_autosome_chr(chr_label):
    if not chr_label.startswith("Chr"):
        return False
    core = chr_label[3:].upper()
    if re.fullmatch(r"[XYZW][0-9]*", core):
        return False
    if core in {"M", "MT", "MITO", "MITOCHONDRION", "NA", "UN"}:
        return False
    return True


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------
def read_text_any_encoding(path):
    """UTF-8 first; fall back to Mac Roman / Windows-1252 (tables saved from Excel or
    TextEdit). Non-breaking spaces and other odd whitespace are normalised."""
    raw = open(path, "rb").read()
    for enc in ("utf-8-sig", "mac_roman", "cp1252"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    if enc != "utf-8-sig":
        print(f"NOTE: {os.path.basename(path)} is not UTF-8; read it as {enc}.", file=sys.stderr)
    odd = {" ": " ", " ": " ", " ": " ", "​": "", "﻿": ""}
    lines = text.splitlines()
    for i, l in enumerate(lines, start=1):
        if any(c in l for c in odd):
            print(f"NOTE: line {i} contained a non-breaking/zero-width space -- removed.", file=sys.stderr)
    for k, v in odd.items():
        text = text.replace(k, v)
    return text.splitlines()


def read_par_table(path):
    rows = []
    lines = read_text_any_encoding(path)
    if True:
        # first line = header (has duplicate names -> parse by position)
        for ln, raw in enumerate(lines[1:], start=2):
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            p = [x.strip() for x in line.split("\t")]
            if len(p) < 8:
                raise ValueError(f"PAR table line {ln}: expected 8 tab-separated columns, got {len(p)}: {line}")
            lineage, species, ss_acc, ss_s, ss_e, sl_acc, sl_s, sl_e = p[:8]
            for role, acc, s, e in (("sex_shared", ss_acc, ss_s, ss_e),
                                    ("sex_limited", sl_acc, sl_s, sl_e)):
                unc = ("?" in s) or ("?" in e)
                s_i, e_i = int(s.strip("?")), int(e.strip("?"))
                if e_i <= s_i:
                    raise ValueError(f"PAR table line {ln} ({species} {role}): end <= start")
                rows.append(dict(Lineage=lineage, Species=species, SexChrRole=role,
                                 Chr_accession=acc, PAR_start=s_i, PAR_end=e_i,
                                 PAR_uncertain=unc))
    df = pd.DataFrame(rows)

    ## Same chromosome accession used for two different entries = a typo somewhere
    base = df["Chr_accession"].str.replace(r"\.\d+$", "", regex=True)
    dup = df[base.duplicated(keep=False)]
    if len(dup):
        print("WARNING: the same chromosome accession (ignoring version) appears more than once "
              "in the PAR table -- at least one is probably a typo:", file=sys.stderr)
        print(dup[["Species", "SexChrRole", "Chr_accession"]].to_string(index=False), file=sys.stderr)
    return df


def index_files(bed_dir, seq_dirs):
    beds = []
    for fn in sorted(os.listdir(bed_dir)):
        m = BED_RE.match(fn)
        if m:
            beds.append(dict(species_key=m["species"].lower(), acc=m["acc"], hap=m["hap"] or NO_HAP,
                             src="repeatMasker" if m["src"].startswith("repeatMasker") else "earlGrey",
                             path=os.path.join(bed_dir, fn)))
    seqs = []
    for d in seq_dirs:
        d = os.path.expanduser(d)
        if not os.path.isdir(d):
            print(f"WARNING: seq_report dir not found: {d}", file=sys.stderr)
            continue
        for fn in sorted(os.listdir(d)):
            m = SEQREP_RE.match(fn)
            if m:
                seqs.append(dict(species_key=m["species"].lower(), acc=m["acc"], hap=m["hap"] or NO_HAP,
                                 path=os.path.join(d, fn)))
    return pd.DataFrame(beds), pd.DataFrame(seqs)


ALLOW_SEQREPORT_MISMATCH = True     # set from --strict_seq_report


def load_seq_report(path, accession):
    """Rows of one assembly; alias -> record map (exact + versionless accessions).

    If the file's 'Assembly Accession' column lists a different assembly than its
    filename/BED (e.g. GCF_..1 vs GCA_..2), the file's rows are still used, but the
    records are marked so that only EXACT chromosome-accession matches are accepted
    from it, and the mismatch is reported in the output (seq_report_note).
    """
    df = pd.read_csv(path, sep="\t", dtype=str)
    for col in ["Assembly Accession", "Molecule type", "Role", "Chromosome name", "Seq length"]:
        if col not in df.columns:
            raise ValueError(f"Column '{col}' missing in {path}")
    dcore = df["Assembly Accession"].fillna("").map(acc_core)
    note = ""
    if (dcore == acc_core(accession)).any():
        df = df[dcore == acc_core(accession)].copy()
    else:
        inside = sorted(df["Assembly Accession"].dropna().unique().tolist())
        if not ALLOW_SEQREPORT_MISMATCH or len(inside) != 1:
            raise ValueError(f"No rows for {accession} in {os.path.basename(path)} "
                             f"(file lists {inside})")
        note = (f"seq_report {os.path.basename(path)} lists assembly {inside[0]}, not {accession}; "
                f"used because the chromosome accession matched exactly")
        df = df.copy()
    df["Seq length"] = pd.to_numeric(df["Seq length"], errors="coerce")

    alias_cols = [c for c in ["GenBank seq accession", "RefSeq seq accession",
                              "Sequence name", "UCSC style name"] if c in df.columns]
    recs, amap = [], {}
    for i, r in df.iterrows():
        aliases = []
        for c in alias_cols:
            v = r.get(c)
            if pd.notna(v) and str(v).strip() and str(v).strip().lower() != "na":
                aliases.append(str(v).strip())
        aliases = list(dict.fromkeys(aliases))
        chr_name = r["Chromosome name"]
        rec = dict(
            Chr="Chr" + (str(chr_name).strip() if pd.notna(chr_name) else "NA"),
            Role=r["Role"], Molecule_type=r["Molecule type"],
            SeqBP=int(r["Seq length"]) if pd.notna(r["Seq length"]) else None,
            aliases=aliases, seq_report_note=note,
        )
        recs.append(rec)
        for a in aliases:
            amap.setdefault(a, rec)
        for a in aliases:                              # versionless fallbacks
            m = SEQ_ACC_RE.match(a)
            if m:
                amap.setdefault(("noversion", m.group(1)), rec)
    return recs, amap


def lookup_alias(amap, acc):
    if acc in amap:
        return amap[acc], "exact"
    m = SEQ_ACC_RE.match(acc)
    key = ("noversion", m.group(1) if m else acc)
    if key in amap and not amap[key].get("seq_report_note"):
        rec = amap[key]
        listed = [a for a in rec["aliases"] if SEQ_ACC_RE.match(a) and a.split(".")[0] == key[1]]
        how = "no version in table" if not m else f"version differs (assembly has {listed[0] if listed else '?'})"
        return rec, how
    return None, None


def read_bed_subset(path, keep_names):
    """Stream a reduced BED and keep only rows on the requested sequences."""
    parts, checked = [], False
    reader = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 3, 4],
                         dtype={0: str, 1: np.int64, 2: np.int64, 3: str, 4: str},
                         chunksize=2_000_000, comment="#")
    for chunk in reader:
        if not checked:
            frac = chunk[4].astype(str).str.match(CLASS_RE).mean()
            if frac < 0.5:
                raise ValueError(f"Column 5 of {os.path.basename(path)} does not look like a "
                                 f"RepeatMasker class column ({frac:.0%} of rows match)")
            checked = True
        sub = chunk[chunk[0].isin(keep_names)]
        if len(sub):
            parts.append(sub)
    if not parts:
        return pd.DataFrame(columns=["seq", "start", "end", "div", "repeat_type"])
    df = pd.concat(parts, ignore_index=True)
    df.columns = ["seq", "start", "end", "div", "repeat_type"]
    df["div"] = pd.to_numeric(df["div"], errors="coerce")
    return df


# ---------------------------------------------------------------------------
# Interval maths (numpy; replaces bedtools merge / intersect)
# ---------------------------------------------------------------------------
def merge_intervals(starts, ends):
    if len(starts) == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    o = np.argsort(starts, kind="mergesort")
    s, e = starts[o], ends[o]
    run = np.maximum.accumulate(e)
    new = np.ones(len(s), dtype=bool)
    new[1:] = s[1:] > run[:-1]                         # book-ended intervals are joined (coverage identical)
    idx = np.flatnonzero(new)
    return s[idx], np.maximum.reduceat(e, idx)


class Coverage:
    """Covered bp in [a, b) for a set of merged, sorted, non-overlapping intervals."""
    def __init__(self, ms, me):
        self.ms, self.me = ms, me
        self.cum = np.concatenate([[0], np.cumsum(me - ms)])

    def upto(self, x):
        x = np.asarray(x, dtype=np.int64)
        if len(self.ms) == 0:
            return np.zeros_like(x)
        k = np.searchsorted(self.ms, x, side="left")   # number of intervals starting before x
        km1 = np.maximum(k - 1, 0)
        part = np.where(k > 0, np.minimum(self.me[km1], x) - self.ms[km1], 0)
        return np.where(k > 0, self.cum[km1], 0) + part

    def bp(self, a, b):
        return self.upto(b) - self.upto(a)


def repeat_sets():
    """(RepeatSet, Divergence label, cutoff, class filter)"""
    out = [("All repeats", "All", None, None)]
    for cut in DIV_CUTOFFS:
        lab = "All" if cut is None else f"<{int(cut)}%"
        out.append(("All TEs", lab, cut, ALL_TE_COMPONENTS))
    for cls in TE_CLASSES:
        for cut in DIV_CUTOFFS:
            lab = "All" if cut is None else f"<{int(cut)}%"
            out.append((cls, lab, cut, {cls}))
    return out


# ---------------------------------------------------------------------------
# One species
# ---------------------------------------------------------------------------
def choose_beds(beds_sp):
    """One BED per haplotype: override source if set, else RepeatMasker before EarlGrey."""
    if beds_sp.empty:
        return beds_sp
    sp = beds_sp["species_key"].iloc[0]
    pref = BED_SOURCE_OVERRIDE.get(sp)
    rank = beds_sp["src"].map(lambda s: 0 if (pref and s == pref) else (1 if s == "repeatMasker" else 2))
    return (beds_sp.assign(_r=rank).sort_values(["hap", "_r", "acc"])
            .drop_duplicates(["hap", "acc"]).drop(columns="_r"))


def find_seq_report(seqs, bed_row):
    cand = seqs[seqs["acc"].map(acc_core) == acc_core(bed_row["acc"])]
    if cand.empty:
        return None
    cand = cand.assign(_exact=(cand["acc"] != bed_row["acc"]).astype(int),
                       _hap=(cand["hap"] != bed_row["hap"]).astype(int)).sort_values(["_exact", "_hap"])
    return cand.iloc[0]["path"]


def resolve_species(species, par_sp, beds_all, seqs_all, autosome_count):
    """Find which assembly/BED holds each PAR chromosome; pick control autosomes."""
    key = species.lower()
    beds_sp = choose_beds(beds_all[beds_all["species_key"] == key])
    if beds_sp.empty:
        raise ValueError(f"[BED filenames / PAR TABLE species name] no reduced BED named "
                         f"'{species}_GC*_hap*.*.reduced.bed.gz' in bed_dir")

    assemblies, notes = [], []
    for _, b in beds_sp.iterrows():
        sr = find_seq_report(seqs_all, b)
        if sr is None:
            notes.append(f"[SEQ REPORT missing] no seq_report file for BED assembly {b['acc']} ({b['hap']})")
            continue
        try:
            recs, amap = load_seq_report(sr, b["acc"])
        except ValueError:
            inside = seq_report_internal_accs(sr)
            notes.append(f"[SEQ REPORT content] {os.path.basename(sr)} is named for {b['acc']} but its "
                         f"'Assembly Accession' column lists {inside}")
            continue
        assemblies.append(dict(bed=b, seq_report=sr, recs=recs, amap=amap))
    if not assemblies:
        raise ValueError(f"{species}: no usable seq_report for any BED. " + " | ".join(notes))

    targets = []
    for _, p in par_sp.iterrows():
        hits = []
        for a in assemblies:
            rec, how = lookup_alias(a["amap"], p["Chr_accession"])
            if rec is not None:
                hits.append((a, rec, how))
        if not hits:
            raise ValueError(f"[PAR TABLE] {p['SexChrRole']} accession {p['Chr_accession']} is not a "
                             f"chromosome in any of {species}'s assemblies that have a BED (searched: "
                             f"{', '.join(a['bed']['acc'] + '/' + a['bed']['hap'] for a in assemblies)}). "
                             f"Run --check_only to see where it actually is." +
                             (" | " + " | ".join(notes) if notes else ""))
        hits.sort(key=lambda h: (h[2] != "exact", h[0]["bed"]["hap"]))
        a, rec, how = hits[0]
        expect = r"^Chr[XZ][0-9]*$" if p["SexChrRole"] == "sex_shared" else r"^Chr[YW][0-9]*$"
        targets.append(dict(
            role=p["SexChrRole"], par=p, asm=a, rec=rec, acc_match=how,
            label_ok=bool(re.match(expect, rec["Chr"])),
        ))

    ## Control autosomes from the sex-shared chromosome's assembly
    autos = []
    if autosome_count > 0:
        a = next(t["asm"] for t in targets if t["role"] == "sex_shared")
        cands = [r for r in a["recs"]
                 if r["Molecule_type"] == "Chromosome" and r["Role"] == "assembled-molecule"
                 and is_autosome_chr(r["Chr"]) and r["SeqBP"]]
        cands.sort(key=lambda r: natural_chr_sort_key(r["Chr"]))
        autos = [dict(role="autosome_control", asm=a, rec=r) for r in cands[: autosome_count + 5]]
    return targets, autos


def seq_report_internal_accs(path):
    try:
        v = pd.read_csv(path, sep="\t", dtype=str, usecols=["Assembly Accession"])["Assembly Accession"]
        return sorted(v.dropna().unique().tolist())
    except Exception as e:
        return [f"unreadable: {e}"]


def build_global_alias_index(seqs):
    """Every chromosome name/accession in EVERY seq_report you have -> where it is."""
    idx = {}
    want = {"Assembly Accession", "Chromosome name", "Seq length", "Role",
            "GenBank seq accession", "RefSeq seq accession", "Sequence name", "UCSC style name"}
    for _, srow in seqs.iterrows():
        try:
            df = pd.read_csv(srow["path"], sep="\t", dtype=str, usecols=lambda c: c in want)
        except Exception:
            continue
        if "Chromosome name" in df.columns:
            df = df[df["Chromosome name"].notna() & ~df["Chromosome name"].isin(["na", "NA", "Un"])]
        fn = os.path.basename(srow["path"])
        for col in ["GenBank seq accession", "RefSeq seq accession"]:
            if col not in df.columns:
                continue
            for a, asm, chrn, ln in zip(df[col], df.get("Assembly Accession"), df.get("Chromosome name"),
                                        df.get("Seq length")):
                if pd.isna(a) or not str(a).strip() or str(a).lower() == "na":
                    continue
                hit = (fn, asm, chrn, ln)
                idx.setdefault(a, []).append(hit)
                m = SEQ_ACC_RE.match(a)
                if m:
                    idx.setdefault(("noversion", m.group(1)), []).append(hit)
    return idx


def bed_names_found(path, names):
    """Scan column 1 of a BED until one of `names` is seen. Returns (found, example name)."""
    example = None
    for chunk in pd.read_csv(path, sep="\t", header=None, usecols=[0], dtype=str, chunksize=2_000_000):
        if example is None and len(chunk):
            example = chunk.iloc[0, 0]
        hit = set(chunk[0].unique()) & names
        if hit:
            return sorted(hit), example
    return [], example


def diagnose_species(species, par_sp, beds_all, seqs_all, gidx, check_bed):
    """One row per PAR-table chromosome, saying WHICH input is wrong and why."""
    key = species.lower()
    beds_sp = choose_beds(beds_all[beds_all["species_key"] == key])
    rows = []

    def new_row(p):
        return dict(Species=species, SexChrRole=p["SexChrRole"], Chr_accession=p["Chr_accession"],
                    PAR_start=p["PAR_start"], PAR_end=p["PAR_end"], PAR_uncertain=p["PAR_uncertain"],
                    BEDs_for_species="; ".join(f"{b.acc}/{b.hap}/{b.src}" for b in beds_sp.itertuples()),
                    Assembly="", Haplotype="", Chr="", ChrBP=np.nan, accession_match="",
                    where="", problem="")

    if beds_sp.empty:
        close = difflib.get_close_matches(key, beds_all["species_key"].unique().tolist(), n=3, cutoff=0.6)
        for _, p in par_sp.iterrows():
            r = new_row(p)
            r["where"] = "PAR table species name / BED filenames"
            r["problem"] = (f"No BED named '{species}_GC*_hap*...reduced.bed.gz'. "
                            f"Closest BED species: {', '.join(close) if close else 'none'}")
            rows.append(r)
        return rows

    assemblies, notes = [], []
    for _, b in beds_sp.iterrows():
        sr = find_seq_report(seqs_all, b)
        if sr is None:
            notes.append(f"no seq_report file for BED assembly {b['acc']}/{b['hap']} "
                         f"(expected *_{b['acc']}.{b['hap']}_seq_report.tsv, GCA or GCF)")
            continue
        try:
            recs, amap = load_seq_report(sr, b["acc"])
            assemblies.append(dict(bed=b, seq_report=sr, recs=recs, amap=amap))
        except ValueError:
            notes.append(f"{os.path.basename(sr)} is named for {b['acc']}, but inside, its "
                         f"'Assembly Accession' column lists {seq_report_internal_accs(sr)} -- the file "
                         f"is for a different assembly/version, so none of its rows are used")

    for _, p in par_sp.iterrows():
        r = new_row(p)
        acc = p["Chr_accession"]
        hits = [(a, *lookup_alias(a["amap"], acc)) for a in assemblies]
        hits = [h for h in hits if h[1] is not None]
        if hits:
            hits.sort(key=lambda h: (h[2] != "exact", h[0]["bed"]["hap"]))
            a, rec, how = hits[0]
            r.update(Assembly=a["bed"]["acc"], Haplotype=a["bed"]["hap"], Chr=rec["Chr"],
                     ChrBP=rec["SeqBP"], accession_match=how)
            where, probs = [], []
            if rec.get("seq_report_note"):
                where.append("seq report (accepted)")
                probs.append(rec["seq_report_note"] + " -- run with --check_bed to confirm the BED "
                             "contains this chromosome")
            expect = r"^Chr[XZ][0-9]*$" if p["SexChrRole"] == "sex_shared" else r"^Chr[YW][0-9]*$"
            if not re.match(expect, rec["Chr"]):
                where.append("PAR table")
                probs.append(f"{acc} is {rec['Chr']} in {os.path.basename(a['seq_report'])}, not a "
                             f"{'X/Z' if p['SexChrRole'] == 'sex_shared' else 'Y/W'}: wrong accession "
                             f"in the table, or sex-shared/sex-limited columns swapped")
            if rec["SeqBP"] and p["PAR_end"] > rec["SeqBP"]:
                where.append("PAR table")
                probs.append(f"PAR end {p['PAR_end']:,} is beyond the chromosome length "
                             f"{rec['SeqBP']:,} -- coordinates from a different assembly/version?")
            if how != "exact":
                where.append("PAR table")
                probs.append(f"accession matched only by ignoring the version ({how}); check the PAR "
                             f"coordinates were made on this version")
            if p["PAR_uncertain"]:
                where.append("PAR table")
                probs.append("coordinate had a '?'")
            if check_bed:
                found, example = bed_names_found(a["bed"]["path"], set(rec["aliases"]))
                if not found:
                    where.append("BED")
                    probs.append(f"none of this chromosome's names ({', '.join(rec['aliases'])}) appear in "
                                 f"column 1 of {os.path.basename(a['bed']['path'])} (its names look like "
                                 f"'{example}') -- BED uses a different naming scheme or is from "
                                 f"another assembly")
            r["where"] = "; ".join(dict.fromkeys(where)) or "OK"
            r["problem"] = " | ".join(probs)
        else:
            found = gidx.get(acc) or gidx.get(("noversion", SEQ_ACC_RE.match(acc).group(1))
                                                if SEQ_ACC_RE.match(acc) else ("noversion", acc))
            searched = ", ".join(f"{a['bed']['acc']}/{a['bed']['hap']}" for a in assemblies) or "none usable"
            if not assemblies:
                r["where"] = "seq report"
                r["problem"] = ("No usable seq_report for this species' BEDs: " + " | ".join(notes))
            elif found:
                desc = []
                for fn, asm, chrn, ln in found[:3]:
                    has_bed = (beds_all["acc"].map(acc_core) == acc_core(str(asm))).any()
                    desc.append(f"{fn} (assembly {asm}, chromosome {chrn}, {ln} bp; "
                                f"{'a BED exists for that assembly' if has_bed else 'NO BED for that assembly'})")
                r["where"] = "PAR table (accession belongs to another assembly)"
                r["problem"] = (f"{acc} is not in this species' BED assemblies ({searched}) but IS in: "
                                + "; ".join(desc)
                                + ". Fix: use the accession of the same chromosome in the assembly you have a "
                                  "BED for (PAR coordinates must be on that assembly), or add that assembly's BED.")
            else:
                r["where"] = "PAR table (accession not found anywhere)"
                r["problem"] = (f"{acc} is not in ANY seq_report you have -- probably a typo, or from an "
                                f"assembly you have no seq_report for. Searched this species' assemblies: "
                                f"{searched}.")
            if notes and assemblies:
                r["problem"] += " | Also: " + " | ".join(notes)
        rows.append(r)
    return rows


def process_species(species, par_sp, beds_all, seqs_all, out_dir, autosome_count,
                    window_size, window_sets):
    t0 = time.time()
    targets, autos = resolve_species(species, par_sp, beds_all, seqs_all, autosome_count)

    ## Read each needed BED once, keeping only rows on needed sequences
    by_bed = {}
    for t in targets + autos:
        by_bed.setdefault(t["asm"]["bed"]["path"], []).append(t)
    bed_data = {}
    for path, ts in by_bed.items():
        names = set(a for t in ts for a in t["rec"]["aliases"])
        df = read_bed_subset(path, names)
        df["major"] = df["repeat_type"].map(major_category)
        df = df[df["major"].notna()]                  # drop ARTEFACT
        bed_data[path] = {s: g for s, g in df.groupby("seq")}

    def attach_bed_seq(t):
        data = bed_data[t["asm"]["bed"]["path"]]
        present = [a for a in t["rec"]["aliases"] if a in data]
        if len(present) > 1:
            raise ValueError(f"{species}: several aliases of {t['rec']['Chr']} in BED: {present}")
        t["bed_seq"] = present[0] if present else None
        t["rows"] = data.get(t["bed_seq"]) if present else None
        return t

    targets = [attach_bed_seq(t) for t in targets]
    for t in targets:
        if t["bed_seq"] is None:
            raise ValueError(f"[BED] {species}: {t['role']} {t['par']['Chr_accession']} is in the seq_report "
                             f"(names: {', '.join(t['rec']['aliases'])}) but none of those names occur in "
                             f"column 1 of {os.path.basename(t['asm']['bed']['path'])}")
        L = t["rec"]["SeqBP"]
        if t["par"]["PAR_end"] > L:
            raise ValueError(f"[PAR TABLE] {species}: {t['role']} PAR end {t['par']['PAR_end']:,} > chromosome "
                             f"length {L:,} ({t['par']['Chr_accession']})")
    autos = [attach_bed_seq(a) for a in autos]
    autos = [a for a in autos if a["bed_seq"] is not None][:autosome_count]

    sets = repeat_sets()
    out_rows, win_rows = [], []

    def coverage_for(rows_df, cut, classes):
        if rows_df is None or rows_df.empty:
            return Coverage(np.empty(0, np.int64), np.empty(0, np.int64))
        m = np.ones(len(rows_df), dtype=bool)
        if classes is not None:
            m &= rows_df["major"].isin(classes).to_numpy()
        if cut is not None:
            m &= (rows_df["div"] < cut).to_numpy()      # NaN divergence -> excluded from cutoffs
        sub = rows_df[m]
        return Coverage(*merge_intervals(sub["start"].to_numpy(np.int64), sub["end"].to_numpy(np.int64)))

    def emit(base, region, pieces, cov, set_name, div_lab):
        reg_bp = int(sum(b - a for a, b in pieces))
        rep_bp = int(sum(int(cov.bp(a, b)) for a, b in pieces))
        out_rows.append({**base, "Region": region, "RepeatSet": set_name, "Divergence": div_lab,
                         "RegionBP": reg_bp, "RepeatBP": rep_bp,
                         "RepeatPct": round(100.0 * rep_bp / reg_bp, 6) if reg_bp else np.nan})

    def emit_windows(base, region, pieces, cov, set_name, div_lab):
        for a, b in pieces:
            ws = np.arange(a, b, window_size, dtype=np.int64)
            we = np.minimum(ws + window_size, b)
            rb = cov.bp(ws, we)
            win_rows.append(pd.DataFrame({
                **{k: base[k] for k in ("Species", "SexChrRole", "Chr", "Chr_accession", "BED_seq")},
                "Region": region, "RepeatSet": set_name, "Divergence": div_lab,
                "Window_start": ws, "Window_end": we, "WindowBP": we - ws,
                "RepeatBP": rb, "RepeatPct": np.round(100.0 * rb / (we - ws), 6),
            }))

    lineage = par_sp["Lineage"].iloc[0]

    ## Sex chromosomes: PAR / nonPAR / whole
    for t in targets:
        L = t["rec"]["SeqBP"]
        ps, pe = t["par"]["PAR_start"], t["par"]["PAR_end"]
        regions = {
            "PAR": [(ps, pe)],
            "nonPAR": [(a, b) for a, b in [(0, ps), (pe, L)] if b > a],
            "whole_chr": [(0, L)],
        }
        base = dict(Species=species, Lineage=lineage, SexChrRole=t["role"], Chr=t["rec"]["Chr"],
                    Chr_accession=t["par"]["Chr_accession"], accession_match=t["acc_match"],
                    label_ok=t["label_ok"], BED_seq=t["bed_seq"],
                    Assembly=t["asm"]["bed"]["acc"], Haplotype=t["asm"]["bed"]["hap"],
                    BED_source=t["asm"]["bed"]["src"], ChrBP=L, PAR_start=ps, PAR_end=pe,
                    PAR_uncertain=t["par"]["PAR_uncertain"],
                    seq_report_note=t["rec"].get("seq_report_note", ""))
        for set_name, div_lab, cut, classes in sets:
            cov = coverage_for(t["rows"], cut, classes)
            for region, pieces in regions.items():
                emit(base, region, pieces, cov, set_name, div_lab)
                if window_size > 0 and set_name in window_sets and region != "whole_chr":
                    emit_windows(base, region, pieces, cov, set_name, div_lab)

    ## Control autosomes: each whole + pooled
    if autos:
        for set_name, div_lab, cut, classes in sets:
            pooled_reg, pooled_rep = 0, 0
            for a in autos:
                L = a["rec"]["SeqBP"]
                cov = coverage_for(a["rows"], cut, classes)
                base = dict(Species=species, Lineage=lineage, SexChrRole="autosome_control",
                            Chr=a["rec"]["Chr"], Chr_accession=a["rec"]["aliases"][0],
                            accession_match="", label_ok=True, BED_seq=a["bed_seq"],
                            Assembly=a["asm"]["bed"]["acc"], Haplotype=a["asm"]["bed"]["hap"],
                            BED_source=a["asm"]["bed"]["src"], ChrBP=L,
                            PAR_start=np.nan, PAR_end=np.nan, PAR_uncertain=False)
                emit(base, "autosome", [(0, L)], cov, set_name, div_lab)
                if window_size > 0 and set_name in window_sets:
                    emit_windows(base, "autosome", [(0, L)], cov, set_name, div_lab)
                pooled_reg += L
                pooled_rep += int(cov.bp(0, L))
            out_rows.append(dict(
                Species=species, Lineage=lineage, SexChrRole="autosome_control",
                Chr=",".join(a["rec"]["Chr"] for a in autos), Chr_accession="", accession_match="",
                label_ok=True, BED_seq="", Assembly=autos[0]["asm"]["bed"]["acc"],
                Haplotype=autos[0]["asm"]["bed"]["hap"], BED_source=autos[0]["asm"]["bed"]["src"],
                ChrBP=pooled_reg, PAR_start=np.nan, PAR_end=np.nan, PAR_uncertain=False,
                Region=f"first_{len(autos)}_autosomes", RepeatSet=set_name, Divergence=div_lab,
                RegionBP=pooled_reg, RepeatBP=pooled_rep,
                RepeatPct=round(100.0 * pooled_rep / pooled_reg, 6) if pooled_reg else np.nan))

    res = pd.DataFrame(out_rows)
    sp_dir = os.path.join(out_dir, "per_species")
    res.to_csv(os.path.join(sp_dir, f"{species}_PAR_nonPAR_repeat_density.tsv"), sep="\t", index=False)
    if win_rows:
        pd.concat(win_rows, ignore_index=True).to_csv(
            os.path.join(sp_dir, f"{species}_PAR_nonPAR_windows.tsv.gz"), sep="\t", index=False)
    return len(res), round(time.time() - t0, 1)


def run_one(species, par_sp, beds_all, seqs_all, args_d):
    """Worker wrapper: never raises, returns a status row."""
    global ALLOW_SEQREPORT_MISMATCH          # worker processes don't inherit main()'s setting on macOS
    ALLOW_SEQREPORT_MISMATCH = args_d.get("allow_seqreport_mismatch", True)
    try:
        n, secs = process_species(species, par_sp, beds_all, seqs_all, args_d["out_dir"],
                                  args_d["autosome_count"], args_d["window_size"],
                                  args_d["window_sets"])
        return dict(Species=species, status="ok", rows=n, seconds=secs, message="")
    except Exception as e:
        return dict(Species=species, status="FAILED", message=f"{type(e).__name__}: {e}",
                    traceback=traceback.format_exc())


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--par_table", required=True)
    ap.add_argument("--bed_dir", required=True)
    ap.add_argument("--seq_report_dir", required=True, nargs="+",
                    help="one or more dirs with {Species}_{ACC}.{hap}_seq_report.tsv files")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--jobs", type=int, default=4, help="species processed in parallel")
    ap.add_argument("--species", nargs="*", help="only these species (for testing)")
    ap.add_argument("--autosome_count", type=int, default=3, help="control autosomes (0 = none)")
    ap.add_argument("--window_size", type=int, default=0,
                    help="window size in bp for per-window output (0 = no windows)")
    ap.add_argument("--window_sets", default="All repeats,All TEs",
                    help="comma-separated RepeatSets written per window")
    ap.add_argument("--check_only", action="store_true",
                    help="diagnose inputs only: says whether the PAR table, a seq_report or a BED is "
                         "the problem for each chromosome (no repeat calculations)")
    ap.add_argument("--check_bed", action="store_true",
                    help="with --check_only: also confirm each chromosome name occurs in its BED "
                         "(slower: scans BED column 1)")
    ap.add_argument("--strict_seq_report", action="store_true",
                    help="refuse seq_reports whose internal 'Assembly Accession' differs from the "
                         "BED's accession (default: accept them if the chromosome accession matches exactly)")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    global ALLOW_SEQREPORT_MISMATCH
    ALLOW_SEQREPORT_MISMATCH = not args.strict_seq_report
    out_dir = os.path.expanduser(args.out_dir)
    os.makedirs(os.path.join(out_dir, "per_species"), exist_ok=True)

    par = read_par_table(os.path.expanduser(args.par_table))
    beds, seqs = index_files(os.path.expanduser(args.bed_dir), args.seq_report_dir)
    print(f"PAR table: {par['Species'].nunique()} species | BEDs indexed: {len(beds)} | "
          f"seq_reports indexed: {len(seqs)}", flush=True)

    species_list = list(dict.fromkeys(par["Species"]))
    if args.species:
        species_list = [s for s in species_list if s in set(args.species)]

    todo = []
    for sp in species_list:
        done = os.path.join(out_dir, "per_species", f"{sp}_PAR_nonPAR_repeat_density.tsv")
        if not args.check_only and os.path.exists(done) and not args.overwrite:
            print(f"  skip {sp} (output exists)", flush=True)
            continue
        todo.append(sp)

    args_d = dict(out_dir=out_dir, autosome_count=args.autosome_count,
                  window_size=args.window_size, check_only=args.check_only,
                  allow_seqreport_mismatch=ALLOW_SEQREPORT_MISMATCH,
                  window_sets=set(s.strip() for s in args.window_sets.split(",")))

    if args.check_only:
        print("Indexing every seq_report so misplaced accessions can be traced ...", flush=True)
        gidx = build_global_alias_index(seqs)
        rows = []
        for i, sp in enumerate(todo, start=1):
            try:
                rows += diagnose_species(sp, par[par["Species"] == sp], beds, seqs, gidx, args.check_bed)
            except Exception as e:
                rows.append(dict(Species=sp, where="script error", problem=f"{type(e).__name__}: {e}"))
            if args.check_bed:
                print(f"  [{i}/{len(todo)}] {sp}", flush=True)
        chk = pd.DataFrame(rows)
        out = os.path.join(out_dir, "PAR_input_check.tsv")
        chk.to_csv(out, sep="\t", index=False)
        bad = chk[chk["where"] != "OK"]
        print(f"\n{len(chk)} chromosome entries checked: {(chk['where'] == 'OK').sum()} OK, "
              f"{len(bad)} with something to fix.\n")
        if len(bad):
            print(bad["where"].value_counts().to_string(), "\n")
            for r in bad.itertuples():
                print(f"{r.Species}  {r.SexChrRole}  {r.Chr_accession}")
                print(f"    WHERE  : {r.where}")
                print(f"    PROBLEM: {r.problem}\n")
        print(f"Full table: {out}")
        return

    status = []
    with ProcessPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = {ex.submit(run_one, sp, par[par["Species"] == sp], beds,
                          seqs, args_d): sp for sp in todo}
        for i, f in enumerate(as_completed(futs), start=1):
            r = f.result()
            status.append(r)
            msg = r["message"] if r["status"] != "ok" else (
                "" if args.check_only else f"{r['rows']} rows, {r['seconds']} s")
            print(f"[{i}/{len(todo)}] {r['Species']}: {r['status']} {msg}", flush=True)

    st = pd.DataFrame([{k: v for k, v in r.items() if k not in ("check", "traceback")} for r in status])
    st.to_csv(os.path.join(out_dir, "PAR_run_status.tsv"), sep="\t", index=False)
    failed = [r for r in status if r["status"] != "ok"]
    if failed:
        with open(os.path.join(out_dir, "PAR_run_errors.log"), "w") as fh:
            for r in failed:
                fh.write(f"### {r['Species']}\n{r.get('traceback', r['message'])}\n")

    if True:
        ## Combine every per-species table (including ones from earlier runs)
        files = sorted(f for f in os.listdir(os.path.join(out_dir, "per_species"))
                       if f.endswith("_PAR_nonPAR_repeat_density.tsv"))
        if files:
            allres = pd.concat([pd.read_csv(os.path.join(out_dir, "per_species", f), sep="\t")
                                for f in files], ignore_index=True)
            allres.to_csv(os.path.join(out_dir, "PAR_nonPAR_repeat_density_all_species.tsv"),
                          sep="\t", index=False)
            print(f"\nCombined {len(files)} species -> PAR_nonPAR_repeat_density_all_species.tsv")

    print(f"\n{len(status) - len(failed)} ok, {len(failed)} failed"
          + (f" -- see {os.path.join(out_dir, 'PAR_run_errors.log')}" if failed else ""))


if __name__ == "__main__":
    main()