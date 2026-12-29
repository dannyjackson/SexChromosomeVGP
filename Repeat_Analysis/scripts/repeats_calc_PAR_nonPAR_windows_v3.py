#!/usr/bin/env python3
import gzip
import os
import re
import argparse
import subprocess
import tempfile
from collections import defaultdict

import pandas as pd

MAJOR_CATEGORIES = [
    "LINEs/PLEs",
    "LTRs",
    "DNA",
    "SINEs",
    "RC",
    "Retroposon",
    "Satellite",
    "Simple_repeat",
    "Low_complexity",
    "Structural_RNAs",
    "Unknown",
]

STRUCTURAL_RNA_HEADS = {"RNA", "snRNA", "rRNA", "tRNA", "scRNA", "srpRNA"}
UCSC_NAME_SPECIES = {"Homo_sapiens", "Pan_troglodytes", "Pongo_abelii", "Pongo_pygmaeus"}


def parse_species_accession(bed_path):
    """
    Parses species and assembly accession from BED filenames like:
      Species_GCA_012345678.1_hap1.repeatMasker.out.bed
      Species_GCA_012345678.1_hap1.repMask.out.bed
    """
    base = os.path.basename(bed_path)
    base = re.sub(r"\.gz$", "", base)
    m = re.search(r"(GCF|GCA)_[0-9]+\.[0-9]+", base)
    if not m:
        raise ValueError(f"Could not parse accession from BED filename: {bed_path}")
    acc = m.group(0)
    species = base.split("_" + acc)[0]
    return species, acc


def major_category(rtype):
    if pd.isna(rtype) or str(rtype).strip() == "":
        return "Unknown"
    s = str(rtype).strip()
    if s == "ARTEFACT":
        return None
    head = s.split("/", 1)[0]
    head_clean = head.rstrip("?")
    if head_clean in STRUCTURAL_RNA_HEADS:
        return "Structural_RNAs"
    if head_clean == "Low_complexity":
        return "Low_complexity"
    if head_clean in {"PLE", "LINE"}:
        return "LINEs/PLEs"
    if head_clean == "LTR":
        return "LTRs"
    if head_clean == "SINE":
        return "SINEs"
    if head_clean == "Retroposon":
        return "Retroposon"
    if head_clean in {"DNA", "RC", "Satellite", "Simple_repeat", "Unknown"}:
        return head_clean
    return "Unknown"


def te_family(rtype):
    if pd.isna(rtype) or str(rtype).strip() == "":
        return "NA"
    s = str(rtype).strip()
    if s == "ARTEFACT" or "?" in s or "/" not in s:
        return "NA"
    fam = s.split("/", 1)[1].strip()
    return fam if fam else "NA"


def natural_chr_sort_key(chr_label):
    s = str(chr_label).strip()
    core = s[3:] if s.startswith("Chr") else s
    # Chr1, Chr2, Chr3 first, then alphanumeric labels like Chr1A, ChrA1.
    if re.fullmatch(r"[0-9]+", core):
        return (0, int(core), "")
    m = re.fullmatch(r"([0-9]+)([A-Za-z]+)", core)
    if m:
        return (1, int(m.group(1)), m.group(2))
    return (2, 10**9, core)


def is_autosome_chr(chr_label):
    s = str(chr_label).strip()
    if not s.startswith("Chr"):
        return False
    core = s[3:].upper()
    if re.fullmatch(r"[XYZW][0-9]*", core):
        return False
    if core in {"M", "MT", "MITO", "MITOCHONDRION"}:
        return False
    return True


def run_cmd(cmd, stdout=None):
    subprocess.run(cmd, check=True, stdout=stdout)


CLASS_RE = re.compile(
    r"^(DNA|SINE|LINE|LTR|RC|Retroposon|PLE|Simple_repeat|Low_complexity|Satellite|"
    r"Unknown|Unspecified|Other|ARTEFACT|rRNA|tRNA|snRNA|scRNA|srpRNA|RNA)([?/]|$)"
)
TE_CLASS_RE = re.compile(r"^(DNA|SINE|LINE|LTR|RC|Retroposon|PLE)([?/]|$)")
ACC_VERSION_RE = re.compile(r"([A-Z]{1,2}_?[0-9]+)\.[0-9]+")

def open_text(path):
    """Open plain or gzipped text transparently."""
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def detect_class_col(bed_path, n_lines=2000):
    """
    Return (ncols, class_col) where class_col is the 0-based column (>=3) in which
    most rows look like a RepeatMasker class ("LINE/L1", "Simple_repeat", "DNA?/hAT").
    Handles: reduced RM BEDs (chr start end div class id), length-filtered BEDs,
    Earl Grey filteredRepeats (chr start end div class name), Earl Grey BED6
    (chr start end class score strand).
    """
    ncols = None
    hits = defaultdict(int)
    n = 0
    with open_text(bed_path) as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3 or not parts[1].isdigit():
                continue
            if ncols is None:
                ncols = len(parts)
            n += 1
            for i in range(3, len(parts)):
                if CLASS_RE.match(parts[i]):
                    hits[i] += 1
            if n >= n_lines:
                break
    if ncols is None:
        raise ValueError(f"BED file is empty: {bed_path}")
    if not hits:
        raise ValueError(f"No column looks like a RepeatMasker class in {bed_path}")
    best = max(hits, key=hits.get)
    if hits[best] < 0.5 * n:
        raise ValueError(
            f"Could not confidently detect class column in {bed_path} "
            f"(best col {best + 1}: {hits[best]}/{n} rows)"
        )
    return ncols, best


def load_repeat_bed(bed_path):
    ncols, class_col = detect_class_col(bed_path)

    if ncols >= 15:
        # Converted RepeatMasker .out BED format (original, un-reduced)
        df = pd.read_csv(
            bed_path,
            sep="\t",
            header=None,
            usecols=[0, 1, 2, 3, 10, 14],
            names=["seq", "start", "end", "rep_name", "repeat_type", "rm_id"],
            dtype={"seq": str, "start": "int64", "end": "int64",
                   "rep_name": str, "repeat_type": str, "rm_id": str},
            comment="#",
        )
        if class_col != 10:
            raise ValueError(
                f"{bed_path}: >=15 columns but class detected in column {class_col + 1}, not 11"
            )
    else:
        # Reduced / length-filtered / Earl Grey BEDs: class column detected by content.
        # The column after the class (if any) is the RM element ID or Earl Grey name.
        name_col = class_col + 1 if class_col + 1 < ncols else None
        usecols = [0, 1, 2, class_col] + ([name_col] if name_col is not None else [])
        names = ["seq", "start", "end", "repeat_type"] + (["rep_name"] if name_col is not None else [])
        df = pd.read_csv(
            bed_path,
            sep="\t",
            header=None,
            usecols=usecols,
            names=None,
            dtype=str,
            comment="#",
        )
        df = df[usecols]
        df.columns = names
        df = df[df["start"].str.fullmatch(r"[0-9]+", na=False)].copy()
        df["start"] = df["start"].astype("int64")
        df["end"] = df["end"].astype("int64")
        if "rep_name" not in df.columns:
            df["rep_name"] = df["repeat_type"]
        # numeric 6th column = RepeatMasker element ID; otherwise it is a name
        df["rm_id"] = df["rep_name"].where(df["rep_name"].str.fullmatch(r"[0-9]+", na=False), "NA")

    print(f"Loaded {len(df):,} rows from {os.path.basename(bed_path)} "
          f"({ncols} cols, class column {class_col + 1})")

    df["repeat_type"] = df["repeat_type"].astype(str).str.strip()
    df = df[df["repeat_type"] != "ARTEFACT"].copy()
    if not df["repeat_type"].str.match(TE_CLASS_RE).any():
        raise ValueError(f"No TE-class rows (DNA/SINE/LINE/LTR/RC/Retroposon/PLE) in {bed_path}")
    df["major_type"] = df["repeat_type"].apply(major_category)
    df["family"] = df["repeat_type"].apply(te_family)

    return df


def parse_par_table(par_table_path):
    """
    Input CSV with no header:
      Species,accession:start-end
    Example:
      Aegotheles_albertisi,CM078494.1:0-3571166
    Coordinates are treated as BED-style 0-based, end-exclusive.
    """
    out = {}
    with open(par_table_path) as f:
        for line_no, raw in enumerate(f, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(",")
            if len(parts) != 2:
                raise ValueError(f"PAR table line {line_no} should have 2 comma-separated fields: {line}")
            species = parts[0].strip()
            loc = parts[1].strip()
            m = re.fullmatch(r"([^:]+):([0-9]+)-([0-9]+)", loc)
            if not m:
                raise ValueError(f"Could not parse PAR coordinate on line {line_no}: {line}")
            par_seq = m.group(1)
            par_start = int(m.group(2))
            par_end = int(m.group(3))
            if par_end <= par_start:
                raise ValueError(f"PAR end <= start on line {line_no}: {line}")
            out[species] = {
                "PAR_input_seq": par_seq,
                "PAR_start": par_start,
                "PAR_end": par_end,
            }
    return out


def load_seq_report_map(seq_report_path, species, accession, bed_seqs):
    df = pd.read_csv(seq_report_path, sep="\t", dtype=str)
    needed = [
        "Assembly Accession",
        "Molecule type", "Role", "Chromosome name", "Seq length",
        "GenBank seq accession", "RefSeq seq accession", "Sequence name", "UCSC style name",
    ]
    for col in needed:
        if col not in df.columns:
            raise ValueError(f"Column '{col}' not found in {seq_report_path}")

    # GCA/GCF-agnostic, version-exact (GCF_036971445.1 matches GCA_036971445.1, not .10)
    acc_core = re.sub(r"^GC[AF]_", "", accession)
    df_core = df["Assembly Accession"].fillna("").str.replace(r"^GC[AF]_", "", regex=True)
    df = df[df_core == acc_core].copy()
    if df.empty:
        raise ValueError(f"No rows in {seq_report_path} matched accession {accession} (GCA/GCF-agnostic)")

    df["Seq length"] = pd.to_numeric(df["Seq length"], errors="coerce")
    if df["Seq length"].isna().any():
        bad = df[df["Seq length"].isna()][["Chromosome name", "GenBank seq accession", "RefSeq seq accession", "Seq length"]]
        raise ValueError(f"Missing/non-numeric Seq length in seq_report:\n{bad.to_string(index=False)}")
    df["Seq length"] = df["Seq length"].astype("int64")
    df["Chr"] = "Chr" + df["Chromosome name"].fillna("NA").astype(str)

    # Prefer GenBank/RefSeq for your VGP RepeatMasker BEDs, but keep other aliases as fallbacks.
    if species in UCSC_NAME_SPECIES:
        alias_cols = ["UCSC style name", "Sequence name", "GenBank seq accession", "RefSeq seq accession"]
    else:
        alias_cols = ["GenBank seq accession", "RefSeq seq accession", "Sequence name", "UCSC style name"]

    rows = []
    alias_to_row = {}
    for idx, r in df.iterrows():
        aliases = []
        for col in alias_cols:
            val = r.get(col)
            if pd.notna(val) and str(val).strip():
                aliases.append(str(val).strip())
        aliases = list(dict.fromkeys(aliases))

        bed_matches = [a for a in aliases if a in bed_seqs]
        if len(bed_matches) > 1:
            raise ValueError(
                f"Multiple aliases matched BED seq names for one seq_report row: "
                f"row={idx}, matches={bed_matches}"
            )
        bed_seq = bed_matches[0] if bed_matches else None
        rec = {
            "SeqID": str(idx),
            "aliases": aliases,
            "bed_seq": bed_seq,
            "Chr": r["Chr"],
            "Role": r["Role"],
            "Molecule_type": r["Molecule type"],
            "SeqBP": int(r["Seq length"]),
        }
        rows.append(rec)
        for a in aliases:
            alias_to_row[a] = rec
        # Also register versionless accessions (CM099876.1 -> CM099876, NC_135547.1 -> NC_135547)
        # so PAR-table entries with or without ".N" both resolve. Exact matches take precedence.
        for a in aliases:
            if ACC_VERSION_RE.fullmatch(a):
                alias_to_row.setdefault(ACC_VERSION_RE.sub(r"\1", a), rec)

    return pd.DataFrame(rows), alias_to_row


def write_bed3(df, out_path):
    cols = ["seq", "start", "end"]
    if df.empty:
        pd.DataFrame(columns=cols).to_csv(out_path, sep="\t", header=False, index=False)
        return
    tmp_unsorted = out_path + ".unsorted"
    df[cols].to_csv(tmp_unsorted, sep="\t", header=False, index=False)
    with open(out_path, "w") as fout:
        run_cmd(["bedtools", "sort", "-i", tmp_unsorted], stdout=fout)
    os.remove(tmp_unsorted)


def merge_bed(in_bed, out_bed):
    with open(out_bed, "w") as fout:
        run_cmd(["bedtools", "merge", "-i", in_bed], stdout=fout)


def read_merged_bed(merged_bed):
    if os.path.getsize(merged_bed) == 0:
        return pd.DataFrame(columns=["seq", "start", "end", "RepeatBP"])
    df = pd.read_csv(merged_bed, sep="\t", header=None, names=["seq", "start", "end"])
    if df.empty:
        return pd.DataFrame(columns=["seq", "start", "end", "RepeatBP"])
    df["RepeatBP"] = df["end"] - df["start"]
    return df


def merge_repeat_subset(df_subset, tempdir, label):
    in_bed = os.path.join(tempdir, f"{label}.input.sorted.bed")
    merged_bed = os.path.join(tempdir, f"{label}.merged.bed")
    write_bed3(df_subset, in_bed)
    merge_bed(in_bed, merged_bed)
    return read_merged_bed(merged_bed)


def make_interval_rows(seq, intervals, region_type, chr_label, seq_bp, source="sex_chr"):
    rows = []
    for i, (s, e) in enumerate(intervals, start=1):
        if e > s:
            rows.append({
                "seq": seq,
                "start": int(s),
                "end": int(e),
                "Region": region_type,
                "Region_part": i,
                "Chr": chr_label,
                "SeqBP": int(seq_bp),
                "Source": source,
            })
    return rows


def make_windows(interval_df, window_size):
    rows = []
    for _, r in interval_df.iterrows():
        w = 0
        for s in range(int(r["start"]), int(r["end"]), window_size):
            e = min(s + window_size, int(r["end"]))
            w += 1
            rows.append({
                "seq": r["seq"],
                "start": s,
                "end": e,
                "WindowBP": e - s,
                "Region": r["Region"],
                "Region_part": r["Region_part"],
                "Chr": r["Chr"],
                "Source": r["Source"],
                "Window_index_in_region_part": w,
            })
    return pd.DataFrame(rows)


def coverage_bp_in_intervals(merged_df, intervals_df, tempdir, label):
    """
    Intersect already-merged repeats with target intervals/windows.
    Returns interval/window rows with RepeatBP and RepeatPct.
    """
    if intervals_df.empty:
        return intervals_df.copy()

    a_path = os.path.join(tempdir, f"{label}.merged_repeats.bed")
    b_path = os.path.join(tempdir, f"{label}.intervals.bed")
    out_path = os.path.join(tempdir, f"{label}.intersect.bed")

    # Add a stable interval id; bedtools output reports this id with each overlap.
    b = intervals_df.copy().reset_index(drop=True)
    b["interval_id"] = [f"I{i}" for i in range(len(b))]

    if merged_df.empty:
        b["RepeatBP"] = 0
    else:
        merged_df[["seq", "start", "end"]].to_csv(a_path, sep="\t", header=False, index=False)
        b[["seq", "start", "end", "interval_id"]].to_csv(b_path, sep="\t", header=False, index=False)
        with open(out_path, "w") as fout:
            run_cmd(["bedtools", "intersect", "-a", a_path, "-b", b_path, "-wao"], stdout=fout)

        # -wao columns: A(seq,start,end), B(seq,start,end,id), overlap_bp
        ov = pd.read_csv(out_path, sep="\t", header=None)
        # For no-overlap rows, B fields are '.', -1, -1, '.', overlap 0.
        ov = ov[ov.iloc[:, -1] > 0].copy()
        if ov.empty:
            bp_by_id = {}
        else:
            bp_by_id = ov.groupby(6)[7].sum().to_dict()
        b["RepeatBP"] = b["interval_id"].map(bp_by_id).fillna(0).astype("int64")

    denom_col = "WindowBP" if "WindowBP" in b.columns else "RegionBP"
    if denom_col not in b.columns:
        b["RegionBP"] = b["end"] - b["start"]
        denom_col = "RegionBP"
    b["RepeatPct"] = (b["RepeatBP"] / b[denom_col].replace({0: pd.NA})) * 100.0
    b["RepeatPct"] = b["RepeatPct"].fillna(0.0)
    return b.drop(columns=["interval_id"])


def sanitize_filename(s):
    return re.sub(r"[^A-Za-z0-9._+-]+", "_", str(s))


def build_repeat_sets(bed_df, include_major_types=False, include_families=False):
    sets = [("allRepeats", "NA", bed_df)]
    if include_major_types:
        for cat in MAJOR_CATEGORIES:
            sets.append((cat, "NA", bed_df[bed_df["major_type"] == cat].copy()))
    if include_families:
        fams = sorted([f for f in bed_df["family"].dropna().unique() if str(f).strip() not in {"", "NA"}])
        for fam in fams:
            sub = bed_df[bed_df["family"] == fam].copy()
            majors = sorted(sub["major_type"].dropna().unique())
            major_label = majors[0] if len(majors) == 1 else ("MULTI" if len(majors) > 1 else "Unknown")
            sets.append((major_label, fam, sub))
    return sets


def main(
    bed_file,
    seq_report_file,
    par_table,
    output_dir,
    haplotype="hap1",
    window_size=50000,
    include_major_types=False,
    include_families=False,
    autosome_count=3,
):
    species, accession = parse_species_accession(bed_file)
    os.makedirs(output_dir, exist_ok=True)

    par_by_species = parse_par_table(par_table)
    if species not in par_by_species:
        raise ValueError(f"Species {species} not found in PAR table: {par_table}")
    par_info = par_by_species[species]

    bed_df = load_repeat_bed(bed_file)
    bed_seqs = set(bed_df["seq"].unique())
    seq_map_df, alias_to_row = load_seq_report_map(seq_report_file, species, accession, bed_seqs)

    par_input_seq = par_info["PAR_input_seq"]
    if par_input_seq not in alias_to_row:
        raise ValueError(
            f"PAR accession {par_input_seq} for {species} was not found in seq_report aliases. "
            f"Check that the PAR table accession matches GenBank/RefSeq/Sequence name."
        )
    sex_row = alias_to_row[par_input_seq]
    sex_bed_seq = sex_row["bed_seq"]
    if sex_bed_seq is None:
        raise ValueError(
            f"PAR chromosome {par_input_seq} was found in seq_report, but none of its aliases were present "
            f"in the RepeatMasker BED seq names for {species}."
        )

    sex_chr_len = int(sex_row["SeqBP"])
    par_start = int(par_info["PAR_start"])
    par_end = int(par_info["PAR_end"])
    if par_start < 0 or par_end > sex_chr_len:
        raise ValueError(
            f"PAR interval {par_input_seq}:{par_start}-{par_end} falls outside seq length {sex_chr_len} for {species}."
        )

    # Region-level intervals. Non-PAR is the complement of PAR on the same sex chromosome.
    region_rows = []
    region_rows += make_interval_rows(
        sex_bed_seq,
        [(par_start, par_end)],
        "PAR",
        sex_row["Chr"],
        sex_chr_len,
        source="sex_chr",
    )
    nonpar_intervals = [(0, par_start), (par_end, sex_chr_len)]
    region_rows += make_interval_rows(
        sex_bed_seq,
        nonpar_intervals,
        "nonPAR",
        sex_row["Chr"],
        sex_chr_len,
        source="sex_chr",
    )
    region_df = pd.DataFrame(region_rows)
    region_df["RegionBP"] = region_df["end"] - region_df["start"]

    # First N autosomes: assembled chromosome rows only, with BED matches.
    autosome_rows = seq_map_df[
        (seq_map_df["Molecule_type"] == "Chromosome") &
        (seq_map_df["Role"] == "assembled-molecule") &
        (seq_map_df["Chr"].apply(is_autosome_chr)) &
        (seq_map_df["bed_seq"].notna())
    ].copy()
    autosome_rows = autosome_rows.sort_values("Chr", key=lambda s: s.map(natural_chr_sort_key)).head(autosome_count)
    if len(autosome_rows) < autosome_count:
        raise ValueError(
            f"Only found {len(autosome_rows)} assembled autosomes with BED aliases for {species}; "
            f"expected {autosome_count}."
        )

    auto_interval_rows = []
    for _, ar in autosome_rows.iterrows():
        auto_interval_rows += make_interval_rows(
            ar["bed_seq"],
            [(0, int(ar["SeqBP"]))],
            "autosome",
            ar["Chr"],
            int(ar["SeqBP"]),
            source="autosome_control",
        )
    auto_region_df = pd.DataFrame(auto_interval_rows)
    auto_region_df["RegionBP"] = auto_region_df["end"] - auto_region_df["start"]

    # Windows for PAR/non-PAR and first autosomes.
    sex_window_df = make_windows(region_df, window_size)
    auto_window_df = make_windows(auto_region_df, window_size)

    summary_rows = []
    window_rows = []

    with tempfile.TemporaryDirectory(prefix=f"{species}_{accession}_PAR_", dir=output_dir) as tempdir:
        for repeat_label, te_family_val, sub in build_repeat_sets(
            bed_df,
            include_major_types=include_major_types,
            include_families=include_families,
        ):
            safe_label = sanitize_filename(f"{repeat_label}_{te_family_val}")
            merged_df = merge_repeat_subset(sub, tempdir, safe_label)

            # Sex-chr PAR/non-PAR regional density.
            region_cov = coverage_bp_in_intervals(
                merged_df,
                region_df,
                tempdir,
                f"{safe_label}.sex_regions",
            )
            # Collapse nonPAR pieces into one total row while retaining PAR as total row.
            region_totals = region_cov.groupby(["Region", "Chr", "Source"], as_index=False).agg(
                Region_start=("start", "min"),
                Region_end=("end", "max"),
                RegionBP=("RegionBP", "sum"),
                RepeatBP=("RepeatBP", "sum"),
            )
            region_totals["RepeatPct"] = (region_totals["RepeatBP"] / region_totals["RegionBP"].replace({0: pd.NA})) * 100.0
            region_totals["RepeatPct"] = region_totals["RepeatPct"].fillna(0.0)

            # Autosome-control total across first N autosomes, plus per-autosome totals.
            auto_cov = coverage_bp_in_intervals(
                merged_df,
                auto_region_df,
                tempdir,
                f"{safe_label}.auto_regions",
            )
            auto_by_chr = auto_cov.groupby(["Chr", "Source"], as_index=False).agg(
                RegionBP=("RegionBP", "sum"),
                RepeatBP=("RepeatBP", "sum"),
            )
            auto_by_chr["Region"] = "autosome"
            auto_by_chr["RepeatPct"] = (auto_by_chr["RepeatBP"] / auto_by_chr["RegionBP"].replace({0: pd.NA})) * 100.0
            auto_by_chr["RepeatPct"] = auto_by_chr["RepeatPct"].fillna(0.0)

            auto_total = pd.DataFrame([{
                "Region": f"first_{autosome_count}_autosomes",
                "Chr": ",".join(auto_by_chr["Chr"].tolist()),
                "Source": "autosome_control",
                "Region_start": 0,
                "Region_end": pd.NA,
                "RegionBP": int(auto_by_chr["RegionBP"].sum()),
                "RepeatBP": int(auto_by_chr["RepeatBP"].sum()),
            }])
            auto_total["RepeatPct"] = (auto_total["RepeatBP"] / auto_total["RegionBP"].replace({0: pd.NA})) * 100.0
            auto_total["RepeatPct"] = auto_total["RepeatPct"].fillna(0.0)

            for frame in [region_totals, auto_by_chr, auto_total]:
                for _, r in frame.iterrows():
                    summary_rows.append({
                        "Species": species,
                        "Accession": accession,
                        "Haplotype": haplotype,
                        "Repeat_type": repeat_label,
                        "TE_Family": te_family_val,
                        "PAR_input_seq": par_input_seq,
                        "BED_seq": sex_bed_seq if r["Source"] == "sex_chr" else "NA",
                        "Region": r["Region"],
                        "Chr": r["Chr"],
                        "Source": r["Source"],
                        "RegionBP": int(r["RegionBP"]),
                        "RepeatBP": int(r["RepeatBP"]),
                        "RepeatPct": round(float(r["RepeatPct"]), 6),
                    })

            # Window-level densities.
            sex_win_cov = coverage_bp_in_intervals(
                merged_df,
                sex_window_df,
                tempdir,
                f"{safe_label}.sex_windows",
            )
            auto_win_cov = coverage_bp_in_intervals(
                merged_df,
                auto_window_df,
                tempdir,
                f"{safe_label}.auto_windows",
            )
            for frame in [sex_win_cov, auto_win_cov]:
                for _, r in frame.iterrows():
                    window_rows.append({
                        "Species": species,
                        "Accession": accession,
                        "Haplotype": haplotype,
                        "Repeat_type": repeat_label,
                        "TE_Family": te_family_val,
                        "PAR_input_seq": par_input_seq,
                        "seq": r["seq"],
                        "Chr": r["Chr"],
                        "Source": r["Source"],
                        "Region": r["Region"],
                        "Region_part": int(r["Region_part"]),
                        "Window_index_in_region_part": int(r["Window_index_in_region_part"]),
                        "Window_start": int(r["start"]),
                        "Window_end": int(r["end"]),
                        "WindowBP": int(r["WindowBP"]),
                        "RepeatBP": int(r["RepeatBP"]),
                        "RepeatPct": round(float(r["RepeatPct"]), 6),
                    })

    summary_df = pd.DataFrame(summary_rows)
    window_df = pd.DataFrame(window_rows)

    summary_out = os.path.join(output_dir, f"{species}_{accession}_{haplotype}_PAR_nonPAR_repeat_density_summary.tsv")
    windows_out = os.path.join(output_dir, f"{species}_{accession}_{haplotype}_PAR_nonPAR_50kb_windows.tsv")
    summary_df.to_csv(summary_out, sep="\t", index=False)
    window_df.to_csv(windows_out, sep="\t", index=False)

    print(f"Wrote: {summary_out}")
    print(f"Wrote: {windows_out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description=(
            "Calculate RepeatMasker density in sex-chromosome PAR/non-PAR regions and "
            "in fixed windows, plus first-N-autosome control windows."
        )
    )
    ap.add_argument("bed_file")
    ap.add_argument("seq_report_file")
    ap.add_argument("par_table", help="CSV: Species,seq_accession:start-end")
    ap.add_argument("output_dir")
    ap.add_argument("--haplotype", default="hap1")
    ap.add_argument("--window_size", type=int, default=50000)
    ap.add_argument("--autosome_count", type=int, default=3)
    ap.add_argument("--include_major_types", action="store_true")
    ap.add_argument("--include_families", action="store_true")
    args = ap.parse_args()

    main(
        bed_file=args.bed_file,
        seq_report_file=args.seq_report_file,
        par_table=args.par_table,
        output_dir=args.output_dir,
        haplotype=args.haplotype,
        window_size=args.window_size,
        include_major_types=args.include_major_types,
        include_families=args.include_families,
        autosome_count=args.autosome_count,
    )
