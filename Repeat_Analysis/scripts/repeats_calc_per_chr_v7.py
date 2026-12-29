#!/usr/bin/env python3
"""
Per-chromosome repeat percentages from merged (non-overlapping) repeat annotations.

v7: reads EarlGrey *.filteredRepeats.bed or RepeatMasker BEDs (format auto-detected from column count;
    --bed_format earlgrey|rmsk asserts it).

EarlGrey filteredRepeats.bed columns (0-based, half-open):
  seq  start  end  Class/Family  score  strand
"""
import os
import re
import sys
import argparse
import subprocess
import tempfile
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
    "Uncaught",   # class heads not recognised below; should be 0 bp; check the log if not
]

STRUCTURAL_RNA_HEADS = {"RNA", "snRNA", "rRNA", "tRNA", "scRNA", "srpRNA"}

UCSC_NAME_SPECIES = {"Homo_sapiens", "Pan_troglodytes", "Pongo_abelii", "Pongo_pygmaeus"}

BED_SUFFIXES = [r"\.filteredRepeats\.bed$", r"\.repMask\.out\.bed$", r"\.repeatMasker\.out\.bed$"]


def parse_species_accession(bed_path):
    base = os.path.basename(bed_path)
    for suf in BED_SUFFIXES:
        base = re.sub(suf, "", base)
    m = re.search(r"(GCF|GCA)_[0-9]+\.[0-9]+", base)
    if not m:
        raise ValueError(f"Could not parse accession from BED filename: {bed_path}")
    acc = m.group(0)
    species = base.split("_" + acc)[0]
    return species, acc


def gca_gcf_twin(acc):
    if acc.startswith("GCA_"):
        return "GCF_" + acc[4:]
    if acc.startswith("GCF_"):
        return "GCA_" + acc[4:]
    return None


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

    return "Uncaught"


def te_family(rtype):
    if pd.isna(rtype) or str(rtype).strip() == "":
        return "NA"
    s = str(rtype).strip()
    if s == "ARTEFACT":
        return "NA"
    # uncertain labels count toward totals, but not family rows
    if "?" in s:
        return "NA"
    if "/" not in s:
        return "NA"
    fam = s.split("/", 1)[1].strip()
    return fam if fam else "NA"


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


def detect_bed_format(bed_path):
    """EarlGrey filteredRepeats.bed has 6 columns; the RepeatMasker BED has >= 15."""
    with open(bed_path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                n = len(line.rstrip("\n").split("\t"))
                if n == 6:
                    return "earlgrey"
                if n >= 15:
                    return "rmsk"
                raise ValueError(f"{bed_path}: {n} columns; not an EarlGrey (6) or RepeatMasker (>=15) BED")
    raise ValueError(f"{bed_path}: no data lines")


def load_repeat_bed(bed_path, bed_format="auto"):
    """Return seq/start/end/repeat_type (+ major_type, family) for either BED format."""
    detected = detect_bed_format(bed_path)
    if bed_format == "auto":
        bed_format = detected
    elif bed_format != detected:
        raise ValueError(f"{bed_path}: --bed_format {bed_format} given, but file looks like {detected}")

    if bed_format == "earlgrey":
        df = pd.read_csv(
            bed_path, sep="\t", header=None, comment="#",
            usecols=[0, 1, 2, 3],
            names=["seq", "start", "end", "repeat_type"],
            dtype={"seq": str, "start": "int64", "end": "int64", "repeat_type": str},
        )
    elif bed_format == "rmsk":
        df = pd.read_csv(
            bed_path, sep="\t", header=None,
            usecols=[0, 1, 2, 10],
            names=["seq", "start", "end", "repeat_type"],
            dtype={"seq": str, "start": "int64", "end": "int64", "repeat_type": str},
        )
    else:
        raise ValueError(f"Unknown bed_format: {bed_format}")

    df["repeat_type"] = df["repeat_type"].astype(str).str.strip()
    df = df[df["repeat_type"] != "ARTEFACT"].copy()

    bad = df[df["end"] <= df["start"]]
    if not bad.empty:
        print(f"WARNING: {len(bad)} intervals with end <= start dropped", file=sys.stderr)
        df = df[df["end"] > df["start"]].copy()

    df["major_type"] = df["repeat_type"].apply(major_category)
    df["family"] = df["repeat_type"].apply(te_family)

    uncaught = df.loc[df["major_type"] == "Uncaught", "repeat_type"].value_counts()
    if not uncaught.empty:
        print("WARNING: unrecognised repeat classes (counted as 'Uncaught'):\n"
              + uncaught.to_string(), file=sys.stderr)
    return df, bed_format


def load_seq_map(seq_report_path, species, accession, bed_seqs, genome_mode=False):
    """
    One row per physical sequence in the seq_report.
    If multiple alias fields match BED names for the same row, fail.
    Accepts a seq_report for the exact accession or its GCA<->GCF twin.
    """
    df = pd.read_csv(seq_report_path, sep="\t", dtype=str)

    needed = [
        "Assembly Accession",
        "Molecule type", "Role", "Chromosome name", "Seq length",
        "GenBank seq accession", "RefSeq seq accession", "Sequence name",
        "UCSC style name",
    ]
    for col in needed:
        if col not in df.columns:
            raise ValueError(f"Column '{col}' not found in {seq_report_path}")

    accepted = {accession, gca_gcf_twin(accession)} - {None}
    df = df[df["Assembly Accession"].isin(accepted)].copy()
    if df.empty:
        raise ValueError(f"No rows in {seq_report_path} matched accession {accession} or its GCA/GCF twin")

    if not genome_mode:
        # assembled chroms + their unlocalized scaffolds only
        df = df[
            (df["Molecule type"] == "Chromosome") &
            (df["Role"].isin(["assembled-molecule", "unlocalized-scaffold"]))
        ].copy()

    if df.empty:
        raise ValueError(f"No seq_report rows retained for {accession}")

    df["Seq length"] = pd.to_numeric(df["Seq length"], errors="coerce")
    if df["Seq length"].isna().any():
        bad_rows = df[df["Seq length"].isna()][["Assembly Accession", "Chromosome name",
                                                "GenBank seq accession", "Sequence name", "Seq length"]]
        raise ValueError("Missing or non-numeric values found in 'Seq length'.\n"
                         f"{bad_rows.to_string(index=False)}")
    df["Seq length"] = df["Seq length"].astype("int64")
    df["Chr"] = "Chr" + df["Chromosome name"].fillna("NA").astype(str)

    # Try every naming scheme; a row may match at most one BED name.
    alias_cols = ["GenBank seq accession", "RefSeq seq accession"]
    if species in UCSC_NAME_SPECIES:
        alias_cols = ["UCSC style name", "Sequence name"] + alias_cols

    rows = []
    for idx, r in df.iterrows():
        aliases = []
        for col in alias_cols:
            val = r.get(col)
            if pd.notna(val) and str(val).strip():
                aliases.append(str(val).strip())
        aliases = list(dict.fromkeys(aliases))
        matches = [a for a in aliases if a in bed_seqs]

        if len(matches) > 1:
            raise ValueError(
                f"Multiple seq_report aliases matched BED names for one sequence row: "
                f"SeqID={idx}, matches={matches}"
            )

        rows.append({
            "SeqID": str(idx),
            "alias": matches[0] if matches else None,
            "Chr": r["Chr"],
            "Role": r["Role"],
            "SeqBP": int(r["Seq length"]),
        })

    return pd.DataFrame(rows)


def check_name_matching(bed_df, chr_seq_map, genome_seq_map, species, accession):
    """Fail loudly if BED sequence names don't line up with the seq_report."""
    bed_seqs = set(bed_df["seq"].unique())
    mapped = set(genome_seq_map["alias"].dropna())
    unmapped_bed = bed_seqs - mapped

    chr_rows = chr_seq_map[chr_seq_map["Role"] == "assembled-molecule"]
    n_chr_unmatched = chr_rows["alias"].isna().sum()

    if len(mapped) == 0:
        raise ValueError(
            f"{species} {accession}: no BED sequence names matched the seq_report "
            f"(example BED names: {sorted(bed_seqs)[:5]})"
        )
    if unmapped_bed:
        bp = bed_df.loc[bed_df["seq"].isin(unmapped_bed)].eval("end - start").sum()
        print(f"WARNING: {len(unmapped_bed)} BED sequence(s) ({bp:,} repeat bp) not in seq_report "
              f"and excluded: {sorted(unmapped_bed)[:10]}", file=sys.stderr)
    if n_chr_unmatched > 0:
        print(f"WARNING: {n_chr_unmatched} assembled chromosome(s) have no BED name match "
              f"(scored as 0% repeats): {chr_rows.loc[chr_rows['alias'].isna(), 'Chr'].tolist()}",
              file=sys.stderr)


def write_merge_input(df, out_path):
    """Write BED3 and sort it with bedtools sort."""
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
        subprocess.run(["bedtools", "merge", "-i", in_bed], check=True, stdout=fout)


def merged_bp_by_seq(merged_bed):
    if os.path.getsize(merged_bed) == 0:
        return {}
    df = pd.read_csv(merged_bed, sep="\t", header=None, usecols=[0, 1, 2],
                     names=["seq", "start", "end"], dtype={"seq": str})
    if df.empty:
        return {}
    df["bp"] = df["end"] - df["start"]
    return df.groupby("seq")["bp"].sum().to_dict()


def summarize_chr(seq_map_df, seq_bp_dict):
    x = seq_map_df.copy()
    x["RepeatBP"] = x["alias"].map(seq_bp_dict).fillna(0).astype("int64")
    # numerator = repeats; denominator = chr length + its unlocalized scaffolds
    by_chr = x.groupby("Chr", as_index=False).agg(RepeatBP=("RepeatBP", "sum"), ChrBP=("SeqBP", "sum"))
    by_chr["percent"] = (by_chr["RepeatBP"] / by_chr["ChrBP"].replace({0: pd.NA})) * 100.0
    by_chr["percent"] = by_chr["percent"].fillna(0.0)

    autos = by_chr[by_chr["Chr"].apply(is_autosome_chr)].copy()
    autos_bp = int(autos["ChrBP"].sum())
    autos_rep = int(autos["RepeatBP"].sum())
    autos_pct = (autos_rep / autos_bp) * 100.0 if autos_bp > 0 else 0.0

    out = {"Autosomes": round(float(autos_pct), 3)}
    for _, r in by_chr.iterrows():
        out[r["Chr"]] = round(float(r["percent"]), 3)

    return {"pct_by_chr": out, "autosomes_bp": autos_bp,
            "autosomes_repeat_bp": autos_rep, "autosomes_pct": round(float(autos_pct), 3)}


def summarize_genome(seq_map_df, seq_bp_dict):
    x = seq_map_df.copy()
    x["RepeatBP"] = x["alias"].map(seq_bp_dict).fillna(0).astype("int64")
    total_bp = int(x["SeqBP"].sum())
    total_rep = int(x["RepeatBP"].sum())
    genome_pct = round((total_rep / total_bp) * 100.0, 3) if total_bp > 0 else 0.0
    return {"genome_bp": total_bp, "genome_repeat_bp": total_rep, "genome_pct": genome_pct}


def sanitize_filename(s):
    return re.sub(r"[^A-Za-z0-9._+-]+", "_", str(s))


def merge_and_summarize(df_subset, tempdir, out_bed):
    in_bed = os.path.join(tempdir, "merge_input.bed")
    write_merge_input(df_subset, in_bed)
    merge_bed(in_bed, out_bed)
    return merged_bp_by_seq(out_bed)


def main(bed_file, seq_report_file, output_dir, haplotype="hap1", include_families=False,
         bed_format="auto"):
    species, accession = parse_species_accession(bed_file)
    os.makedirs(output_dir, exist_ok=True)
    prefix = f"{species}_{accession}_{haplotype}"

    bed_df, bed_format = load_repeat_bed(bed_file, bed_format=bed_format)
    print(f"{species} {accession}: annotation = {bed_format} ({bed_file})")
    bed_seqs = set(bed_df["seq"].unique())

    chr_seq_map = load_seq_map(seq_report_file, species=species, accession=accession,
                               bed_seqs=bed_seqs, genome_mode=False)
    genome_seq_map = load_seq_map(seq_report_file, species=species, accession=accession,
                                  bed_seqs=bed_seqs, genome_mode=True)
    check_name_matching(bed_df, chr_seq_map, genome_seq_map, species, accession)

    chr_cols = sorted(
        chr_seq_map["Chr"].dropna().unique(),
        key=lambda c: (0, int(c[3:])) if re.fullmatch(r"Chr[0-9]+", c) else (1, c)
    )

    out_rows, debug_rows = [], []

    def add_row(repeat_label, te_family_val, seq_bp_dict, merged_bed_path=None):
        chr_stats = summarize_chr(chr_seq_map, seq_bp_dict)
        genome_stats = summarize_genome(genome_seq_map, seq_bp_dict)

        row = {
            "Species": species, "Accession": accession, "Haplotype": haplotype,
            "Annotation": bed_format,
            "Repeat_type": repeat_label, "TE_Family": te_family_val,
            "GenomeWide": genome_stats["genome_pct"], "Autosomes": chr_stats["autosomes_pct"],
        }
        for cc in chr_cols:
            row[cc] = chr_stats["pct_by_chr"].get(cc, 0.0)
        out_rows.append(row)

        debug_rows.append({
            "Species": species, "Accession": accession, "Haplotype": haplotype,
            "Annotation": bed_format,
            "Repeat_type": repeat_label, "TE_Family": te_family_val,
            "MergedBED": merged_bed_path if merged_bed_path is not None else "NA",
            "GenomeWide_RepeatBP": genome_stats["genome_repeat_bp"],
            "GenomeWide_TotalBP": genome_stats["genome_bp"],
            "GenomeWide_Pct": genome_stats["genome_pct"],
            "Autosomes_RepeatBP": chr_stats["autosomes_repeat_bp"],
            "Autosomes_TotalBP": chr_stats["autosomes_bp"],
            "Autosomes_Pct": chr_stats["autosomes_pct"],
        })

    with tempfile.TemporaryDirectory(prefix=f"{prefix}_", dir=output_dir) as tempdir:
        all_bed_out = os.path.join(output_dir, f"{prefix}_allRepeats.merged.bed")
        all_seq_bp = merge_and_summarize(bed_df, tempdir, all_bed_out)
        add_row("allRepeats", "NA", all_seq_bp, merged_bed_path=all_bed_out)

        for cat in MAJOR_CATEGORIES:
            sub = bed_df[bed_df["major_type"] == cat].copy()
            out_bed = os.path.join(tempdir, f"{sanitize_filename(cat)}.majorTypeMerged.bed")
            if sub.empty:
                open(out_bed, "w").close()
                seq_bp = {}
            else:
                seq_bp = merge_and_summarize(sub, tempdir, out_bed)
            add_row(cat, "NA", seq_bp, merged_bed_path="TEMP_MAJOR_TYPE")

        if include_families:
            fams = sorted(f for f in bed_df["family"].dropna().unique()
                          if str(f).strip() != "" and str(f) != "NA")
            for fam in fams:
                sub = bed_df[bed_df["family"] == fam].copy()
                out_bed = os.path.join(tempdir, f"{sanitize_filename(fam)}.familyMerged.bed")
                if sub.empty:
                    open(out_bed, "w").close()
                    seq_bp = {}
                else:
                    seq_bp = merge_and_summarize(sub, tempdir, out_bed)
                majors = sorted(sub["major_type"].dropna().unique())
                major_label = majors[0] if len(majors) == 1 else ("MULTI" if len(majors) > 1 else "Unknown")
                add_row(major_label, fam, seq_bp, merged_bed_path="TEMP_FAMILY")

    # write to .tmp then rename, so a killed job never leaves a "complete-looking" output
    out_tsv = os.path.join(output_dir, f"{prefix}_perchr_repeats_bedtools.tsv")
    dbg_tsv = os.path.join(output_dir, f"{prefix}_repeat_calc_debug.tsv")
    pd.DataFrame(debug_rows).to_csv(dbg_tsv + ".tmp", sep="\t", index=False)
    pd.DataFrame(out_rows).to_csv(out_tsv + ".tmp", sep="\t", index=False)
    os.replace(dbg_tsv + ".tmp", dbg_tsv)
    os.replace(out_tsv + ".tmp", out_tsv)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description="Repeat percentages from bedtools merged-BEDs: allRepeats, major types, and TE families."
    )
    ap.add_argument("bed_file")
    ap.add_argument("seq_report_file")
    ap.add_argument("output_dir")
    ap.add_argument("--haplotype", default="hap1")
    ap.add_argument("--include_families", action="store_true")
    ap.add_argument("--bed_format", choices=["auto", "earlgrey", "rmsk"], default="auto",
                    help="auto (default) = detect from column count; earlgrey = *.filteredRepeats.bed; "
                         "rmsk = RepeatMasker BED. An explicit value must match the file or the run fails.")
    args = ap.parse_args()

    main(args.bed_file, args.seq_report_file, args.output_dir,
         haplotype=args.haplotype, include_families=args.include_families,
         bed_format=args.bed_format)
