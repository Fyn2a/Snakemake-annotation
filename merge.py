import argparse
import sys
import pandas as pd


def _normalize_chrom(series: pd.Series) -> pd.Series:
    return (
        series.astype(str)
        .str.strip()
        .str.replace(r"^chr", "", case=False, regex=True)
    )


def _read_table(path: str, sep: str) -> pd.DataFrame:
    try:
        return pd.read_csv(path, sep=sep)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def merge_results(
    classifycnv_file: str,
    annovar_file: str,
    output_file: str,
    how: str = "outer",
    classifycnv_zero_based: bool = True,
):
    # ClassifyCNV writes a tab-separated Scoresheet.txt
    classifycnv_df = _read_table(classifycnv_file, sep="\t")
    # ANNOVAR --csvout produces a comma-separated *.multianno.csv
    annovar_df = _read_table(annovar_file, sep=",")

    if classifycnv_df.empty and annovar_df.empty:
        pd.DataFrame().to_csv(output_file, index=False)
        print("Both ClassifyCNV and ANNOVAR inputs are empty; wrote empty output.", file=sys.stderr)
        return

    if classifycnv_df.empty:
        if how == "outer":
            annovar_df.to_csv(output_file, index=False)
        else:
            pd.DataFrame(columns=annovar_df.columns).to_csv(output_file, index=False)
        print(f"ClassifyCNV input is empty (ANNOVAR rows: {len(annovar_df)}).", file=sys.stderr)
        return

    if annovar_df.empty:
        if how in ("outer", "left"):
            classifycnv_df.to_csv(output_file, index=False)
        else:
            pd.DataFrame(columns=classifycnv_df.columns).to_csv(output_file, index=False)
        print(f"ANNOVAR input is empty (ClassifyCNV rows: {len(classifycnv_df)}).", file=sys.stderr)
        return

    required_cnv = {"Chromosome", "Start", "End"}
    required_annovar = {"Chr", "Start", "End"}
    missing_cnv = required_cnv - set(classifycnv_df.columns)
    missing_annovar = required_annovar - set(annovar_df.columns)
    if missing_cnv:
        raise ValueError(f"ClassifyCNV table missing required columns: {sorted(missing_cnv)}")
    if missing_annovar:
        raise ValueError(f"ANNOVAR table missing required columns: {sorted(missing_annovar)}")

    start_offset = 1 if classifycnv_zero_based else 0

    left = classifycnv_df.copy()
    left["_chrom"] = _normalize_chrom(left["Chromosome"])
    left["_start_1based"] = pd.to_numeric(left["Start"], errors="coerce").astype("Int64") + start_offset
    left["_end"] = pd.to_numeric(left["End"], errors="coerce").astype("Int64")

    right = annovar_df.copy()
    right["_chrom"] = _normalize_chrom(right["Chr"])
    right["_start_1based"] = pd.to_numeric(right["Start"], errors="coerce").astype("Int64")
    right["_end"] = pd.to_numeric(right["End"], errors="coerce").astype("Int64")

    merged_df = pd.merge(
        left,
        right,
        on=["_chrom", "_start_1based", "_end"],
        how=how,
        suffixes=("_classifycnv", "_annovar"),
        indicator="_merge_status",
    )

    counts = merged_df["_merge_status"].value_counts()
    matched = int(counts.get("both", 0))
    left_only = int(counts.get("left_only", 0))
    right_only = int(counts.get("right_only", 0))
    print(
        f"Merged {len(left)} ClassifyCNV rows with {len(right)} ANNOVAR rows "
        f"(how={how}) -> {len(merged_df)} rows "
        f"(matched={matched}, classifycnv_only={left_only}, annovar_only={right_only})",
        file=sys.stderr,
    )

    merged_df = merged_df.drop(columns=["_chrom", "_start_1based", "_end", "_merge_status"])
    merged_df.to_csv(output_file, index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge ClassifyCNV and ANNOVAR results")
    parser.add_argument("--classifycnv", required=True, help="Path to ClassifyCNV Scoresheet.txt")
    parser.add_argument("--annovar", required=True, help="Path to ANNOVAR multianno.csv")
    parser.add_argument("--output", required=True, help="Path to merged output CSV")
    parser.add_argument(
        "--how",
        choices=["outer", "left", "inner"],
        default="outer",
        help="Join type for merging ClassifyCNV and ANNOVAR outputs (default: outer)",
    )
    parser.add_argument(
        "--no-start-offset",
        action="store_true",
        help="Do not add +1 to ClassifyCNV Start coordinates (use if BED input was already 1-based)",
    )
    args = parser.parse_args()
    merge_results(
        args.classifycnv,
        args.annovar,
        args.output,
        how=args.how,
        classifycnv_zero_based=not args.no_start_offset,
    )
