import argparse
import sys
from typing import Optional
import pandas as pd

VALID_CNV_TYPES = {"DEL", "DUP"}


def _clean_type(val) -> str:
    if pd.isna(val):
        return ""
    return str(val).strip().strip("<>").upper()


def extract_info(input_file: str, bed_file: str, avinput_file: Optional[str] = None):
    """Convert tab-delimited bcftools query output into BED (ClassifyCNV) and optional avinput (ANNOVAR).

    Expected tab-delimited columns (headerless):
        0: CHROM
        1: POS (1-based VCF start)
        2: END (from INFO/END)
        3: ALT (e.g. <DEL>, <DUP>)
        4: SVTYPE (optional, from INFO/SVTYPE; used as fallback if ALT is not DEL/DUP)
    """
    try:
        df = pd.read_csv(input_file, sep="\t", header=None, dtype=str)
    except pd.errors.EmptyDataError:
        df = pd.DataFrame()

    if df.empty or df.shape[1] < 4:
        open(bed_file, "w", encoding="utf-8").close()
        if avinput_file:
            open(avinput_file, "w", encoding="utf-8").close()
        print("Wrote 0 CNV records (input was empty)", file=sys.stderr)
        return

    total_rows = len(df)
    chrom = df.iloc[:, 0].astype(str).str.strip()
    pos = pd.to_numeric(df.iloc[:, 1], errors="coerce")
    end = pd.to_numeric(df.iloc[:, 2], errors="coerce")
    alt_type = df.iloc[:, 3].map(_clean_type)

    if df.shape[1] >= 5:
        sv_type = df.iloc[:, 4].map(_clean_type)
        cnv_type = alt_type.where(alt_type.isin(VALID_CNV_TYPES), sv_type)
    else:
        cnv_type = alt_type

    valid_mask = (
        chrom.ne("")
        & pos.notna()
        & end.notna()
        & (pos >= 1)
        & (end >= pos)
        & cnv_type.isin(VALID_CNV_TYPES)
    )

    valid_df = pd.DataFrame({
        "Chromosome": chrom[valid_mask],
        "Pos": pos[valid_mask].astype(int),
        "End": end[valid_mask].astype(int),
        "Type": cnv_type[valid_mask],
    })

    # VCF POS is 1-based; BED Start is 0-based half-open (Start < End guaranteed since End >= Pos).
    bed_df = pd.DataFrame({
        "Chromosome": valid_df["Chromosome"],
        "Start": valid_df["Pos"] - 1,
        "End": valid_df["End"],
        "Type": valid_df["Type"],
    })
    bed_df.to_csv(bed_file, sep="\t", header=False, index=False)

    if avinput_file:
        # ANNOVAR CNV/region format: Chr, 1-based Start, End, 0 (Ref), 0 (Alt)
        av_df = pd.DataFrame({
            "Chr": valid_df["Chromosome"],
            "Start": valid_df["Pos"],
            "End": valid_df["End"],
            "Ref": "0",
            "Alt": "0",
        })
        av_df.to_csv(avinput_file, sep="\t", header=False, index=False)

    skipped = total_rows - len(valid_df)
    print(
        f"Wrote {len(valid_df)} CNV records (skipped {skipped} invalid/non-CNV records)",
        file=sys.stderr,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Convert bcftools tab-delimited CNV records to BED and optional ANNOVAR avinput."
    )
    parser.add_argument("--input", required=True, help="Input TSV from bcftools query")
    parser.add_argument("--output", required=True, help="Output 4-column BED file for ClassifyCNV")
    parser.add_argument(
        "--avinput",
        default=None,
        help="Optional output 5-column .avinput file for ANNOVAR (1-based coordinates)",
    )
    args = parser.parse_args()
    extract_info(args.input, args.output, args.avinput)
