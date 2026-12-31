import os
import tempfile
import unittest
import pandas as pd

import merge
import vcf2bed


class TestVcf2Bed(unittest.TestCase):
    def test_converts_valid_cnvs_and_filters_invalid_rows(self):
        tsv_content = "\n".join([
            "1\t1000000\t1050000\t<DEL>\tDEL",
            "7\t2000000\t2100000\t<DUP>\tDUP",
            "17\t41200000\t41280000\t<CNV>\tDEL",   # fallback to SVTYPE
            "2\t500000\t510000\t<INV>\tINV",         # unsupported SV type -> skip
            "3\t600000\t.\t<DEL>\tDEL",              # missing END -> skip
            "4\t700000\t699000\t<DEL>\tDEL",         # END < POS -> skip
        ]) + "\n"

        with tempfile.TemporaryDirectory() as tmpdir:
            tsv_path = os.path.join(tmpdir, "variants.tsv")
            bed_path = os.path.join(tmpdir, "out.bed")
            av_path = os.path.join(tmpdir, "out.avinput")

            with open(tsv_path, "w", encoding="utf-8") as fh:
                fh.write(tsv_content)

            vcf2bed.extract_info(tsv_path, bed_path, av_path)

            bed_df = pd.read_csv(bed_path, sep="\t", header=None)
            self.assertEqual(len(bed_df), 3)
            self.assertEqual(
                bed_df.values.tolist(),
                [
                    [1, 999999, 1050000, "DEL"],
                    [7, 1999999, 2100000, "DUP"],
                    [17, 41199999, 41280000, "DEL"],
                ],
            )

            av_df = pd.read_csv(av_path, sep="\t", header=None)
            self.assertEqual(len(av_df), 3)
            self.assertEqual(
                av_df.values.tolist(),
                [
                    [1, 1000000, 1050000, 0, 0],
                    [7, 2000000, 2100000, 0, 0],
                    [17, 41200000, 41280000, 0, 0],
                ],
            )

    def test_handles_empty_input(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tsv_path = os.path.join(tmpdir, "empty.tsv")
            bed_path = os.path.join(tmpdir, "out.bed")
            av_path = os.path.join(tmpdir, "out.avinput")
            open(tsv_path, "w", encoding="utf-8").close()

            vcf2bed.extract_info(tsv_path, bed_path, av_path)

            self.assertEqual(os.path.getsize(bed_path), 0)
            self.assertEqual(os.path.getsize(av_path), 0)


class TestMergeResults(unittest.TestCase):
    def test_aligns_zero_based_classifycnv_with_one_based_annovar_and_chrom(self):
        scoresheet = "\n".join([
            "VariantID\tChromosome\tStart\tEnd\tType\tClassification\tTotal score",
            "chr1_999999_1050000_DEL\tchr1\t999999\t1050000\tDEL\tUncertain significance\t0.00",
            "chr7_1999999_2100000_DUP\tchr7\t1999999\t2100000\tDUP\tLikely benign\t-0.90",
            "chr17_41199999_41280000_DEL\tchr17\t41199999\t41280000\tDEL\tPathogenic\t1.00",
        ]) + "\n"

        # Include an extra row with same Start/End on a different chrom to verify no cross-join
        multianno = "\n".join([
            "Chr,Start,End,Ref,Alt,Func.refGene,Gene.refGene,cytoBand",
            "1,1000000,1050000,0,0,exonic,AGRN,1p36.33",
            "2,1000000,1050000,0,0,intergenic,NONE,2p25.3",
            "7,2000000,2100000,0,0,exonic,MAD1L1,7p22.3",
            "17,41200000,41280000,0,0,exonic,BRCA1,17q21.31",
        ]) + "\n"

        with tempfile.TemporaryDirectory() as tmpdir:
            cnv_path = os.path.join(tmpdir, "Scoresheet.txt")
            anno_path = os.path.join(tmpdir, "annovar_results.hg19_multianno.csv")
            out_outer = os.path.join(tmpdir, "outer.csv")
            out_inner = os.path.join(tmpdir, "inner.csv")

            with open(cnv_path, "w", encoding="utf-8") as fh:
                fh.write(scoresheet)
            with open(anno_path, "w", encoding="utf-8") as fh:
                fh.write(multianno)

            merge.merge_results(cnv_path, anno_path, out_inner, how="inner")
            inner_df = pd.read_csv(out_inner)
            self.assertEqual(len(inner_df), 3)
            self.assertEqual(set(inner_df["Gene.refGene"]), {"AGRN", "MAD1L1", "BRCA1"})
            self.assertEqual(
                inner_df.loc[inner_df["Gene.refGene"] == "BRCA1", "Classification"].iloc[0],
                "Pathogenic",
            )

            merge.merge_results(cnv_path, anno_path, out_outer, how="outer")
            outer_df = pd.read_csv(out_outer)
            self.assertEqual(len(outer_df), 4)
            # The chr2 ANNOVAR-only row must be kept without matching chr1
            chr2_row = outer_df[outer_df["Chr"] == 2]
            self.assertEqual(len(chr2_row), 1)
            self.assertTrue(pd.isna(chr2_row["VariantID"].iloc[0]))


if __name__ == "__main__":
    unittest.main()
