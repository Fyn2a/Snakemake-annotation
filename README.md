# Snakemake-annotation

A [Snakemake](https://snakemake.readthedocs.io/) workflow that annotates copy-number
variants (CNVs) from one or more VCF files by combining two independent annotations:

- **ClassifyCNV** — 2019 ACMG clinical pathogenicity classification and dosage-sensitivity scoring.
- **ANNOVAR** — gene- and region-based interval annotation (e.g., `refGene`, `cytoBand`).

Both outputs are aligned on normalized chromosome names and 1-based start/end coordinates
into `FinalOUT/<sample>/final_results.csv`.

## Pipeline

```
input VCF (<sample>)
  |
  '-- bcftools query (TSV: CHROM, POS, INFO/END, ALT, INFO/SVTYPE) -> variants.tsv (temp)
        '-- vcf2bed.py (validates DEL/DUP & coordinates)
              |-- <sample>.cnv.bed (0-based)     -> ClassifyCNV  -> classifycnv_out/Scoresheet.txt
              '-- <sample>.cnv.avinput (1-based) -> ANNOVAR      -> annovar_results.<build>_multianno.csv

          merge.py (normalized Chr + 1-based Start/End join) -> FinalOUT/<sample>/final_results.csv
```

## Repository layout

| File | Purpose |
|------|---------|
| `Snakefile.smk` | Snakemake workflow definition (supports single or multiple samples) |
| `config.yaml` | Samples, genome build, tool paths, ANNOVAR protocols, and join mode |
| `vcf2bed.py` | Filters valid `DEL`/`DUP` CNVs and generates BED (0-based) + ANNOVAR `.avinput` (1-based) |
| `merge.py` | Aligns chromosomes & coordinates and merges ClassifyCNV + ANNOVAR outputs |
| `environment.yaml` | Conda environment (`snakemake-minimal`, `bcftools`, `bedtools`, `perl`, `pandas`) |
| `input/TEST-1_CNV1.cnv.vcf` | Small demo CNV VCF (`hg19`) |
| `tests/test_pipeline_scripts.py` | Unit tests for `vcf2bed.py` and `merge.py` |

## External tools (not bundled)

ANNOVAR and ClassifyCNV cannot be installed from conda/pip and must be placed locally:

- **ClassifyCNV**
  ```bash
  git clone https://github.com/Genotek/ClassifyCNV ClassifyCNV
  cd ClassifyCNV && bash update_clingen.sh && cd ..
  ```
- **ANNOVAR** — register and download from <https://annovar.openbioinformatics.org>,
  unpack into `annovar/`, and download the databases configured in `config.yaml`
  (default: `refGene` and `cytoBand` for `hg19`):
  ```bash
  perl annovar/annotate_variation.pl -downdb -webfrom annovar -buildver hg19 refGene humandb/
  perl annovar/annotate_variation.pl -downdb -buildver hg19 cytoBand humandb/
  ```
  *(To add other databases such as a versioned ClinVar table, download them into `humandb/` and update `annovar_protocol` and `annovar_operation` in `config.yaml`.)*

Update paths in `config.yaml` if you store tools or databases elsewhere.

## Configuration

Edit `config.yaml` to set `genome_build` (`hg19` or `hg38`), register samples under
`samples:`, and customize ANNOVAR protocols or the merge strategy (`outer`, `left`, or `inner`):

```yaml
genome_build: "hg19"
output_dir: "FinalOUT"
samples:
  TEST-1_CNV1: "input/TEST-1_CNV1.cnv.vcf"
```

## Run

```bash
conda env create -f environment.yaml
conda activate annotation

# Preview the DAG without executing jobs
snakemake -s Snakefile.smk -n

# Run the pipeline
snakemake -s Snakefile.smk --cores 6
```

Outputs are written per sample under `FinalOUT/<sample>/`:
- `FinalOUT/<sample>/final_results.csv` — merged ClassifyCNV + ANNOVAR annotations
- `FinalOUT/<sample>/classifycnv_out/Scoresheet.txt` — full ClassifyCNV ACMG rubric breakdown
- `FinalOUT/<sample>/annovar_results.<build>_multianno.csv` — ANNOVAR interval annotations
- `FinalOUT/<sample>/logs/` — per-rule execution logs

## Tests

Run the unit tests for `vcf2bed.py` and `merge.py` (no external tools required):

```bash
python3 -m unittest discover -s tests -v
```
