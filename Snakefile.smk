import os

configfile: "config.yaml"

output_dir = config["output_dir"]
genome_build = config["genome_build"]
default_threads = config.get("threads", 6)

if "samples" in config:
    SAMPLES = config["samples"]
else:
    # Backward-compatible fallback for single-sample configs using input_vcf
    sample_name = os.path.splitext(os.path.basename(config["input_vcf"]))[0]
    SAMPLES = {sample_name: config["input_vcf"]}


rule all:
    input:
        expand(f"{output_dir}/{{sample}}/final_results.csv", sample=SAMPLES.keys())


rule extract_vcf_fields:
    input:
        vcf = lambda wc: SAMPLES[wc.sample]
    output:
        tsv = temp(f"{output_dir}/{{sample}}/variants.tsv")
    log:
        f"{output_dir}/{{sample}}/logs/extract_vcf_fields.log"
    threads: 1
    shell:
        """
        bcftools query -f '%CHROM\\t%POS\\t%INFO/END\\t%ALT\\t%INFO/SVTYPE\\n' "{input.vcf}" \
            > "{output.tsv}" 2> "{log}"
        """


rule prepare_cnv_inputs:
    input:
        tsv = f"{output_dir}/{{sample}}/variants.tsv"
    output:
        bed = temp(f"{output_dir}/{{sample}}/{{sample}}.cnv.bed"),
        avinput = temp(f"{output_dir}/{{sample}}/{{sample}}.cnv.avinput")
    params:
        script = config["bed_script"]
    log:
        f"{output_dir}/{{sample}}/logs/prepare_cnv_inputs.log"
    threads: 1
    shell:
        """
        python3 "{params.script}" \
            --input "{input.tsv}" \
            --output "{output.bed}" \
            --avinput "{output.avinput}" \
            2> "{log}"
        """


rule classify_cnv:
    input:
        bed = f"{output_dir}/{{sample}}/{{sample}}.cnv.bed"
    output:
        # ClassifyCNV writes Scoresheet.txt inside the --outdir directory
        result = f"{output_dir}/{{sample}}/classifycnv_out/Scoresheet.txt"
    params:
        script = config["classifycnv_script"],
        outdir = f"{output_dir}/{{sample}}/classifycnv_out",
        build = genome_build
    log:
        f"{output_dir}/{{sample}}/logs/classify_cnv.log"
    threads: default_threads
    shell:
        """
        rm -rf "{params.outdir}"
        mkdir -p "$(dirname "{params.outdir}")"
        python3 "{params.script}" \
            --infile "{input.bed}" \
            --outdir "{params.outdir}" \
            --GenomeBuild "{params.build}" \
            --cores {threads} \
            > "{log}" 2>&1
        """


rule run_annovar:
    input:
        avinput = f"{output_dir}/{{sample}}/{{sample}}.cnv.avinput"
    output:
        # table_annovar.pl --csvout writes <outfile>.<build>_multianno.csv
        annovar = f"{output_dir}/{{sample}}/annovar_results.{genome_build}_multianno.csv"
    params:
        annovar_dir = config["annovar_dir"],
        humandb = config["annovar_humandb"],
        protocol = config["annovar_protocol"],
        operation = config["annovar_operation"],
        build = genome_build,
        outprefix = f"{output_dir}/{{sample}}/annovar_results"
    log:
        f"{output_dir}/{{sample}}/logs/run_annovar.log"
    threads: default_threads
    shell:
        """
        perl "{params.annovar_dir}/table_annovar.pl" "{input.avinput}" "{params.humandb}" \
            --buildver "{params.build}" \
            --outfile "{params.outprefix}" \
            --remove \
            --protocol "{params.protocol}" \
            --operation "{params.operation}" \
            --nastring . \
            --polish \
            --csvout \
            --thread {threads} \
            > "{log}" 2>&1
        """


rule merge_results:
    input:
        classifycnv = f"{output_dir}/{{sample}}/classifycnv_out/Scoresheet.txt",
        annovar = f"{output_dir}/{{sample}}/annovar_results.{genome_build}_multianno.csv"
    output:
        merged = f"{output_dir}/{{sample}}/final_results.csv"
    params:
        script = config["merge_script"],
        how = config.get("merge_how", "outer")
    log:
        f"{output_dir}/{{sample}}/logs/merge_results.log"
    threads: 1
    shell:
        """
        python3 "{params.script}" \
            --classifycnv "{input.classifycnv}" \
            --annovar "{input.annovar}" \
            --output "{output.merged}" \
            --how "{params.how}" \
            2> "{log}"
        """
