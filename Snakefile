import os
import re
from pathlib import Path

configfile: "config/config.yaml"

REFERENCE_FASTA = config["reference_fasta"]
REFERENCE_GFF = config["reference_gff"]
GENOME_DIR = config["input_dir"]
FASTA_EXTENSIONS = config.get("fasta_extensions", [".fasta", ".fa", ".fna", ".fasta.gz", ".fa.gz", ".fna.gz"])
MINIMAP2_INDEX = REFERENCE_FASTA + ".mmi"
REFERENCE_FAI  = REFERENCE_FASTA + ".fai"
PEGAS_SCRIPT = os.path.join(workflow.basedir, "scripts/pegas_haplotype_analysis.R")
RECOMBINATION_THRESHOLD = config.get("pegas_recombination_threshold", 1.0)
PLINK_PLOT_SCRIPT = os.path.join(workflow.basedir, "scripts/plink_ld_plots.R")
SFS_NUC_SCRIPT = os.path.join(workflow.basedir, "scripts/plot_sfs_nuc.R")
PLOT_HAPLOTYPES_SCRIPT = os.path.join(workflow.basedir, "scripts/plot_haplotypes_network.R")
HAPLOTYPES_TOP_N = config.get("haplotypes_top_n", 5)
OUTPUT_DIR = config["output_dir"]
FINAL_GENERATION_ONLY = config.get("final_generation", False)

IS_SIMULATED = config.get("simulated", False)
ALIGN_GENOMES = config.get("align_genomes", True)
PLOT_SV = config.get("plot_SVs", False)
PLOT_PEGAS = config.get("plot_pegas", False)
PLOT_TEs = config.get("plot_TEs", False)
PLOT_GENE_DISTS = config.get("plot_gene_dists", False)
PLOT_GENE_FREQ = config.get("plot_gene_freq", False)
PLOT_HAPLOTYPES = config.get("plot_haplotypes", False)
DFE_CSV = f"{GENOME_DIR}/selection_samples.csv"
HAS_DFE_CSV = IS_SIMULATED and Path(DFE_CSV).exists()

# need to update values if ALIGN_GENOMES is false
if not ALIGN_GENOMES:
    PLOT_PEGAS = False
    PLOT_HAPLOTYPES = False

# whether to generate image of haplotype network
HAPLOTYPE_PDF_PATH="NA"
if PLOT_HAPLOTYPES:
    HAPLOTYPE_PDF_PATH=f"{OUTPUT_DIR}/pegas/haplotype_network.pdf"

if IS_SIMULATED:
    PLOT_TE_SCRIPT = os.path.join(workflow.basedir, "scripts/plot_te_copy_numbers.R")
    PLOT_SV_SCRIPT = os.path.join(workflow.basedir, "scripts/plot_sv.R")
    PLOT_DFE_SCRIPT = os.path.join(workflow.basedir, "scripts/print_DFEs.R")
    PLOT_FINAL_DFE_SCRIPT = os.path.join(workflow.basedir, "scripts/print_final_DFEs.R")
    PLOT_GENE_DISTS_SCRIPT = os.path.join(workflow.basedir, "scripts/plot_gene_feature_distances.R")
    PLOT_GENE_FREQ_SCRIPT = os.path.join(workflow.basedir, "scripts/plot_gene_frequencies.R")


def extract_generation(name):
    match = re.search(r"_gen_(\d+)_genome_", name)
    return int(match.group(1)) if match else None


def filter_to_final_generation(samples):
    if not FINAL_GENERATION_ONLY or not IS_SIMULATED:
        return samples

    parsed_generations = {sample: extract_generation(sample) for sample in samples}
    generations = [generation for generation in parsed_generations.values() if generation is not None]
    if not generations:
        return samples

    last_generation = max(generations)
    return sorted(
        sample for sample, generation in parsed_generations.items()
        if generation == last_generation
    )

def resolve_sample_genome(sample):
    for extension in FASTA_EXTENSIONS:
        candidate = Path(GENOME_DIR) / f"{sample}{extension}"
        if candidate.exists():
            # ignore generated genomes in normalized_fasta directory if it exists e.g. $OUTPUT_DIR/synteny/normalized_fasta
            if "normalized_fasta" in str(candidate.parent):
                continue
            return str(candidate)
    raise ValueError(
        f"Could not find genome FASTA for sample '{sample}' in {GENOME_DIR} "
        f"with extensions: {', '.join(FASTA_EXTENSIONS)}. "
        f"Expected format: {{sample}}<extension> (e.g., {sample}.fasta)."
    )


def discover_samples():
    ref_resolved = str(Path(REFERENCE_FASTA).resolve())
    discovered = []
    for extension in FASTA_EXTENSIONS:
        pattern = str(Path(GENOME_DIR) / "{sample}") + extension
        for s in glob_wildcards(pattern).sample:
            candidate = str((Path(GENOME_DIR) / f"{s}{extension}").resolve())
            if candidate != ref_resolved:
                discovered.append(s)
    return sorted(set(discovered))


SAMPLES = filter_to_final_generation(discover_samples())

if not SAMPLES:
    raise ValueError(
        "No samples found after applying the configured input filters. Provide FASTA files in input_dir or disable final_generation filtering."
    )

rule all:
    input:
        *([f"{OUTPUT_DIR}/variants/filtered_variants.vcf.gz",
            f"{OUTPUT_DIR}/variants/filtered_variants.vcf.gz.tbi",
            f"{OUTPUT_DIR}/plink/ld_decay.ld",
            f"{OUTPUT_DIR}/plink/ld_heatmap.pdf",
            f"{OUTPUT_DIR}/plink/ld_decay_plot_mean.pdf",
            f"{OUTPUT_DIR}/plink/ld_decay_plot_per_dist.pdf",
            f"{OUTPUT_DIR}/sfs/sfs_nuc_density_minor_alleles.pdf",
            f"{OUTPUT_DIR}/sfs/sfs_nuc_density_all_alleles.pdf",
            f"{OUTPUT_DIR}/sfs/sfs_nuc_sfs.csv"
        ] if ALIGN_GENOMES else []),
        *([  # simulation-specific outputs, only when simulated: true
            f"{OUTPUT_DIR}/gene_freq/gene_frequencies_frequency_dist.pdf",
            f"{OUTPUT_DIR}/gene_freq/gene_frequencies_distribution.csv",
            f"{OUTPUT_DIR}/gene_freq/gene_frequencies_per_gene.csv"
        ] if IS_SIMULATED and PLOT_GENE_FREQ else []),
        *([f"{OUTPUT_DIR}/haplotypes/haplotypes_haplotype_summary.csv",
           f"{OUTPUT_DIR}/haplotypes/haplotypes_haplotype_freq.pdf",
           f"{OUTPUT_DIR}/haplotypes/haplotypes_haplotype_composition.pdf",
           f"{OUTPUT_DIR}/haplotypes/haplotypes_per_haplotype_composition.pdf",
           f"{OUTPUT_DIR}/haplotypes/haplotypes_sel_coeff_composition.pdf"] if PLOT_HAPLOTYPES else []),
        *([f"{OUTPUT_DIR}/pegas/haplotype_summary.tsv"] if PLOT_PEGAS else []),
        *([f"{OUTPUT_DIR}/sv/sv_plot.pdf"] if IS_SIMULATED and PLOT_SV else []),
        *([f"{OUTPUT_DIR}/gene_dists/all_genomes_gene_distance_quadrants.pdf",
           f"{OUTPUT_DIR}/gene_dists/all_genomes_gene_distances.csv",
           ] if IS_SIMULATED and PLOT_GENE_DISTS else []),
        *([ # simulation-specific outputs, only when simulated: true and plot_TEs: true
            f"{OUTPUT_DIR}/te_copy_numbers/te_copy_numbers_per_genome.csv",
            f"{OUTPUT_DIR}/te_copy_numbers/te_copy_numbers_distribution.csv",
            f"{OUTPUT_DIR}/te_copy_numbers/te_copy_numbers_mean_per_element.csv",
            f"{OUTPUT_DIR}/te_copy_numbers/te_copy_numbers_total_load.csv",
        ] if PLOT_TEs and IS_SIMULATED else []),
        *([f"{OUTPUT_DIR}/synteny/synteny_plot.pdf"] if not IS_SIMULATED and PLOT_SV else []),
        *([f"{OUTPUT_DIR}/dfe/dfe_plot.pdf", f"{OUTPUT_DIR}/dfe/final_DFE_plot_split.pdf", f"{OUTPUT_DIR}/dfe/final_DFE_plot_total.pdf",] if HAS_DFE_CSV else []),
        
if ALIGN_GENOMES:
    rule index_reference:
        input:
            REFERENCE_FASTA
        output:
            MINIMAP2_INDEX
        conda:
            "envs/alignment.yaml"
        shell:
            "minimap2 -d {output} {input}"

    rule faidx_reference:
        input:
            REFERENCE_FASTA
        output:
            REFERENCE_FAI
        conda:
            "envs/alignment.yaml"
        shell:
            "samtools faidx {input}"


    rule align_sample:
        input:
            ref_index=MINIMAP2_INDEX,
            ref=REFERENCE_FASTA,
            genome=lambda wc: resolve_sample_genome(wc.sample),
        output:
            paf=f"{OUTPUT_DIR}/alignment/{{sample}}.paf.gz",
        threads: 1
        params:
            preset=config.get("minimap2_preset", "asm5"),
        log:
            f"{OUTPUT_DIR}/logs/alignment/{{sample}}.log"
        conda:
            "envs/alignment.yaml"
        shell:
            (
                f"mkdir -p {OUTPUT_DIR}/alignment {OUTPUT_DIR}/logs/alignment && "
                "minimap2 -c --cs -x {params.preset} -t {threads} {input.ref_index} {input.genome} 2> {log} | "
                "sort -k6,6 -k8,8n | bgzip > {output.paf}"
            )


    rule call_variants_paftools:
        input:
            paf=f"{OUTPUT_DIR}/alignment/{{sample}}.paf.gz",
            ref=REFERENCE_FASTA,
            fai=REFERENCE_FAI,
        output:
            vcf=f"{OUTPUT_DIR}/variants/per_sample/{{sample}}.vcf.gz",
            tbi=f"{OUTPUT_DIR}/variants/per_sample/{{sample}}.vcf.gz.tbi",
        params:
            preset=config.get("paftools_preset", "-l 50 -L 50"),
        conda:
            "envs/alignment.yaml"
        shell:
            (
                f"mkdir -p {OUTPUT_DIR}/variants/per_sample && "
                "gzip -cd {input.paf} | paftools.js call {params.preset} -s {wildcards.sample} -f {input.ref} - | "
                "bgzip > {output.vcf} && "
                "tabix -p vcf {output.vcf}"
            )


    rule merge_vcfs:
        input:
            vcfs=expand(f"{OUTPUT_DIR}/variants/per_sample/{{sample}}.vcf.gz", sample=SAMPLES),
            tbis=expand(f"{OUTPUT_DIR}/variants/per_sample/{{sample}}.vcf.gz.tbi", sample=SAMPLES),
        output:
            vcf=f"{OUTPUT_DIR}/variants/raw_variants.vcf.gz",
            tbi=f"{OUTPUT_DIR}/variants/raw_variants.vcf.gz.tbi",
        params:
            sample_dir=f"{OUTPUT_DIR}/variants/per_sample",
        conda:
            "envs/variants.yaml"
        shell:
            (
                f"mkdir -p {OUTPUT_DIR}/variants && "
                "sample_dir={params.sample_dir:q} && "
                "vcf_list=$sample_dir/sample_vcf_list.txt && "
                "trap 'rm -f \"$vcf_list\"' EXIT && "
                "ls -1 \"$sample_dir\" | awk -v dir=\"$sample_dir/\" '/[.]vcf[.]gz$/ {{print dir $0}}' > \"$vcf_list\" && "
                "bcftools merge --force-samples -Oz -o {output.vcf:q} -l \"$vcf_list\" && "
                "tabix -p vcf {output.vcf}"
            )


    rule filter_variants:
        input:
            vcf=f"{OUTPUT_DIR}/variants/raw_variants.vcf.gz",
            tbi=f"{OUTPUT_DIR}/variants/raw_variants.vcf.gz.tbi",
        output:
            vcf=f"{OUTPUT_DIR}/variants/filtered_variants.vcf.gz",
            tbi=f"{OUTPUT_DIR}/variants/filtered_variants.vcf.gz.tbi",
        params:
            min_quality=config.get("variant_calling_min_quality", 30),
        conda:
            "envs/variants.yaml"
        shell:
            (
                f"bcftools filter -i 'QUAL>={params.min_quality}' -Oz -o {output.vcf} {input.vcf} && "
                f"tabix -p vcf {output.vcf}"
            )


    rule fill_ref_genotypes:
        input:
            vcf=f"{OUTPUT_DIR}/variants/filtered_variants.vcf.gz",
            tbi=f"{OUTPUT_DIR}/variants/filtered_variants.vcf.gz.tbi",
        output:
            vcf=f"{OUTPUT_DIR}/variants/filtered_variants_refgt.vcf.gz",
            tbi=f"{OUTPUT_DIR}/variants/filtered_variants_refgt.vcf.gz.tbi",
        conda:
            "envs/variants.yaml"
        shell:
            (
                "bcftools view -e 'COUNT(GT=\"mis\")=N_SAMPLES' {input.vcf} | "
                "bcftools +setGT -- -t . -n 0 | "
                "bgzip > {output.vcf} && "
                "tabix -p vcf {output.vcf}"
            )


    rule plink_ld_decay:
        input:
            vcf=f"{OUTPUT_DIR}/variants/filtered_variants_refgt.vcf.gz",
            tbi=f"{OUTPUT_DIR}/variants/filtered_variants_refgt.vcf.gz.tbi",
        output:
            f"{OUTPUT_DIR}/plink/ld_decay.ld"
        threads: 40
        params:
            out_prefix=f"{OUTPUT_DIR}/plink/ld_decay",
            ld_window=config.get("plink_ld_window", 99999),
            ld_window_kb=config.get("plink_ld_window_kb", 1000),
            mac=config.get("plink_minimum_allele_count", 2),
            out_dir=f"{OUTPUT_DIR}/plink",
        conda:
            "envs/plink.yaml"
        shell:
            # LD is computed per population (pop_<N>_gen_...); other sample names go to population 0.
            # Per-population results are merged into one .ld file with an extra POP column.
            """
            mkdir -p {params.out_dir}
            bcftools query -l {input.vcf} | while read s; do
                p=$(echo "$s" | sed -nE 's/^pop_([0-9]+)_gen_.*/\\1/p')
                echo "${{p:-0}} $s"
            done > {params.out_prefix}_sample_pops.txt
            rm -f {output}
            for pop in $(cut -d' ' -f1 {params.out_prefix}_sample_pops.txt | sort -un); do
                awk -v p=$pop '$1==p {{print $2, $2}}' {params.out_prefix}_sample_pops.txt > {params.out_prefix}_pop_$pop.keep
                plink --threads {threads} --vcf {input.vcf} --double-id --allow-extra-chr --memory 8000 \\
                    --keep {params.out_prefix}_pop_$pop.keep \\
                    --mac {params.mac} --r2 --ld-window {params.ld_window} --ld-window-kb {params.ld_window_kb} \\
                    --ld-window-r2 0 --out {params.out_prefix}_pop_$pop
                awk -v p=$pop -v h=$([ -s {output} ] && echo 0 || echo 1) 'NR==1 {{if (h) print $0, "POP"; next}} {{print $0, p}}' \\
                    {params.out_prefix}_pop_$pop.ld >> {output}
            done
            """


    rule plink_ld_plots:
        input:
            ld=f"{OUTPUT_DIR}/plink/ld_decay.ld",
            fai=REFERENCE_FAI,
        output:
            heatmap=f"{OUTPUT_DIR}/plink/ld_heatmap.pdf",
            decay_mean=f"{OUTPUT_DIR}/plink/ld_decay_plot_mean.pdf",
            decay_per_dist=f"{OUTPUT_DIR}/plink/ld_decay_plot_per_dist.pdf"
        params:
            script=PLINK_PLOT_SCRIPT,
            out_dir=f"{OUTPUT_DIR}/plink",
        conda:
            "envs/simulated.yaml"
        shell:
            "Rscript {params.script} {input.ld} {params.out_dir} {input.fai}"

    rule sfs_nuc_plot:
        input:
            vcf=f"{OUTPUT_DIR}/variants/filtered_variants_refgt.vcf.gz",
            tbi=f"{OUTPUT_DIR}/variants/filtered_variants_refgt.vcf.gz.tbi",
        output:
            minor_pdf=f"{OUTPUT_DIR}/sfs/sfs_nuc_density_minor_alleles.pdf",
            both_pdf=f"{OUTPUT_DIR}/sfs/sfs_nuc_density_all_alleles.pdf",
            csv=f"{OUTPUT_DIR}/sfs/sfs_nuc_sfs.csv",
        params:
            script=SFS_NUC_SCRIPT,
            out_prefix=f"{OUTPUT_DIR}/sfs/sfs_nuc",
            gff=REFERENCE_GFF,
        conda:
            "envs/sfs_nuc.yaml"
        shell:
            f"mkdir -p {OUTPUT_DIR}/sfs && "
            "Rscript {params.script} {input.vcf} {params.out_prefix}"

if PLOT_HAPLOTYPES:
    rule plot_haplotypes:
        input:
            vcf=f"{OUTPUT_DIR}/variants/filtered_variants_refgt.vcf.gz",
            tbi=f"{OUTPUT_DIR}/variants/filtered_variants_refgt.vcf.gz.tbi",
        output:
            summary=f"{OUTPUT_DIR}/haplotypes/haplotypes_haplotype_summary.csv",
            freq_pdf=f"{OUTPUT_DIR}/haplotypes/haplotypes_haplotype_freq.pdf",
            composition_pdf=f"{OUTPUT_DIR}/haplotypes/haplotypes_haplotype_composition.pdf",
            per_hap_pdf=f"{OUTPUT_DIR}/haplotypes/haplotypes_per_haplotype_composition.pdf",
            sel_pdf=f"{OUTPUT_DIR}/haplotypes/haplotypes_sel_coeff_composition.pdf",
        params:
            script=PLOT_HAPLOTYPES_SCRIPT,
            out_prefix=f"{OUTPUT_DIR}/haplotypes/haplotypes",
            top_n=HAPLOTYPES_TOP_N,
            recombination_threshold=RECOMBINATION_THRESHOLD,
            gff_dir=GENOME_DIR,
        conda:
            "envs/simulated.yaml"
        shell:
            (
                f"mkdir -p {OUTPUT_DIR}/haplotypes && "
                "Rscript {params.script} {input.vcf} {params.gff_dir} {params.out_prefix} "
                "{params.top_n} {params.recombination_threshold}"
            )

if PLOT_PEGAS:
    rule pegas_haplotype_analysis:
        input:
            vcf=f"{OUTPUT_DIR}/variants/filtered_variants_refgt.vcf.gz"
        output:
            tsv=f"{OUTPUT_DIR}/pegas/haplotype_summary.tsv",
        params:
            script=PEGAS_SCRIPT,
            recombination_threshold=RECOMBINATION_THRESHOLD,
            pdf=HAPLOTYPE_PDF_PATH
        conda:
            "envs/pegas.yaml"
        shell:
            f"mkdir -p {OUTPUT_DIR}/pegas && Rscript {{params.script}} {{input.vcf}} {{output.tsv}} {{params.pdf}} {params.recombination_threshold}"

if IS_SIMULATED:
    if PLOT_GENE_FREQ:
        rule plot_gene_freq:
            output:
                plot=f"{OUTPUT_DIR}/gene_freq/gene_frequencies_frequency_dist.pdf",
                full_csv=f"{OUTPUT_DIR}/gene_freq/gene_frequencies_distribution.csv",
                gene_csv=f"{OUTPUT_DIR}/gene_freq/gene_frequencies_per_gene.csv"
            params:
                script=PLOT_GENE_FREQ_SCRIPT,
                gff_dir=GENOME_DIR,
                output_dir=f"{OUTPUT_DIR}/gene_freq",
                final_generation_flag="--final-generation" if FINAL_GENERATION_ONLY else "",
            conda:
                "envs/simulated.yaml"
            shell:
                (
                    f"mkdir -p {params.output_dir} && "
                        "Rscript {params.script} {params.gff_dir} {params.output_dir} {params.final_generation_flag}"
                )

    if PLOT_TEs:
        rule plot_te_copy_numbers:
            output:
                per_genome=f"{OUTPUT_DIR}/te_copy_numbers/te_copy_numbers_per_genome.csv",
                distribution=f"{OUTPUT_DIR}/te_copy_numbers/te_copy_numbers_distribution.csv",
                mean_per_element=f"{OUTPUT_DIR}/te_copy_numbers/te_copy_numbers_mean_per_element.csv",
                total_load=f"{OUTPUT_DIR}/te_copy_numbers/te_copy_numbers_total_load.csv",
            params:
                script=PLOT_TE_SCRIPT,
                gff_dir=GENOME_DIR,
                out_prefix=f"{OUTPUT_DIR}/te_copy_numbers/te_copy_numbers",
                final_generation_flag="--final-generation" if FINAL_GENERATION_ONLY else "",
            conda:
                "envs/simulated.yaml"
            shell:
                (
                    f"mkdir -p {OUTPUT_DIR}/te_copy_numbers && "
                        "Rscript {params.script} {params.gff_dir} {params.out_prefix} {params.final_generation_flag}"
                )

    if PLOT_GENE_DISTS:

        rule plot_gene_dists:
            output:
                plot=f"{OUTPUT_DIR}/gene_dists/all_genomes_gene_distance_quadrants.pdf",
                csv=f"{OUTPUT_DIR}/gene_dists/all_genomes_gene_distances.csv"
            params:
                script=PLOT_GENE_DISTS_SCRIPT,
                gff_dir=GENOME_DIR,
                output_dir=f"{OUTPUT_DIR}/gene_dists",
                final_generation_flag="--final-generation" if FINAL_GENERATION_ONLY else "",
            conda:
                "envs/simulated.yaml"
            shell:
                (
                    f"mkdir -p {params.output_dir} && "
                        "Rscript {params.script} {params.gff_dir} {params.output_dir} {params.final_generation_flag}"
                )

    if PLOT_SV:
        rule plot_sv:
            output:
                f"{OUTPUT_DIR}/sv/sv_plot.pdf",
            params:
                script=PLOT_SV_SCRIPT,
                root_gff=REFERENCE_GFF,
                sim_dir=GENOME_DIR,
                max_alignments=config.get("synteny_alignments_n", 20),
                final_generation_flag="--final-generation" if FINAL_GENERATION_ONLY else "",
            conda:
                "envs/simulated.yaml"
            shell:
                (
                    f"mkdir -p {OUTPUT_DIR}/sv && "
                    "Rscript {params.script} {params.root_gff} {params.sim_dir} --out {output} --link-types exon,TE-COPY,TE-CUT --types exon,TE-COPY,TE-CUT --gap 500 --max-alignments {params.max_alignments} {params.final_generation_flag}"
                )
else:
    if PLOT_SV:
        rule run_progressive_minimap2:
            input:
                reference=REFERENCE_FASTA,
            output:
                plot=f"{OUTPUT_DIR}/synteny/synteny_plot.pdf",      
            params:
                minimap2_params=config.get("progressive_minimap2_params", "-ax asm5"),
                max_alignments=config.get("synteny_alignments_n", 20),
                output_dir=f"{OUTPUT_DIR}/synteny",
                FASTA_EXTENSIONS=FASTA_EXTENSIONS,
                fasta_dir=GENOME_DIR,
                final_generation_only=FINAL_GENERATION_ONLY,
            threads: 40
            log:
                f"{OUTPUT_DIR}/logs/synteny.log"
            conda:
                "envs/synteny.yaml"
            script:
                "scripts/run_plotsr.py"

if HAS_DFE_CSV:

    rule plot_dfe:
        output:
            pdf1=f"{OUTPUT_DIR}/dfe/dfe_plot.pdf",
            pdf2=f"{OUTPUT_DIR}/dfe/final_DFE_plot_split.pdf",
            pdf3=f"{OUTPUT_DIR}/dfe/final_DFE_plot_total.pdf"
        params:
            script1=PLOT_DFE_SCRIPT,
            script2=PLOT_FINAL_DFE_SCRIPT,
            dfe_csv=DFE_CSV,
            input_dir=GENOME_DIR,
            out_prefix1=f"{OUTPUT_DIR}/dfe/dfe_plot",
            out_prefix2=f"{OUTPUT_DIR}/dfe/final_DFE_plot",
        conda:
            "envs/simulated.yaml"
        shell:
            (
                f"mkdir -p {OUTPUT_DIR}/dfe && "
                "Rscript {params.script1} {params.dfe_csv} {params.out_prefix1} && "
                "Rscript {params.script2} {params.input_dir} {params.out_prefix2}"
            )