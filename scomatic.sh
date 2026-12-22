#!/bin/bash
#SBATCH --job-name=hapmap_scomatic
#SBATCH --account=ruic20_lab
#SBATCH --partition=free
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --time=3-00:00:00
#SBATCH -o /dfs3b/ruic20_lab/rluo5/scomatic/out_slurm/%x.%j.out
#SBATCH -e /dfs3b/ruic20_lab/rluo5/scomatic/out_slurm/%x.%j.err

# SComatic steps 1 -> 4.1 for the HapMap mixture sample.
# Usage:
#   sbatch hapmap_scomatic.sh rna
#   sbatch hapmap_scomatic.sh atac

set -eo pipefail

source /dfs3b/ruic20_lab/rluo5/miniconda3/25.11.1/etc/profile.d/conda.sh

conda activate SComatic

path="/pub/rluo5/SComatic"
ref="${path}/refdata-gex-GRCh38-2020-A/fasta/genome.fa"
data="/dfs3b/ruic20_lab/rluo5/SMaHT_data"
outdir="/dfs3b/ruic20_lab/rluo5/scomatic/results_hapmap"

chr=all
nprocs=${SLURM_CPUS_PER_TASK:-4}
dt_type=${1:-rna}

if [ "${dt_type}" = "rna" ]; then
    sample="HapMap"
    bam="${data}/HAPMAP6-gex/possorted_genome_bam.bam"
    cellID="/pub/rluo5/smaht/CB_CT.csv"
    split_filter="--max_nM 5 --max_NH 1 --min_MQ 255"
    min_mq=255
elif [ "${dt_type}" = "atac" ]; then
    sample="HapMap-atac"
    bam="${data}/HAPMAP6-atac/possorted_bam.bam"
    cellID="/pub/rluo5/smaht/CB_CT_atac.csv"
    split_filter="--min_MQ 30"
    min_mq=30
else
    echo "ERROR: data type must be rna or atac, got '${dt_type}'" >&2
    exit 1
fi

step1="${outdir}/${sample}/Step1_BamCellTypes"
step2="${outdir}/${sample}/Step2_BaseCellCounts"
step3="${outdir}/${sample}/Step3_BaseCellCountsMerged"
step4="${outdir}/${sample}/Step4_VariantCalling"
mkdir -p ${step1} ${step2} ${step3} ${step4}

#Step 1: split BAM by cell line

echo "[$(date)] step 1: SplitBam (${sample})"
python ${path}/scripts/SplitBam/SplitBamCellTypes.py \
    --bam ${bam} \
    --meta ${cellID} \
    --id ${sample} \
    --n_trim 5 \
    ${split_filter} \
    --outdir ${step1}

#Step 2: base counts per cell line

for ct_bam in ${step1}/*.bam; do
    cell_type=$(basename ${ct_bam} .bam)
    cell_type=${cell_type##*.}
    temp="${step2}/temp_${cell_type}"
    mkdir -p ${temp}

    echo "[$(date)] step 2: BaseCellCounter (${cell_type})"
    python ${path}/scripts/BaseCellCounter/BaseCellCounter.py \
        --bam ${ct_bam} \
        --ref ${ref} \
        --chrom ${chr} \
        --out_folder ${step2} \
        --min_bq 30 \
        --min_mq ${min_mq} \
        --min_dp 1 \
        --min_cc 1 \
        --tmp_dir ${temp} \
        --nprocs ${nprocs}

    rm -rf ${temp}
done

#Step 3: merge base counts

echo "[$(date)] step 3: MergeBaseCellCounts"
python ${path}/scripts/MergeCounts/MergeBaseCellCounts.py \
    --tsv_folder ${step2} \
    --outfile ${step3}/${sample}.BaseCellCounts.AllCellTypes.tsv

#Step 4.1: variant calling

echo "[$(date)] step 4.1: BaseCellCalling"
python ${path}/scripts/BaseCellCalling/BaseCellCalling.step1.py \
    --infile ${step3}/${sample}.BaseCellCounts.AllCellTypes.tsv \
    --outfile ${step4}/${sample} \
    --ref ${ref} \
    --min_cov 1 \
    --min_cells 1 \
    --min_ac_cells 1 \
    --min_ac_reads 1 \
    --min_cell_types 1

echo "[$(date)] done: ${step4}/${sample}.calling.step1.tsv"

conda deactivate
