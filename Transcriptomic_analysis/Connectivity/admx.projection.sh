#!/bin/bash
#################################################################################################################
#SBATCH --job-name=admixture_projection
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --nodes=1
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --error=admixture_projection.%j.errors
#SBATCH --output=admixture_projection.%j.output
#SBATCH --mail-type=NONE
#################################################################################################################
set -euo pipefail

########### Job information #############
echo "================================"
echo "Start at $(date)"
echo "Job id is ${SLURM_JOB_ID:-local}"
echo "================================"

######## Load required modules ##########
source /lustre1/home/mass/eskalon/miniconda/bin/activate bcftools

######## Input files ##########
# Submit from the directory containing VCF_noclones.bed/.bim/.fam.
cd "${SLURM_SUBMIT_DIR:-$PWD}"
SOURCE=VCF_noclones

# Location of the original ADMIXTURE results (change if needed).
REF_DIR=${1:-../}
REF="$REF_DIR/VCF_pruned_30"

# Location of the ADMIXTURE executable (change if stored elsewhere).
ADMIXTURE=${2:-$REF_DIR/admixture_linux-1.3.0/admixture}

K=5
THREADS=${SLURM_CPUS_PER_TASK:-8}
OUT=admixture_projection_K5_best
PROJ=VCF_projection

# Use the selected K=5 solution, not the overwritten seed-loop output.
PFILE=${REF}.K5.best.P
QFILE=${REF}.K5.best.Q

for f in "$SOURCE".{bed,bim,fam} "$REF".{bim,fam,bim.original} "$PFILE" "$QFILE" "$ADMIXTURE"; do
    if [[ ! -s "$f" ]]; then
        echo "ERROR: Missing or empty file: $f" >&2
        exit 1
    fi
done
command -v plink2 >/dev/null || { echo "ERROR: plink2 not in PATH; activate your PLINK environment." >&2; exit 1; }
[[ -x "$ADMIXTURE" ]] || { echo "ERROR: ADMIXTURE is not executable: $ADMIXTURE" >&2; exit 1; }
ADMIXTURE=$(realpath "$ADMIXTURE")

# Use a new directory; do not overwrite an earlier projection.
mkdir "$OUT"

######## Extract exactly the original ADMIXTURE SNPs ##########
awk '{print $2}' "$REF.bim" > "$OUT/admixture_snps.txt"

# Extraction by ID requires unique, nonmissing variant IDs.
if ! awk '$1 == "." || seen[$1]++ {bad=1} END {exit bad}' "$OUT/admixture_snps.txt"; then
    echo "ERROR: Reference SNP IDs are missing or duplicated. Use unique coordinate-based IDs first." >&2
    exit 1
fi

# Match the original A2/REF allele using PLINK, not by editing allele labels.
# Retain all samples in VCF_noclones, including the high-missingness samples.
plink2 --bfile "$SOURCE" \
    --allow-extra-chr \
    --extract "$OUT/admixture_snps.txt" \
    --ref-allele force "$REF.bim.original" 6 2 \
    --make-bed \
    --threads "$THREADS" \
    --out "$OUT/$PROJ"

######## Check SNP order and alleles before renaming scaffolds ##########
# Normalize whitespace, then compare scaffold, SNP ID, genetic position,
# physical position and both alleles, in their original order.
awk 'BEGIN{OFS="\t"} {$1=$1; print}' "$REF.bim.original" > "$OUT/reference.original.check"
awk 'BEGIN{OFS="\t"} {$1=$1; print}' "$OUT/$PROJ.bim" > "$OUT/projection.original.check"
diff -u "$OUT/reference.original.check" "$OUT/projection.original.check" > "$OUT/bim_original.diff" || {
    echo "ERROR: SNP panel, order, scaffold or allele mismatch. See $OUT/bim_original.diff" >&2
    exit 1
}

######## Missingness on the final ADMIXTURE SNP panel ##########
plink2 --bfile "$OUT/$PROJ" \
    --allow-extra-chr \
    --missing sample-only \
    --threads "$THREADS" \
    --out "$OUT/missing.projection"

######## Reuse the original scaffold numbering ##########
# Check that the original and renamed reference BIM files differ only
# in scaffold names, then recover the original mapping.
paste "$REF.bim.original" "$REF.bim" | awk 'BEGIN{OFS="\t"}
    NF!=12 {bad=1; next}
    {for(i=2;i<=6;i++) if($i!=$(i+6)) bad=1}
    ($1 in chr) && chr[$1]!=$7 {bad=1}
    ($7 in rev) && rev[$7]!=$1 {bad=1}
    !($1 in chr) {chr[$1]=$7; rev[$7]=$1; print $1,$7}
    END{exit bad}' > "$OUT/scaffold_mapping.tsv"

cp "$OUT/$PROJ.bim" "$OUT/$PROJ.bim.original"
awk 'BEGIN{OFS="\t"} NR==FNR {chr[$1]=$2; next}
    !($1 in chr) {exit 1}
    {$1=chr[$1]; print}' "$OUT/scaffold_mapping.tsv" "$OUT/$PROJ.bim.original" > "$OUT/$PROJ.bim"

# Final check: ADMIXTURE must see exactly the same SNPs in the same order.
awk 'BEGIN{OFS="\t"} {$1=$1; print}' "$REF.bim" > "$OUT/reference.check"
awk 'BEGIN{OFS="\t"} {$1=$1; print}' "$OUT/$PROJ.bim" > "$OUT/projection.check"
diff -u "$OUT/reference.check" "$OUT/projection.check" > "$OUT/bim_final.diff" || {
    echo "ERROR: Renamed BIM files differ. See $OUT/bim_final.diff" >&2
    exit 1
}
echo "SNP panel, order and allele coding match the original ADMIXTURE input."

######## Check P/Q dimensions ##########
NSNP=$(awk 'END{print NR}' "$REF.bim")
NREF=$(awk 'END{print NR}' "$REF.fam")
# Check the dimensions without changing ADMIXTURE's native P-file format.
# The P file must contain exactly K x NSNP frequencies in a rectangular matrix.
awk -v k="$K" -v m="$NSNP" '
    NR==1 {cols=NF} NF!=cols {bad=1}
    END {printf "Reference P dimensions: %d x %d\n", NR, cols;
         exit (bad || !((NR==k && cols==m) || (NR==m && cols==k)))}' "$PFILE"
awk -v k="$K" -v n="$NREF" 'NF!=k {bad=1} END{exit (bad || NR!=n)}' "$QFILE"

# Save a snapshot of the reference solution and sample order.
cp "$QFILE" "$OUT/reference.Q"
cp "$REF.fam" "$OUT/reference.fam"
cp "$PFILE" "$OUT/$PROJ.$K.P.in"

# Verify that every original reference sample is present, with unique IDs.
awk 'NR==FNR {key=$1 SUBSEP $2; if(seen[key]++) bad=1; next}
    {key=$1 SUBSEP $2; if(ref[key]++ || !(key in seen)) bad=1}
    END {exit bad}' "$OUT/$PROJ.fam" "$REF.fam" || {
    echo "ERROR: Duplicate sample IDs or missing reference individuals." >&2
    exit 1
}

######## Run projection with fixed allele frequencies ##########
cd "$OUT"
"$ADMIXTURE" -P -j"$THREADS" -s 45 "$PROJ.bed" "$K" \
    2>&1 | tee admixture_projection.log

######## Extract ancestry proportions and compare reference samples ##########
# Join the original and projected Q matrices by FID and IID, not row number.
# Output cluster numbers follow the original Q columns.
NPROJ=$(awk 'END{print NR}' "$PROJ.fam")
awk -v k="$K" -v n="$NPROJ" 'NF!=k {bad=1} END{exit (bad || NR!=n)}' "$PROJ.$K.Q"
paste reference.fam reference.Q > reference_fam_Q.tsv
paste "$PROJ.fam" "$PROJ.$K.Q" > projection_fam_Q.tsv

awk -v k="$K" 'BEGIN{OFS="\t"; printf "id\tsource"; for(i=1;i<=k;i++) printf "\tCluster%d",i; print "\tdominant_cluster\tmax_ancestry\tancestry_margin\toriginal_cluster\tmax_Q_difference"}
    NR==FNR {key=$1 SUBSEP $2; ref[key]=1; for(i=1;i<=k;i++) q[key,i]=$(6+i); next}
    {key=$1 SUBSEP $2; id=$2; sub(/^\.\//,"",id); best=-1; second=-1; idx=0; orig=-1; oi=0; delta=0;
     printf "%s\t%s",id,(key in ref ? "Reference" : "Projected");
     for(i=1;i<=k;i++) {x=$(6+i); printf "\t%s",x;
       if(x>best){second=best;best=x;idx=i} else if(x>second){second=x}
       if(key in ref){v=q[key,i]; if(v>orig){orig=v;oi=i}; d=x-v; if(d<0)d=-d; if(d>delta)delta=d}}
     printf "\tCluster%d\t%.6f\t%.6f",idx,best,best-second;
     if(key in ref) printf "\tCluster%d\t%.6f\n",oi,delta; else print "\tNA\tNA";
    }' reference_fam_Q.tsv projection_fam_Q.tsv > projection_clusters.tsv

# Newly projected samples only.
awk 'NR==1 || $2=="Projected"' projection_clusters.tsv > new_projected_clusters.tsv

# Agreement for individuals with original ancestry estimates.
awk -v expected="$NREF" 'NR>1 && $2=="Reference" {n++; if($8==$11) same++; if($12>max) max=$12}
    END{printf "Reference samples: %d/%d\nMatching dominant clusters: %d/%d\nMaximum absolute Q difference: %.6f\n",n,expected,same,n,max; if(n!=expected) exit 1}' projection_clusters.tsv | tee reference_agreement.txt

echo "Review reference_agreement.txt and new_projected_clusters.tsv before updating metadata."

echo "Finished at $(date)"
