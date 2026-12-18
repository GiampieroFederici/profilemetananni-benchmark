#!/usr/bin/env bash
# A: preparazione identica al commit, MetaPhlAn monolitico e Kraken/Bracken nativi.
set -euo pipefail
sample=$1
case "$sample" in
    SRR4875279|SRR4875292) animale=sus_scrofa ;;
    ERR4757815|ERR4757841) animale=bos_taurus ;;
    ERR2984773) animale='' ;;
    *) exit 2 ;;
esac
source "$PMN_HOME/installazione.env"
work=$PWD/pmn_work
raw=$PWD/reads
trim=$work/trim
nh=$work/nonhost
meta=$work/metaphlan
kr=$work/kraken
db=$PMN_KRAKEN_COMPLETO
export TMPDIR=$PWD/tmp
mkdir -p "$trim" "$nh" "$meta" "$kr" "$TMPDIR"
stadio() { printf 'PMN_STADIO\t%s\n' "$1"; }
set -x
stadio pulizia
PATH="$PMN_ENVS/pmn_trim/bin:$PATH" bash "$PMN_ROOT/steps/20_trim.sh" \
    --sample "$sample" --in1 "$raw/${sample}_1.fastq.gz" --in2 "$raw/${sample}_2.fastq.gz" --out "$trim" --threads 4
host=()
if [[ -n $animale ]]; then
    host+=(--index "$PMN_OSPITE/$animale/$animale" --prefilter very-fast)
fi
host+=(--index "$PMN_OSPITE/homo_sapiens/homo_sapiens")
stadio ospite
PATH="$PMN_ENVS/pmn_hostfilter/bin:$PATH" bash "$PMN_ROOT/steps/21_hostfilter.sh" \
    --sample "$sample" --in1 "$trim/${sample}_trim_1.fastq.gz" --in2 "$trim/${sample}_trim_2.fastq.gz" \
    "${host[@]}" --threads 4 --preset very-sensitive-local --out "$nh" --log-dir "$work/hostfilter_logs"
# Stessa pulizia di B. Queste due copie sono derivate nel tentativo corrente.
rm -- "$trim/${sample}_trim_1.fastq.gz" "$trim/${sample}_trim_2.fastq.gz"
stadio controllo_qualita
PATH="$PMN_ENVS/pmn_qc/bin:$PATH" bash "$PMN_ROOT/steps/22_multiqc.sh" --in "$work" --out "$work/qc" --title "$sample"
r1="$nh/${sample}_nonhost_1.fastq.gz"
r2="$nh/${sample}_nonhost_2.fastq.gz"
stadio metaphlan
PATH="$PMN_ENVS/pmn_metaphlan/bin:$PATH" "$PMN_ENVS/pmn_metaphlan/bin/metaphlan" \
    "$r1,$r2" --input_type fastq --nproc 4 --mapout "$meta/$sample.bowtie2.bz2" \
    --db_dir "$PMN_STANDARD" --index mpa_vJan25_CHOCOPhlAnSGB_202503 --offline \
    --sample_id "$sample" -o "$meta/${sample}_profile.txt"
stadio kraken
PATH="$PMN_ENVS/pmn_kraken/bin:$PATH" "$PMN_ENVS/pmn_kraken/bin/kraken2" \
    --db "$db" --memory-mapping --threads 16 --confidence 0.5 --report "$kr/$sample.k2report" \
    --output - --gzip-compressed --paired "$r1" "$r2"
if awk -F'\t' '$4=="S" && $2>=10 {f=1;exit} END {exit !f}' "$kr/$sample.k2report"; then
    PATH="$PMN_ENVS/pmn_kraken/bin:$PATH" "$PMN_ENVS/pmn_kraken/bin/bracken" \
        -d "$db" -i "$kr/$sample.k2report" -o "$kr/$sample.bracken" -r 150 -l S -t 10
else
    printf 'name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n' > "$kr/$sample.bracken"
fi
stadio fine_profili
