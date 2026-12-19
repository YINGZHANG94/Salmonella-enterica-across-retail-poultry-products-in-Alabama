#!/usr/bin/env bash
set -Eeuo pipefail

# ---------------- Configuration ----------------

RUN_DIR=/2026_ARS_poultry_retail/genome_assembly

DATA_DIR="${DATA_DIR:-/backup/2026_poultry_Salmonella}"
SAMPLE_LIST="${SAMPLE_LIST:/2026_ARS_poultry_retail/sample_list_assembly.txt}"
OUT_DIR="${OUT_DIR:-$RUN_DIR/autocycler_results}"

THREADS="${THREADS:-16}"
GENOME_SIZE="${GENOME_SIZE:-5m}"
SUBSAMPLES="${SUBSAMPLES:-4}"
MIN_BASES="${MIN_BASES:-150000000}"

BUSCO_LINEAGE="${BUSCO_LINEAGE:-enterobacterales_odb10}"
MEDAKA_MODEL="${MEDAKA_MODEL:-auto}"
CHECKM2_DB_DIR=/data/soft/checkM2_data

RUN_ID="$(date +%Y%m%d_%H%M%S)_$$"

# New marker namespace ignores unreliable markers from older scripts.
MARKER_VERSION=v2

# ---------------- Initialize Mamba ----------------

command -v mamba >/dev/null || {
    echo "ERROR: mamba is not available in PATH." >&2
    exit 1
}

mamba_hook="$(mamba shell hook --shell bash)"
eval "$mamba_hook"
unset mamba_hook

activate_env() {
    local env_name="$1"

    echo "Activating environment: $env_name"
    mamba activate "$env_name"
    echo "Active environment: $CONDA_PREFIX"
}

activate_env autocycler

mkdir -p "$OUT_DIR"
cd "$RUN_DIR"

[[ -s "$SAMPLE_LIST" ]] || {
    echo "ERROR: Missing or empty sample list: $SAMPLE_LIST" >&2
    exit 1
}

for value in THREADS SUBSAMPLES MIN_BASES; do
    [[ "${!value}" =~ ^[1-9][0-9]*$ ]] || {
        echo "ERROR: $value must be a positive integer." >&2
        exit 1
    }
done

# ---------------- Locate CheckM2 database ----------------

if [[ -z "${CHECKM2_DB:-}" ]]; then
    [[ -d "$CHECKM2_DB_DIR" ]] || {
        echo "ERROR: Missing database directory: $CHECKM2_DB_DIR" >&2
        exit 1
    }

    mapfile -t checkm2_databases < <(
        find "$CHECKM2_DB_DIR" -type f -name '*.dmnd'
    )

    if (( ${#checkm2_databases[@]} != 1 )); then
        echo "ERROR: Expected exactly one .dmnd file in $CHECKM2_DB_DIR." >&2
        if (( ${#checkm2_databases[@]} > 0 )); then
            printf 'Found: %s\n' "${checkm2_databases[@]}" >&2
        fi
        echo "Set CHECKM2_DB to the exact database file if necessary." >&2
        exit 1
    fi

    CHECKM2_DB="${checkm2_databases[0]}"
    unset checkm2_databases
fi

[[ -s "$CHECKM2_DB" ]] || {
    echo "ERROR: Missing or empty CheckM2 database: $CHECKM2_DB" >&2
    exit 1
}

export CHECKM2_DB
echo "CheckM2 database: $CHECKM2_DB"

# ---------------- Environment preflight ----------------

for cmd in autocycler seqkit flye raven miniasm minimap2; do
    command -v "$cmd" >/dev/null || {
        echo "ERROR: Missing executable in autocycler environment: $cmd" >&2
        exit 1
    }
done

for env_name in medaka quast busco checkm2; do
    activate_env "$env_name"

    case "$env_name" in
        medaka)  executable=medaka_consensus ;;
        quast)   executable=quast.py ;;
        busco)   executable=busco ;;
        checkm2) executable=checkm2 ;;
    esac

    command -v "$executable" >/dev/null || {
        echo "ERROR: Missing executable in $env_name: $executable" >&2
        exit 1
    }

    case "$env_name" in
        medaka)  medaka --version ;;
        quast)   quast.py --version ;;
        busco)   busco --version ;;
        checkm2) checkm2 --version ;;
    esac
done

activate_env autocycler

# Preserve logs from previous runs.
MASTER="$OUT_DIR/batch_step_status_${RUN_ID}.tsv"
SUMMARY="$OUT_DIR/sample_summary_${RUN_ID}.tsv"

printf 'sample\tstep\tstatus\ttimestamp\tdetails\n' > "$MASTER"
printf 'sample\tstatus\tpolished_fasta\tcheckm2_report\n' > "$SUMMARY"

# ---------------- Process one sample ----------------

run_sample() (
    set -Eeuo pipefail

    sample="$1"
    reads="$DATA_DIR/${sample}_ONT.fq.gz"
    work="$OUT_DIR/$sample"

    mkdir -p "$work/.steps/$MARKER_VERSION"
    exec > >(tee -a "$work/pipeline.log") 2>&1

    status_file="$work/step_status.tsv"
    [[ -f "$status_file" ]] ||
        printf 'step\tstatus\ttimestamp\tdetails\n' > "$status_file"

    current_step=initialization

    record() {
        local step_name="$1"
        local state="$2"
        local info="${3:-}"
        local stamp

        info="${info//$'\t'/ }"
        info="${info//$'\n'/ }"
        stamp="$(date '+%Y-%m-%d %H:%M:%S')"

        printf '%s\t%s\t%s\t%s\n' \
            "$step_name" "$state" "$stamp" "$info" >> "$status_file"

        printf '%s\t%s\t%s\t%s\t%s\n' \
            "$sample" "$step_name" "$state" "$stamp" "$info" >> "$MASTER"

        printf '[%s] [%s] [%s] %s %s\n' \
            "$stamp" "$sample" "$state" "$step_name" "$info"
    }

    on_error() {
        local rc="$1"
        local line="$2"

        trap - ERR
        record "$current_step" FAILED "exit=$rc; line=$line"
        rm -f "$work/.complete"
        exit "$rc"
    }

    trap 'on_error "$?" "$LINENO"' ERR

    # Validate expected products before trusting a completion marker.
    validate_step() {
        local name="$1"
        local assembler num i cluster report
        local clusters=()

        case "$name" in
            read_qc)
                [[ -s "$reads" && -s "$work/read_stats.tsv" ]]
                ;;
            subsample)
                for ((i=1; i<=SUBSAMPLES; i++)); do
                    printf -v num '%02d' "$i"
                    [[ -s "$work/subsampled_reads/sample_${num}.fastq" ]] ||
                        return 1
                done
                ;;
            assemble)
                for assembler in flye miniasm; do
                    for ((i=1; i<=SUBSAMPLES; i++)); do
                        printf -v num '%02d' "$i"
                        [[ -s "$work/assemblies/${assembler}_${num}.fasta" ]] ||
                            return 1
                    done
                done
                ;;
            compress)
                [[ -s "$work/autocycler_out/input_assemblies.gfa" ]]
                ;;
            cluster|trim_resolve)
                shopt -s nullglob
                clusters=("$work"/autocycler_out/clustering/qc_pass/cluster_*)
                (( ${#clusters[@]} > 0 )) || return 1

                if [[ "$name" == trim_resolve ]]; then
                    for cluster in "${clusters[@]}"; do
                        [[ -s "$cluster/5_final.gfa" ]] || return 1
                    done
                fi
                ;;
            combine)
                [[ -s "$work/autocycler_out/consensus_assembly.fasta" ]]
                ;;
            medaka)
                [[ -s "$work/${sample}_polished.fasta" ]]
                ;;
            quast)
                [[ -s "$work/quast/report.tsv" ]]
                ;;
            busco)
                [[ -d "$work/busco_result" ]] || return 1
                report="$(find "$work/busco_result" -type f \
                    -name 'short_summary*.txt' -size +0c -print -quit)" ||
                    return 1
                [[ -n "$report" ]]
                ;;
            checkm2)
                [[ -s "$work/checkm2/results/quality_report.tsv" ]] ||
                    return 1
                awk 'END {exit (NR < 2)}' \
                    "$work/checkm2/results/quality_report.tsv"
                ;;
            final_stats)
                [[ -s "$work/final_stats.tsv" ]]
                ;;
            *)
                return 1
                ;;
        esac
    }

    step() {
        local name="$1"
        shift
        local marker="$work/.steps/$MARKER_VERSION/$name.done"

        current_step="$name"

        if [[ -f "$marker" ]] && validate_step "$name"; then
            record "$name" SKIPPED "Previously completed; outputs verified"
            return 0
        fi

        rm -f "$marker"
        record "$name" RUNNING

        # Called directly: errors propagate through errexit and ERR trap.
        "$@"

        if ! validate_step "$name"; then
            echo "ERROR: Output validation failed for $name" >&2
            return 1
        fi

        touch "$marker"
        record "$name" COMPLETED
    }

    qc_reads() {
        [[ -s "$reads" ]] || {
            echo "ERROR: Missing FASTQ: $reads" >&2
            return 1
        }

        seqkit stats -T "$reads" > "$work/read_stats.tsv"

        local bases
        bases="$(awk -F '\t' \
            'NR==2 {gsub(/,/, "", $5); print $5}' "$work/read_stats.tsv")"

        [[ "$bases" =~ ^[0-9]+$ ]] || {
            echo "ERROR: Cannot parse read yield." >&2
            return 1
        }

        echo "Read bases: $bases; minimum required: $MIN_BASES"

        (( bases >= MIN_BASES )) || {
            echo "ERROR: Read yield is below the minimum." >&2
            return 1
        }
    }

    subsample() {
        # Reuse complete existing subsamples.
        if validate_step subsample; then
            return 0
        fi

        if [[ -d "$work/subsampled_reads" ]]; then
            mv "$work/subsampled_reads" \
                "$work/subsampled_reads.incomplete.${RUN_ID}"
        fi

        autocycler subsample \
            --reads "$reads" \
            --out_dir "$work/subsampled_reads" \
            --genome_size "$GENOME_SIZE" \
            --count "$SUBSAMPLES"
    }

    assemble() {
        mkdir -p "$work/assemblies"
        local assembler subset prefix i num
        for assembler in flye miniasm; do
            for ((i=1; i<=SUBSAMPLES; i++)); do
                printf -v num '%02d' "$i"
                subset="$work/subsampled_reads/sample_${num}.fastq"
                prefix="$work/assemblies/${assembler}_${num}"
                [[ -s "$subset" ]] || { echo "Missing subsample: $subset" >&2; return 1; }
                if [[ ! -s "${prefix}.fasta" ]]; then
                    autocycler helper "$assembler" --reads "$subset" \
                        --out_prefix "$prefix" --threads "$THREADS" \
                        --genome_size "$GENOME_SIZE"
                fi
                [[ -s "${prefix}.fasta" ]] || { echo "Missing assembly: ${prefix}.fasta" >&2; return 1; }
            done
        done
    }

    compress() {
        if validate_step compress; then
            return 0
        fi

        autocycler compress \
            -i "$work/assemblies" \
            -a "$work/autocycler_out"
    }

    cluster() {
        if validate_step cluster; then
            return 0
        fi

        autocycler cluster -a "$work/autocycler_out"
    }

    trim_resolve() {
        local cluster
        shopt -s nullglob
        local clusters=("$work"/autocycler_out/clustering/qc_pass/cluster_*)

        (( ${#clusters[@]} > 0 )) || {
            echo "ERROR: No QC-pass clusters; inspect Autocycler QC." >&2
            return 1
        }

        for cluster in "${clusters[@]}"; do
            if [[ ! -s "$cluster/2_trimmed.gfa" ]]; then
                autocycler trim -c "$cluster"
            fi

            if [[ ! -s "$cluster/5_final.gfa" ]]; then
                autocycler resolve -c "$cluster"
            fi

            [[ -s "$cluster/5_final.gfa" ]] || return 1
        done
    }

    combine() {
        if validate_step combine; then
            return 0
        fi

        local cluster
        shopt -s nullglob
        local clusters=("$work"/autocycler_out/clustering/qc_pass/cluster_*)
        local graphs=()

        for cluster in "${clusters[@]}"; do
            graphs+=("$cluster/5_final.gfa")
        done

        (( ${#graphs[@]} > 0 )) || return 1

        autocycler combine \
            -a "$work/autocycler_out" \
            -i "${graphs[@]}"
    }

    polish() {
        activate_env medaka

        local consensus="$work/autocycler_out/consensus_assembly.fasta"
        local medaka_dir="$work/medaka_${RUN_ID}"
        local args=(
            -i "$reads"
            -d "$consensus"
            -o "$medaka_dir"
            -t "$THREADS"
			--bacteria
			-m r1041_e82_400bps_bacterial_methylation
        )

        [[ -s "$consensus" ]] || return 1

        medaka_consensus "${args[@]}"

        [[ -s "$medaka_dir/consensus.fasta" ]] || return 1

        cp "$medaka_dir/consensus.fasta" "$work/${sample}_polished.fasta.tmp"
        mv "$work/${sample}_polished.fasta.tmp" \
            "$work/${sample}_polished.fasta"
    }

    quast_qc() {
        activate_env quast

        quast.py "$work/${sample}_polished.fasta" \
            -o "$work/quast" \
            -t "$THREADS" \
            --min-contig 500 \
            --no-plots
    }

    busco_qc() {
        activate_env busco

        busco \
            -i "$work/${sample}_polished.fasta" \
            -o busco_result \
            --out_path "$work" \
            -l "$BUSCO_LINEAGE" \
            -m genome \
            -c "$THREADS" \
            -f
    }

    checkm2_qc() {
        activate_env checkm2

        local input="$work/checkm2/input"
        local output="$work/checkm2/results"

        mkdir -p "$input"
        cp "$work/${sample}_polished.fasta" "$input/${sample}.fasta"

        if [[ -d "$output" ]]; then
            mv "$output" "${output}.previous.${RUN_ID}"
        fi

        checkm2 predict \
            --input "$input" \
            --output-directory "$output" \
            --database_path "$CHECKM2_DB" \
            --threads "$THREADS" \
            -x fasta
    }

    final_stats() {
        activate_env autocycler

        seqkit stats -T "$work/${sample}_polished.fasta" \
            > "$work/final_stats.tsv"
    }

    echo "========== $sample started $(date) =========="

    rm -f "$work/.complete"
    activate_env autocycler

    step read_qc qc_reads
    step subsample subsample
    step assemble assemble
    step compress compress
    step cluster cluster
    step trim_resolve trim_resolve
    step combine combine
    step medaka polish
    step quast quast_qc
    step busco busco_qc
    step checkm2 checkm2_qc
    step final_stats final_stats

    touch "$work/.complete"
    record sample COMPLETED "All required steps passed"

    echo "========== $sample COMPLETED $(date) =========="
)

# ---------------- Batch loop ----------------

failed_samples=0
completed_samples=0

while IFS= read -r sample || [[ -n "$sample" ]]; do
    sample="${sample%$'\r'}"

    [[ -z "$sample" || "$sample" =~ ^[[:space:]]*# ]] && continue

    if [[ ! "$sample" =~ ^[A-Za-z0-9_.-]+$ ||
          "$sample" == "." || "$sample" == ".." ]]; then
        printf '%s\tFAILED\t-\t-\n' "$sample" >> "$SUMMARY"
        echo "ERROR: Invalid sample ID: $sample" >&2
        failed_samples=$((failed_samples + 1))
        continue
    fi

    # Do not call run_sample inside an if condition.
    # The sample subshell re-enables errexit.
    set +e
    run_sample "$sample"
    sample_rc=$?
    set -e

    if (( sample_rc == 0 )); then
        printf '%s\tCOMPLETED\t%s\t%s\n' "$sample" \
            "$OUT_DIR/$sample/${sample}_polished.fasta" \
            "$OUT_DIR/$sample/checkm2/results/quality_report.tsv" \
            >> "$SUMMARY"

        completed_samples=$((completed_samples + 1))
    else
        printf '%s\tFAILED\t-\t-\n' "$sample" >> "$SUMMARY"

        echo "Sample FAILED: $sample; see $OUT_DIR/$sample/pipeline.log" >&2
        failed_samples=$((failed_samples + 1))
    fi
done < "$SAMPLE_LIST"

# Combine CheckM2 reports only for samples successful in this run.
COMBINED="$OUT_DIR/all_samples_checkm2_${RUN_ID}.tsv"

{
    first=1

    while IFS=$'\t' read -r sample state fasta report; do
        [[ "$state" == COMPLETED ]] || continue
        [[ -s "$report" ]] || continue

        if (( first )); then
            head -n 1 "$report"
            first=0
        fi

        tail -n +2 "$report"
    done < "$SUMMARY"
} > "$COMBINED"

echo "Completed samples: $completed_samples"
echo "Failed samples:    $failed_samples"
echo "Batch step log:    $MASTER"
echo "Sample summary:    $SUMMARY"
echo "Combined CheckM2:  $COMBINED"

if (( failed_samples > 0 )); then
    exit 1
fi
