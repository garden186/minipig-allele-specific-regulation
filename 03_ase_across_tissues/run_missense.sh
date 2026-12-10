#!/usr/bin/env bash
# Reproduce the missense ASE tables, exon coverage and figure panels.
set -euo pipefail

script_dir=$(cd "$(dirname "$0")" && pwd)
if [[ ${1:-} != --worker ]]; then
    if [[ $# != 7 ]]; then
        echo "Usage: bash $0 samples.tsv tracks.tsv parts.tsv.gz genes.gtf.gz cds.fa.gz peptides.fa.gz outdir" >&2
        exit 2
    fi
    mkdir -p "$7"
    run=$(mktemp -d "$(cd "$7" && pwd)/missense.XXXXXX")
    echo QUEUED > "$run/status"
    nohup bash "$0" --worker "$1" "$2" "$3" "$4" "$5" "$6" "$run" \
        > "$run/run.log" 2>&1 < /dev/null &
    printf 'PID %s\nLog %s/run.log\nStatus %s/status\n' "$!" "$run" "$run"
    exit 0
fi

shift
samples=$1 tracks=$2 annotation=$3 gtf=$4 cds=$5 peptides=$6 run=$7
python=${PYTHON:-python3}
stage=TABLES
status() { printf '%s\n' "$1" > "$run/status.tmp" && mv "$run/status.tmp" "$run/status"; }
trap 'rc=$?; if (( rc != 0 )); then status "FAILED $stage (exit $rc)"; fi' EXIT

status "$stage"
"$python" "$script_dir/missense_ase.py" "$samples" "$gtf" "$cds" "$peptides" "$run"
stage=COVERAGE
status "$stage"
mkdir "$run/tracks"
track_dir=$(cd "$(dirname "$tracks")" && pwd)
{
    IFS= read -r header
    [[ ${header%$'\r'} == $'library\tgene\tread_group\talignment\tmarkers\tsource_parts' ]] || {
        echo "Unexpected coverage manifest columns" >&2; exit 2;
    }
    while IFS=$'\t' read -r library gene rg alignment markers parts || [[ -n $library ]]; do
        [[ -n $library ]] || continue
        [[ $alignment = /* ]] || alignment="$track_dir/$alignment"
        [[ $markers = /* ]] || markers="$track_dir/$markers"
        IFS=';' read -ra part_list <<< "${parts%$'\r'}"
        options=()
        for part in "${part_list[@]}"; do options+=(--part "$part"); done
        echo "$library $gene"
        prefix="$run/tracks/${library}_${gene}"
        [[ ! -e "$prefix.counts.tsv" ]] || { echo "Duplicate library and locus: $prefix" >&2; exit 2; }
        "$python" "$script_dir/../05_locus_examples/missense_coverage.py" "$gene" "$library" \
            "$alignment" "$markers" "$annotation" "$prefix" --read-group "$rg" "${options[@]}"
    done
} < "$tracks"

stage=PANELS
status "$stage"
MPLBACKEND=Agg "$python" "$script_dir/missense_panels.py" "$run" "$run/tracks" "$gtf" "$cds" "$run/Fig1F-H.pdf"
status COMPLETE
