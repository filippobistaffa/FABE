#!/bin/bash

MAX_JOBS=100
INTERVAL=60
USAGE="Usage: $0 [-m MAX_JOBS] SCRIPT [SCRIPT ...]"

if [[ -t 1 ]]; then
    GREEN=$'\e[32m'
    RED=$'\e[31m'
    RESET=$'\e[0m'
else
    GREEN=""
    RED=""
    RESET=""
fi

function error {
    echo "${RED}$*${RESET}"
}

while getopts "m:" opt; do
    case $opt in
        m) MAX_JOBS=$OPTARG ;;
        *) error "$USAGE"
           exit 1 ;;
    esac
done
shift $((OPTIND - 1))

if [[ $# -eq 0 || ! $MAX_JOBS =~ ^[1-9][0-9]*$ ]]; then
    error "$USAGE"
    exit 1
fi

if hash condor_submit 2>/dev/null; then
    SUBMIT=condor_submit
elif hash sbatch 2>/dev/null; then
    SUBMIT=sbatch
else
    error "Unknown cluster"
    exit 1
fi

function timestamp {
    date '+%Y-%m-%d %H:%M:%S'
}

function count_jobs {
    local out
    if [[ $SUBMIT == condor_submit ]]; then
        out=$(condor_q -af ClusterId 2>/dev/null) || return 1
    else
        out=$(squeue -r -u "$USER" -h -o "%i" 2>/dev/null) || return 1
    fi
    grep -c . <<< "$out"
    return 0
}

function slurm_job_count {
    local spec part n=0
    local parts
    spec=$(sed -nE 's/^#SBATCH[[:space:]]+(--array[=[:space:]]*|-a[[:space:]]*)([^[:space:]]+).*/\2/p' "$1" | tail -n 1)
    spec=${spec%%\%*}
    IFS=, read -ra parts <<< "$spec"
    for part in "${parts[@]}"; do
        if [[ $part =~ ^([0-9]+)(-([0-9]+)(:([0-9]+))?)?$ ]]; then
            local start=$((10#${BASH_REMATCH[1]}))
            local end=$((10#${BASH_REMATCH[3]:-$start}))
            local step=$((10#${BASH_REMATCH[5]:-1}))
            n=$((n + (end - start) / step + 1))
        fi
    done
    echo $((n > 0 ? n : 1))
}

function condor_job_count {
    local n
    n=$(condor_submit -dry-run - "$1" 2>/dev/null | grep -c '^ProcId *=')
    echo $((n > 0 ? n : 1))
}

function script_job_count {
    if [[ $SUBMIT == condor_submit ]]; then
        condor_job_count "$1"
    else
        slurm_job_count "$1"
    fi
}

function wait_for_room {
    local needed=$1 current
    while true; do
        if current=$(count_jobs); then
            if (( current == 0 || current + needed <= MAX_JOBS )); then
                return
            fi
            echo "$current jobs in queue, $needed needed, limit $MAX_JOBS. Waiting..."
        else
            error "Cannot read the queue. Retrying..."
        fi
        sleep "$INTERVAL"
    done
}

function wait_empty_queue {
    local current
    while true; do
        if current=$(count_jobs); then
            if (( current == 0 )); then
                return
            fi
            echo "All scripts processed. $current jobs still in queue..."
        else
            error "Cannot read the queue. Retrying..."
        fi
        sleep "$INTERVAL"
    done
}

total=$#
i=0
failed=()

for script in "$@"; do
    i=$((i + 1))

    if [[ ! -f $script ]]; then
        error "File not found: $script"
        failed+=("$script")
        continue
    fi

    needed=$(script_job_count "$script")

    if (( needed > MAX_JOBS )); then
        echo "Warning: $script has $needed jobs (limit $MAX_JOBS), it will be submitted when the queue is empty"
    fi

    wait_for_room "$needed"

    echo "${GREEN}[$(timestamp)] Submitting $script ($i/$total, $needed jobs) - $((total - i)) scripts left${RESET}"
    if ! $SUBMIT "$script"; then
        error "[$(timestamp)] Submission failed: $script"
        failed+=("$script")
    fi
done

wait_empty_queue
echo "[$(timestamp)] Queue empty"

if (( ${#failed[@]} > 0 )); then
    error "Not submitted: ${failed[*]}"
    exit 1
fi
