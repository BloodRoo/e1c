#!/bin/bash
set -euo pipefail

USER_HEP_ENV="${USER_HEP_ENV:-/storage/tangmin/.local/hep-env}"
USER_PYTHIA8317="${USER_PYTHIA8317:-/storage/tangmin/.local/pythia8317}"

prepend_path() {
    local name="$1"
    local value="$2"
    local current="${!name:-}"

    [[ -d "$value" ]] || return 0
    if [[ -n "$current" ]]; then
        export "${name}=${value}:${current}"
    else
        export "${name}=${value}"
    fi
}

prepend_path PATH "$USER_HEP_ENV/bin"
prepend_path PATH "$USER_PYTHIA8317/bin"
prepend_path LD_LIBRARY_PATH "$USER_HEP_ENV/lib"
prepend_path LD_LIBRARY_PATH "$USER_PYTHIA8317/lib"
prepend_path SHLIB_PATH "$USER_HEP_ENV/lib"
prepend_path SHLIB_PATH "$USER_PYTHIA8317/lib"
prepend_path LIBPATH "$USER_HEP_ENV/lib"
prepend_path LIBPATH "$USER_PYTHIA8317/lib"
prepend_path PYTHONPATH "$USER_HEP_ENV/lib"
prepend_path CMAKE_PREFIX_PATH "$USER_HEP_ENV"
prepend_path LHAPDF_DATA_PATH "/storage/tangmin/.local/share/LHAPDF"
prepend_path LHAPDF_DATA_PATH "$USER_HEP_ENV/share/LHAPDF"

export ROOTSYS="$USER_HEP_ENV"
export PYTHIA8DATA="${PYTHIA8DATA:-$USER_PYTHIA8317/share/Pythia8/xmldoc}"
unset CLING_STANDARD_PCH

if [[ -z "${CXX:-}" ]]; then
    if [[ -x "$USER_HEP_ENV/bin/x86_64-conda-linux-gnu-g++" ]]; then
        CXX="$USER_HEP_ENV/bin/x86_64-conda-linux-gnu-g++"
    elif [[ -x /usr/bin/g++ ]]; then
        CXX="/usr/bin/g++"
    else
        CXX="g++"
    fi
fi

PYTHIA8_CONFIG="${PYTHIA8_CONFIG:-}"
if [[ -z "$PYTHIA8_CONFIG" && -x "$USER_PYTHIA8317/bin/pythia8-config" ]]; then
    PYTHIA8_CONFIG="$USER_PYTHIA8317/bin/pythia8-config"
fi
PYTHIA8_CONFIG="${PYTHIA8_CONFIG:-$(command -v pythia8-config || true)}"

if [[ -z "$PYTHIA8_CONFIG" ]]; then
    echo "pythia8-config not found; Pythia8 is required" >&2
    exit 1
fi
PYTHIA_FLAGS="$("$PYTHIA8_CONFIG" --cxxflags)"
PYTHIA_LIBS="$("$PYTHIA8_CONFIG" --libs)"

FASTJET_CONFIG="${FASTJET_CONFIG:-}"
if [[ -z "$FASTJET_CONFIG" && -x "$USER_HEP_ENV/bin/fastjet-config" ]]; then
    FASTJET_CONFIG="$USER_HEP_ENV/bin/fastjet-config"
fi
FASTJET_CONFIG="${FASTJET_CONFIG:-$(command -v fastjet-config || true)}"

if [[ -z "$FASTJET_CONFIG" ]]; then
    echo "fastjet-config not found; FastJet is required" >&2
    exit 1
fi
FASTJET_FLAGS="$("$FASTJET_CONFIG" --cxxflags --libs --plugins)"

ROOT_CONFIG="${ROOT_CONFIG:-}"
if [[ -z "$ROOT_CONFIG" && -x "$USER_HEP_ENV/bin/root-config" ]]; then
    ROOT_CONFIG="$USER_HEP_ENV/bin/root-config"
fi
ROOT_CONFIG="${ROOT_CONFIG:-$(command -v root-config || true)}"
if [[ -z "$ROOT_CONFIG" ]]; then
    echo "root-config not found; ROOT is required for root output" >&2
    exit 1
fi
ROOT_FLAGS="$("$ROOT_CONFIG" --cflags --libs)"
ROOT_BINDIR="$("$ROOT_CONFIG" --bindir 2>/dev/null || true)"
if [[ -z "$ROOT_BINDIR" ]]; then
    ROOT_BINDIR="$(cd "$(dirname "$ROOT_CONFIG")" && pwd)"
fi
HADD="${HADD:-$ROOT_BINDIR/hadd}"
if [[ ! -x "$HADD" ]]; then
    echo "hadd not found; ROOT hadd is required for merging" >&2
    exit 1
fi

CXX_STANDARD="${CXX_STANDARD:--std=c++20}"

"$CXX" one_point_function.cpp -o one_point_function \
        $PYTHIA_FLAGS $PYTHIA_LIBS $FASTJET_FLAGS $ROOT_FLAGS \
        "$CXX_STANDARD" -O2 -lpthread

if [[ "${COMPILE_ONLY:-0}" == "1" ]]; then
    echo "Compilation finished."
    exit 0
fi

TOTAL_EVENTS="${TOTAL_EVENTS:-500000}"
NUM_JOBS="${NUM_JOBS:-200}"
if [[ -n "${JET_TYPE:-}" ]]; then
    jet_types=("$JET_TYPE")
else
    read -r -a jet_types <<< "${JET_TYPES:-Quark Gluon}"
fi

if [[ -n "${HADRON_FLAG:-}" ]]; then
    hadron_flags=("$HADRON_FLAG")
else
    read -r -a hadron_flags <<< "${HADRON_FLAGS:-1 2}"
fi

if (( NUM_JOBS <= 0 )); then
    echo "NUM_JOBS must be positive" >&2
    exit 1
fi

if (( TOTAL_EVENTS % NUM_JOBS != 0 )); then
    echo "TOTAL_EVENTS must be divisible by NUM_JOBS" >&2
    exit 1
fi

read -r -a energies <<< "${ENERGIES:-250 300 350 400 450 500 550 600 650 700 750 800 850 900 950 1000}"
events_per_job=$((TOTAL_EVENTS / NUM_JOBS))
jets_per_job=$((events_per_job * 2))
total_jets=$((TOTAL_EVENTS * 2))

for hadron_flag in "${hadron_flags[@]}"; do
    if [[ "$hadron_flag" == "1" ]]; then
        level="parton"
        default_data_dir="data_eec_parton"
        data_dir="${DATA_DIR_PARTON:-${DATA_DIR:-$default_data_dir}}"
    elif [[ "$hadron_flag" == "2" ]]; then
        level="hadron"
        default_data_dir="data_eec_hadron"
        data_dir="${DATA_DIR_HADRON:-${DATA_DIR:-$default_data_dir}}"
    else
        echo "HADRON_FLAGS entries must be 1 or 2; got ${hadron_flag}" >&2
        exit 1
    fi

    for jet_type in "${jet_types[@]}"; do
        log_dir="${LOG_DIR:-log/logs_${jet_type,,}_${level}}"
        mkdir -p "$data_dir" "$log_dir"

        for energy in "${energies[@]}"; do
            echo "Processing Q = ${energy} GeV, jet type = ${jet_type}, level = ${level}"
            rm -f "${log_dir}/energy_${energy}_seed_"*.log

            seeds=()
            for ((i=0; i<NUM_JOBS; i++)); do
                seeds+=("$(shuf -i 1-900000000 -n 1)")
            done

            job_index=0
            for seed in "${seeds[@]}"; do
                log_file="${log_dir}/energy_${energy}_seed_${seed}.log"
                ./one_point_function "$energy" "$hadron_flag" "$seed" "$jet_type" \
                    "$events_per_job" "$job_index" "$data_dir" > "$log_file" 2>&1 &
                job_index=$((job_index + 1))
            done

            wait

            files_to_combine=()
            for ((i=0; i<NUM_JOBS; i++)); do
                file="${data_dir}/${energy}GeV_${jet_type}_${level}_${jets_per_job}jets_${i}.root"
                if [[ ! -f "$file" ]]; then
                    echo "Missing result file: $file" >&2
                    exit 1
                fi
                files_to_combine+=("$file")
            done

            result_file="${data_dir}/${energy}GeV_${jet_type}_${level}_${total_jets}jets_combined.root"

            echo "Merging ${#files_to_combine[@]} ROOT files..."
            "$HADD" -v 0 -f "$result_file" "${files_to_combine[@]}" >/dev/null

            rm -f "${files_to_combine[@]}"
            echo "Saved: $result_file"
            echo "----------------------------------------"
        done
    done
done

echo "All energy points finished."
