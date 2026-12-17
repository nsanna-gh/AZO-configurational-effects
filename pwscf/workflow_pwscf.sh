
#!/bin/bash
#
# Reproducible Quantum ESPRESSO workflow for ZnO and AZO.
# Original scientific inputs and outputs are never overwritten.
#
# Usage:
#   ./workflow_pwscf.sh SYSTEM [dos|bands|btp2|all]
#
# Examples:
#   NPROC=32 ./workflow_pwscf.sh ZnO dos
#   NPROC=32 ./workflow_pwscf.sh 1923 all
#   NPROC=1  ./workflow_pwscf.sh all all
#
# Load the appropriate QE/MPI environment before execution.

set -euo pipefail

BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$BASE")"

WORK="${WORK_ROOT:-$ROOT/work/qe}"

NPROC="${NPROC:-1}"
MPIEXEC="${MPIEXEC:-mpirun}"

PW="${PW:-pw.x}"
DOS="${DOS:-dos.x}"
PROJWFC="${PROJWFC:-projwfc.x}"
BANDS="${BANDS:-bands.x}"

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export LC_ALL=C

SYSTEM="${1:-}"
MODE="${2:-all}"

SYSTEMS=(ZnO 19 1923 1925 192325 19232529)

case "$MODE" in
    dos|bands|btp2|all) ;;
    *)
        echo "ERROR: Unknown mode: $MODE" >&2
        exit 1
        ;;
esac

case "$SYSTEM" in
    all)
        SELECTED=("${SYSTEMS[@]}")
        ;;
    ZnO|19|1923|1925|192325|19232529)
        SELECTED=("$SYSTEM")
        ;;
    *)
        echo "Usage: $0 SYSTEM [dos|bands|btp2|all]"
        exit 1
        ;;
esac

run_qe() {

    local executable="$1"
    local input="$2"
    local output="${input%.in}.out"

    echo "=========================================="
    echo "START: $(date)"
    echo "Directory: $(pwd)"
    echo "Executable: $executable"
    echo "Input: $input"
    echo "MPI processes: $NPROC"

    "$MPIEXEC" -np "$NPROC" "$executable" \
        -in "$input" > "$output" 2>&1

    if ! grep -q "JOB DONE" "$output"; then
        echo "ERROR: Incomplete calculation: $output" >&2
        exit 1
    fi

    echo "SUCCESS: $output"
    echo "END: $(date)"
}

prepare_directory() {

    local source="$1"
    local target="$2"

    if [[ -e "$target" ]]; then
        echo "ERROR: Work directory already exists:"
        echo "$target"
        echo "Use a new WORK_ROOT to avoid overwriting."
        exit 1
    fi

    mkdir -p "$target"

    cp "$source"/*.in "$target/"

    cp "$BASE"/pseudopotentials/*.UPF "$target/"
}

run_system() {

    local site="$1"
    local stem
    local prefix
    local btp_prefix

    case "$site" in
        ZnO)
            stem="zno"
            prefix="zno_wurtzite"
            btp_prefix="zno_wurtzite_btp"
            ;;
        19)
            stem="azo19"
            prefix="zno_site19"
            btp_prefix="azo_site19_btp"
            ;;
        *)
            stem="$site"
            prefix="$site"
            btp_prefix="${site}_btp"
            ;;
    esac

    local source="$BASE/$site"
    local target="$WORK/$site"

    echo
    echo "=========================================="
    echo "SYSTEM: $site"
    echo "MODE: $MODE"
    echo "=========================================="

    # Branch 1: DOS and projected DOS
    if [[ "$MODE" == dos || "$MODE" == all ]]; then

        prepare_directory "$source" "$target/dos"

        (
            cd "$target/dos"

            run_qe "$PW" "${stem}_scf_dos.in"

            run_qe "$PW" "${stem}_nscf_dos.in"

            run_qe "$DOS" "${stem}_dos.in"

            run_qe "$PROJWFC" "${stem}_projwfc_dos.in"

            echo "DOS/PDOS validation:"

            grep -Ei 'nkstot|spilling|tetrahedr' \
                "${stem}_projwfc_dos.out"
        )

    fi

    # Branch 2: electronic band structure
    if [[ "$MODE" == bands || "$MODE" == all ]]; then

        prepare_directory "$source" "$target/bands"

        (
            cd "$target/bands"

            run_qe "$PW" "${stem}_scf_dos.in"

            run_qe "$PW" "${stem}_nscf_bands.in"

            run_qe "$BANDS" "${stem}_bands.in"
        )

    fi

    # Branch 3: dense-grid QE calculation for BTP2
    if [[ "$MODE" == btp2 || "$MODE" == all ]]; then

        prepare_directory "$source" "$target/btp2"

        (
            cd "$target/btp2"

            # Change only the SCF prefix in a derived input.
            # All physical parameters remain unchanged.

            sed -E \
                "s/^([[:space:]]*prefix[[:space:]]*=[[:space:]]*)'${prefix}'/\1'${btp_prefix}'/" \
                "${stem}_scf_dos.in" \
                > "${stem}_scf_btp.in"

            if ! grep -Eq \
                "^[[:space:]]*prefix[[:space:]]*=[[:space:]]*'${btp_prefix}'" \
                "${stem}_scf_btp.in"; then

                echo "ERROR: Failed to set BTP2 prefix"
                exit 1
            fi

            run_qe "$PW" "${stem}_scf_btp.in"

            run_qe "$PW" "${stem}_nscf_boltztrap.in"

            xml="${btp_prefix}.save/data-file-schema.xml"

            if [[ ! -s "$xml" ]]; then
                echo "ERROR: Missing BTP2 XML: $xml"
                exit 1
            fi

            echo "BTP2 input XML available:"
            echo "$(pwd)/$xml"
        )

    fi

    echo "SYSTEM COMPLETED: $site"
}

for site in "${SELECTED[@]}"; do
    run_system "$site"
done

echo
echo "All requested calculations completed."

