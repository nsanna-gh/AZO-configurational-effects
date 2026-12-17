
#!/bin/bash

set -euo pipefail

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUTPUT="${1:-$BASE_DIR/energy_analysis.csv}"

export LC_ALL=C

SITES=(
    19 23 25 29
    1923 1925 1929 2325 2329 2529
    192325 192329 192529 232529
    19232529
)

TMP=$(mktemp)

trap 'rm -f "$TMP"' EXIT

for site in "${SITES[@]}"; do

    file="$BASE_DIR/$site/azo${site}_relax.out"

    if [[ ! -f "$file" ]]; then
        echo "ERROR: Missing file: $file" >&2
        exit 1
    fi

    if ! grep -q "JOB DONE" "$file"; then
        echo "ERROR: Incomplete calculation: $file" >&2
        exit 1
    fi

    energy=$(awk '
        /^ *!.*total energy/ {e=$5}
        END {if(e!="") print e}
    ' "$file")

    force=$(awk '
        /Total force[[:space:]]*=/ {f=$4}
        END {if(f!="") print f}
    ' "$file")

    if [[ -z "$energy" || -z "$force" ]]; then
        echo "ERROR: Missing energy or force: $file" >&2
        exit 1
    fi

    n_al=$((${#site} / 2))

    printf "%s,%d,%s,%s\n" \
        "$site" "$n_al" "$energy" "$force" >> "$TMP"

done

awk -F, '
BEGIN {
    Ry_to_eV = 13.605693122994

    print "system,N_Al,Al_at_percent,E_total_Ry,Total_force_Ry_Bohr,DeltaE_Ry,DeltaE_eV"
}

{
    site[NR] = $1
    n[NR] = $2
    energy[NR] = $3
    force[NR] = $4

    if (!($2 in emin) || $3 < emin[$2])
        emin[$2] = $3
}

END {
    for (i=1; i<=NR; i++) {

        delta = energy[i] - emin[n[i]]

        printf "%s,%d,%.2f,%.10f,%.8f,%.10f,%.8f\n",
            site[i],
            n[i],
            n[i]*100/16,
            energy[i],
            force[i],
            delta,
            delta*Ry_to_eV
    }
}' "$TMP" > "$OUTPUT"

cat "$OUTPUT"

echo
echo "Results saved to: $OUTPUT"

