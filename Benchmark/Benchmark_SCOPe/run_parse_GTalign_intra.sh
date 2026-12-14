#!/bin/bash

# ============================================================
# Run GTalign on SCOPe intra-family/domain pairs
# Parse GTalign JSON output into a TSV
# ============================================================

pair_list_file="/data/proj04/proj04.08/SCOPe_intra_pairs_sort.1.txt"
pdb_dir="/data/proj04/proj04.08/SCOPe_testset.3"

out_dir="/data/proj04/proj04.08/SCOPe_intra_GTalign"
out_file="${out_dir}/SCOPe_intra_GTalign.tsv"
log_file="${out_dir}/gtalign_run.log"
warning_file="${out_dir}/gtalign_run.warning"

# ------------------------------------------------------------
# Initialize output
# ------------------------------------------------------------

rm -rf "${out_dir}"
mkdir -p "${out_dir}"

: > "${log_file}"
: > "${warning_file}"

# TSV header
printf "%s\n" \
"domA	domB	query_length	reference_length	tmscore_refn	tmscore_query	d0_refn	d0_query	rmsd	2tmscore_refn	2tmscore_query	n_identities	n_matched	n_gaps	n_aligned	query_from	query_to	refn_from	refn_to" \
> "${out_file}"

# ------------------------------------------------------------
# Count pairs
# ------------------------------------------------------------

total=$(wc -l < "${pair_list_file}")
n=0
success=0
failed=0

# ------------------------------------------------------------
# Process each pair
# ------------------------------------------------------------

while IFS=$'\t' read -r domA domB; do

    n=$((n + 1))

    # Unique directory for this pair
    pair_out="${out_dir}/${domA}_${domB}"
	mkdir -p "${pair_out}"

    # GTalign JSON output
    json_out="${pair_out}/${domA}__0.json"

    # --------------------------------------------------------
    # Run GTalign
    # --------------------------------------------------------

    gtalign --qrs="${pdb_dir}/${domA}.pdb" --rfs="${pdb_dir}/${domB}.pdb" --pre-score=0 -s 0 --speed=0 -o "${pair_out}" --outfmt=1 > /dev/null 2>> "${log_file}"
    
    status=$?

    if [[ ${status} -ne 0 ]]; then
        echo "WARNING: GTalign failed: ${domA},${domB}" \
            >> "${warning_file}"

        failed=$((failed + 1))
        rm -rf "${pair_out}"
        continue
    fi

    if [[ ! -f "${json_out}" ]]; then
        echo "WARNING: JSON output missing: ${domA},${domB}" \
            >> "${warning_file}"

        failed=$((failed + 1))
        rm -rf "${pair_out}"
        continue
    fi

    # --------------------------------------------------------
    # Parse JSON
    #
    # IMPORTANT:
    # Use search_results[0].hit_record.alignment
    # for the detailed alignment statistics.
    # --------------------------------------------------------

    result=$(jq -r '
	    .gtalign_search.search_results[0].hit_record as $hit |
        $hit.alignment as $a |

        [
            $hit.query_length,
            $hit.reference_length,

            $a.tmscore_refn,
            $a.tmscore_query,

            $a.d0_refn,
            $a.d0_query,

            $a.rmsd,

            $a["2tmscore_refn"],
            $a["2tmscore_query"],

            $a.n_identities,
            $a.n_matched,
            $a.n_gaps,
            $a.n_aligned,

            $a.query_from,
            $a.query_to,

            $a.refn_from,
            $a.refn_to

        ] | @tsv
    ' "${json_out}")

    # --------------------------------------------------------
    # Check parsed result
    # --------------------------------------------------------

    if [[ -z "${result}" || "${result}" == "null"* ]]; then

        echo "WARNING: could not parse GTalign result: ${domA},${domB}" \
            >> "${warning_file}"

        failed=$((failed + 1))
        rm -rf "${pair_out}"
        continue
    fi


    # --------------------------------------------------------
    # Write TSV
    # --------------------------------------------------------

    printf "%s\t%s\t%s\n" \
        "${domA}" \
        "${domB}" \
        "${result}" \
        >> "${out_file}"

    success=$((success + 1))


    # --------------------------------------------------------
    # Remove per-pair JSON after successful parsing
    # --------------------------------------------------------

    rm -rf "${pair_out}"


    # --------------------------------------------------------
    # Progress
    # --------------------------------------------------------

    if (( n % 100 == 0 )); then
        echo "Progress: ${n} / ${total} pairs | success=${success} failed=${failed}"
    fi

done < "${pair_list_file}"


# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

echo
echo "=========================================="
echo "GTalign finished"
echo "=========================================="
echo "Total pairs:   ${n}"
echo "Successful:    ${success}"
echo "Failed:        ${failed}"
echo
echo "TSV:"
echo "  ${out_file}"
echo
echo "Log:"
echo "  ${log_file}"
echo
echo "Warnings:"
echo "  ${warning_file}"
echo "=========================================="

# END OF SCRIPT
