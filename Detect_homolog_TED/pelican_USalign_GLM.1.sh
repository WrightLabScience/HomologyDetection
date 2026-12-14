#!/bin/bash

# set par
n_pdb=${4}
dir_domain=${5}
present_pdb_list=${6}
block_size=$((100-1))

# load present pdbs into associative array
declare -A present_pdbs
while IFS= read -r pdb; do
	present_pdbs[$pdb]=1
done < ${present_pdb_list}
echo ${#present_pdbs[@]}

# prepare files
chmod +x USalign
batch_i=${1}
block_start_A=${2}
block_end_A=$((${2}+${block_size}))
block_start_B=${3}
block_end_B=$((${3}+${block_size}))
if [[ ${block_start_A} -gt ${n_pdb} || ${block_start_B} -gt ${n_pdb} ]]; then
	echo "block_start exceeds total pdb ${n_pdb}: ${block_start_A} ${block_start_B}, exiting..."
	exit 0
fi
if [ ${block_end_A} -gt ${n_pdb} ]; then block_end_A=${n_pdb}; fi
if [ ${block_end_B} -gt ${n_pdb} ]; then block_end_B=${n_pdb}; fi

# function: fetch PDBs with retry
download_block() {
	local block_start=$1
	local block_end=$2
	local max_retries=5
	local retry=0
	local -a pdb_ids=()
	for i in $(seq ${block_start} ${block_end}); do
		if [ -z "${present_pdbs[$i]}" ]; then
			echo "# SKIP: ${i}.pdb not in present list"
			continue
		fi
		if [ -s "${i}.pdb" ] && grep -qE '^(ATOM|HETATM)' "${i}.pdb"; then
			echo "# SKIP: ${i}.pdb already exists and is valid"
			continue
		fi
		pdb_ids+=("${i}")

	done
	echo "# Need to download ${#pdb_ids[@]} PDBs: ${block_start}-${block_end}"
	if [ ${#pdb_ids[@]} -eq 0 ]; then
		return 0
	fi
	while [ $retry -lt $max_retries ]; do
		echo "# Downloading ${#pdb_ids[@]} PDBs in one Pelican request (attempt $((retry+1))/${max_retries})"
		cmd=(pelican object get)
		for i in "${pdb_ids[@]}"; do
			cmd+=("${dir_domain}${i}.pdb")
		done
		cmd+=(.)
		"${cmd[@]}"
		failed_ids=()
		for i in "${pdb_ids[@]}"; do
			if [ ! -s "${i}.pdb" ]; then
				echo "# WARNING: ${i}.pdb missing after download"
				failed_ids+=("${i}")
			elif ! grep -qE '^(ATOM|HETATM)' "${i}.pdb"; then
				echo "# WARNING: ${i}.pdb downloaded but invalid PDB content"
				rm -f "${i}.pdb"
				failed_ids+=("${i}")
			fi
		done
		if [ ${#failed_ids[@]} -eq 0 ]; then
			echo "# Successfully downloaded all PDBs in block ${block_start}-${block_end}"
			return 0
		fi
		pdb_ids=("${failed_ids[@]}")
		retry=$((retry+1))
		if [ $retry -lt $max_retries ]; then
			echo "# WARNING: ${#pdb_ids[@]} PDBs failed; retrying in 10 seconds..."
			sleep 10
		fi
	done
	echo "# ERROR: failed to download PDBs after ${max_retries} attempts:"
	printf '%s\n' "${pdb_ids[@]}"
	return 1
}

# Download block A
if ! download_block ${block_start_A} ${block_end_A}; then
	echo "# Putting job on hold due to download failure in block A"
	exit 1
fi

# Download block B
if [ ${block_start_A} -ne ${block_start_B} ]; then
	if ! download_block ${block_start_B} ${block_end_B}; then
		echo "# Putting job on hold due to download failure in block B"
		exit 1
	fi
fi

# run USalign: loop through cells in the block
echo "# Processing block ${batch_i}: ${block_start_A}-${block_end_A} vs. ${block_start_B}-${block_end_B}..."
for row_i in $(seq 0 ${block_size}); do
	pdbA=$((${block_start_A} + ${row_i}))
	if [[ ${pdbA} -gt ${n_pdb} ]]; then break; fi  # break outer loop early
	if [ ! -f "${pdbA}.pdb" ]; then continue; fi   # skip missing pdbA early
	if [ ${block_start_A} -eq ${block_start_B} ]; then
		col_begin=$((row_i + 1))  # skip lower triangle + diagonal
	else
		col_begin=0               # all pairs for off-diagonal blocks
	fi
	for col_j in $(seq ${col_begin} ${block_size}); do
		pdbB=$((${block_start_B} + ${col_j}))
		if [[ ${pdbB} -gt ${n_pdb} ]]; then break; fi  # break inner loop early
		if [ ! -f "${pdbB}.pdb" ]; then continue; fi
		./USalign "${pdbA}.pdb" "${pdbB}.pdb" -mol prot > outfmt0_${pdbA}_${pdbB}.txt
	done
done

# parse and pred
python3 ./parse_outfmt0.8.py > out_${1}_${2}_${3}.txt

# rm files
rm *.pdb USalign parse_outfmt0.8.py outfmt0_*.txt
########### END OF SCRIPT ###########