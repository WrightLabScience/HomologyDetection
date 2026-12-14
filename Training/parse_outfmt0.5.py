#!/usr/bin/env python3
# Usage: python3 parse_outfmt0.5.py
# parse metrics from USalign outfmt0 result
# calculate substitution score using substitution matrix: PFASUM50
# add permutation homology testing
# add secondary structure metrics

# load libraries
import re
import os
import glob
import argparse
import numpy as np
np.random.seed(123)

parser = argparse.ArgumentParser()
parser.add_argument('--in_dir', default='.', help='Directory containing outfmt0_*.txt files')
parser.add_argument('--in_file_pattern', default='outfmt0_*.txt', help='Pattern of input files')
parser.add_argument('--bootstraps', default=1000, type=int, help='Number of bootstraps')
args = parser.parse_args()

######################## function ########################
# build PFASUM50 as numpy matrix
AAs = ["A","R","N","D","C","Q","E","G","H","I","L","K","M","F","P","S","T","W","Y","V","B","Z","J","X","*"]
AA_idx = {aa: i for i, aa in enumerate(AAs)} # lookup dict: index of each AA
substitution_mt = np.array([
	[ 4.1181, -1.1516, -1.3187, -1.4135, 0.4271, -0.5467, -0.6527, 0.1777, -1.6582, -1.1243, -1.1843, -1.0235, -0.5685, -1.9515, -0.6072, 0.8284, 0.0361, -2.5368, -2.1701, 0.0661, -4.3724, -3.6123, -4.1617, -13.4661, -11.0000 ],  # A 
	[ -1.1516, 6.3410, 0.0543, -0.6628, -3.2085, 1.6006, 0.5067, -1.9610, 0.7706, -3.5053, -3.0357, 2.9380, -1.9894, -3.7846, -1.3455, -0.4194, -0.5594, -2.1629, -1.7957, -2.9403, -3.3391, -2.0471, -6.2059, -13.5008, -11.0000 ],  # R 
	[ -1.3187, 0.0543, 6.4672, 2.3024, -2.5179, 0.8192, 0.5566, 0.1585, 1.1040, -4.1629, -4.0977, 0.8743, -2.6216, -3.8050, -1.0904, 1.1291, 0.3253, -3.7763, -1.8740, -3.6076, -0.1568, -2.3424, -7.1221, -13.3773, -11.0000 ],  # N 
	[ -1.4135, -0.6628, 2.3024, 6.8156, -4.3580, 0.6705, 2.5820, -0.5667, -0.1960, -5.4750, -5.1661, 0.2260, -3.9595, -5.3456, -0.5662, 0.4273, -0.5218, -4.7691, -3.4644, -4.5477, 0.2269, -1.0448, -8.2793, -13.5680, -11.0000 ],  # D 
	[ 0.4271, -3.2085, -2.5179, -4.3580, 13.5349, -3.3641, -4.3086, -2.1614, -1.8945, -0.7546, -0.9453, -3.8239, -0.5923, -0.8182, -3.6019, -0.3927, -0.8010, -1.9317, -1.1607, 0.0673, -6.4678, -6.9273, -3.8728, -13.6649, -11.0000 ],  # C 
	[ -0.5467, 1.6006, 0.8192, 0.6705, -3.3641, 5.5795, 2.1372, -1.5923, 1.0862, -3.3001, -2.7545, 1.8720, -1.1216, -3.6631, -1.0426, 0.1982, -0.0434, -3.0610, -1.9214, -2.6993, -2.2648, -0.6904, -5.9511, -13.2661, -11.0000 ],  # Q 
	[ -0.6527, 0.5067, 0.5566, 2.5820, -4.3086, 2.1372, 5.5684, -1.6462, -0.2488, -4.1849, -4.0275, 1.4821, -2.7964, -4.8311, -0.7028, 0.0283, -0.3120, -4.1969, -2.9489, -3.2810, -1.1782, -0.5894, -7.0859, -13.4713, -11.0000 ],  # E 
	[ 0.1777, -1.9610, 0.1585, -0.5667, -2.1614, -1.5923, -1.6462, 7.6508, -1.8185, -4.7058, -4.4215, -1.5991, -3.2786, -3.9992, -1.4409, 0.1840, -1.4823, -3.8328, -3.7343, -3.7264, -3.2391, -4.6258, -7.5259, -13.9053, -11.0000 ],  # G 
	[ -1.6582, 0.7706, 1.1040, -0.1960, -1.8945, 1.0862, -0.2488, -1.8185, 9.7543, -3.3812, -2.8685, 0.1425, -1.8724, -1.2545, -1.5333, -0.4285, -0.8896, -0.9385, 1.6476, -2.8729, -2.5873, -2.6952, -6.0537, -13.4251, -11.0000 ],  # H 
	[ -1.1243, -3.5053, -4.1629, -5.4750, -0.7546, -3.3001, -4.1849, -4.7058, -3.3812, 5.1229, 2.5319, -3.5454, 1.8309, 0.9346, -3.4603, -3.0985, -1.2543, -1.5006, -1.1170, 3.3961, -7.8602, -6.8291, -0.6170, -13.4445, -11.0000 ],  # I 
	[ -1.1843, -3.0357, -4.0977, -5.1661, -0.9453, -2.7545, -4.0275, -4.4215, -2.8685, 2.5319, 4.7049, -3.4581, 2.5303, 1.6870, -3.3650, -3.1578, -1.8626, -0.5308, -0.6881, 1.4829, -7.6730, -6.5019, -0.9662, -13.7126, -11.0000 ],  # L 
	[ -1.0235, 2.9380, 0.8743, 0.2260, -3.8239, 1.8720, 1.4821, -1.5991, 0.1425, -3.5454, -3.4581, 5.5476, -2.1640, -4.3516, -0.7583, 0.0275, -0.1516, -3.5889, -2.4422, -3.0453, -2.4826, -1.3665, -6.4906, -13.3896, -11.0000 ],  # K 
	[ -0.5685, -1.9894, -2.6216, -3.9595, -0.5923, -1.1216, -2.7964, -3.2786, -1.8724, 1.8309, 2.5303, -2.1640, 7.0856, 1.2339, -3.0823, -1.7587, -0.7402, -0.5841, -0.3946, 0.9477, -6.3316, -5.0858, -0.7189, -13.2071, -11.0000 ],  # M 
	[ -1.9515, -3.7846, -3.8050, -5.3456, -0.8182, -3.6631, -4.8311, -3.9992, -1.2545, 0.9346, 1.6870, -4.3516, 1.2339, 7.4322, -3.6222, -3.0316, -2.2851, 2.6305, 3.8302, 0.1942, -7.6136, -7.3522, -1.5800, -13.5461, -11.0000 ],  # F 
	[ -0.6072, -1.3455, -1.0904, -0.5662, -3.6019, -1.0426, -0.7028, -1.4409, -1.5333, -3.4603, -3.3650, -0.7583, -3.0823, -3.6222, 9.1796, -0.0652, -0.8587, -3.3634, -3.3006, -2.5443, -3.7844, -3.8280, -6.4005, -13.7659, -11.0000 ],  # P 
	[ 0.8284, -0.4194, 1.1291, 0.4273, -0.3927, 0.1982, 0.0283, 0.1840, -0.4285, -3.0985, -3.1578, 0.0275, -1.7587, -3.0316, -0.0652, 4.2366, 1.8491, -3.1454, -2.1838, -2.1839, -2.2562, -2.9067, -6.1355, -13.3514, -11.0000 ],  # S 
	[ 0.0361, -0.5594, 0.3253, -0.5218, -0.8010, -0.0434, -0.3120, -1.4823, -0.8896, -1.2543, -1.8626, -0.1516, -0.7402, -2.2851, -0.8587, 1.8491, 4.8833, -2.8511, -1.8993, -0.2699, -3.1362, -3.2086, -4.6244, -13.3413, -11.0000 ],  # T 
	[ -2.5368, -2.1629, -3.7763, -4.7691, -1.9317, -3.0610, -4.1969, -3.8328, -0.9385, -1.5006, -0.5308, -3.5889, -0.5841, 2.6305, -3.3634, -3.1454, -2.8511, 13.6485, 3.3017, -1.8510, -7.3130, -6.7322, -3.8695, -13.7409, -11.0000 ],  # W 
	[ -2.1701, -1.7957, -1.8740, -3.4644, -1.1607, -1.9214, -2.9489, -3.7343, 1.6476, -1.1170, -0.6881, -2.4422, -0.3946, 3.8302, -3.3006, -2.1838, -1.8993, 3.3017, 8.7568, -1.2438, -5.7064, -5.5317, -3.8440, -13.5781, -11.0000 ],  # Y 
	[ 0.0661, -2.9403, -3.6076, -4.5477, 0.0673, -2.6993, -3.2810, -3.7264, -2.8729, 3.3961, 1.4829, -3.0453, 0.9477, 0.1942, -2.5443, -2.1839, -0.2699, -1.8510, -1.2438, 4.6928, -7.1173, -6.0520, -0.6976, -13.4507, -11.0000 ],  # V 
	[ -4.3724, -3.3391, -0.1568, 0.2269, -6.4678, -2.2648, -1.1782, -3.2391, -2.5873, -7.8602, -7.6730, -2.4826, -6.3316, -7.6136, -3.7844, -2.2562, -3.1362, -7.3130, -5.7064, -7.1173, 0.7734, -4.5572, -10.7422, -16.4853, -11.0000 ],  # B 
	[ -3.6123, -2.0471, -2.3424, -1.0448, -6.9273, -0.6904, -0.5894, -4.6258, -2.6952, -6.8291, -6.5019, -1.3665, -5.0858, -7.3522, -3.8280, -2.9067, -3.2086, -6.7322, -5.5317, -6.0520, -4.5572, -0.1769, -9.6217, -16.3932, -11.0000 ],  # Z 
	[ -4.1617, -6.2059, -7.1221, -8.2793, -3.8728, -5.9511, -7.0859, -7.5259, -6.0537, -0.6170, -0.9662, -6.4906, -0.7189, -1.5800, -6.4005, -6.1355, -4.6244, -3.8695, -3.8440, -0.6976, -10.7422, -9.6217, -0.9180, -16.6105, -11.0000 ],  # J 
	[ -13.4661, -13.5008, -13.3773, -13.5680, -13.6649, -13.2661, -13.4713, -13.9053, -13.4251, -13.4445, -13.7126, -13.3896, -13.2071, -13.5461, -13.7659, -13.3514, -13.3413, -13.7409, -13.5781, -13.4507, -16.4853, -16.3932, -16.6105, -20.4804, -11.0000 ],  # X 
	[ -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, -11.0000, 14.0000 ],  # * 
])

# permutation test by bootstrapping, input two aligned AAs
def bootstrap_pvalue(r1_list, r2_list):
	if len(r1_list) == 0: # no aligned
		return 'NA', 'NA', 'NA', 'NA', 'NA'
	# use only amino acids in the substitution matrix (and no gaps)
	mask = np.array([a in AA_idx and b in AA_idx for a, b in zip(r1_list, r2_list)])
	if mask.sum() == 0: # nothing in AAs
		return 'NA', 'NA', 'NA', 'NA', 'NA'
	r1_list, r2_list = r1_list[mask], r2_list[mask]
	# convert them to indices in the substitution matrix
	r1_idx = np.array([AA_idx[a] for a in r1_list])
	r2_idx = np.array([AA_idx[b] for b in r2_list])
	n = len(r1_idx)
	score = substitution_mt[r1_idx, r2_idx].sum() # calculate the original score
	# permute: randomly sampling AA idx
	boot_r1 = r1_idx[np.random.randint(0, n, size=(args.bootstraps, n))]
	boot_r2 = r2_idx[np.random.randint(0, n, size=(args.bootstraps, n))]
	boot_scores = substitution_mt[boot_r1, boot_r2].sum(axis=1) # rowSums: re-calculate the score for each bootstrap replicate
	pval    = (score >= boot_scores).mean() # (bootstrapped) p-value with null of non-homology
	bg_mean = boot_scores.mean()
	bg_std  = boot_scores.std()
	zscore  = (score - bg_mean) / bg_std if bg_std > 0 else 'NA'
	return f'{score:.4f}', f'{pval:.3f}', f'{bg_mean:.4f}', f'{bg_std:.4f}', f'{zscore:.4f}' if zscore != 'NA' else 'NA'

# Calculate secondary structure composition and state changes for a secondary structure (SS) string
def ss_metrics(ss):
	n = len(ss)
	if n == 0:
		return ('NA',) * 5
	coil   = ss.count('C') / n
	helix  = ss.count('H') / n
	turn   = ss.count('T') / n
	strand = ss.count('E') / n
	# number of state changes: positions where consecutive characters differ
	switches = sum(a != b for a, b in zip(ss[:-1], ss[1:])) / (n-1)
	return f'{coil:.4f}', f'{helix:.4f}', f'{turn:.4f}', f'{strand:.4f}', f'{switches:.4f}'


######################## main ########################
# print header
print('\t'.join(['PDBS', 'PDBL', 'TMS', 'TML', 'RMSD', 'LS', 'LL', 'Lwali', 'Lali', 'Lall',
	'nIdentwali', 'nIdentali',
	'scorewali', 'pvalwali', 'bgMeanwali', 'bgStdwali', 'zscorewali',
	'scoreali',  'pvalali',  'bgMeanali',  'bgStdali',  'zscoreali',
	'coilS', 'helixS', 'turnS', 'strandS', 'switchesS',
	'coilL', 'helixL', 'turnL', 'strandL', 'switchesL'
]))

for filepath in sorted(glob.glob(os.path.join(args.in_dir, args.in_file_pattern))):
	with open(filepath) as f:
		content = f.read()

	try:
		# Parse the two new secondary structure lines
		ss_matches = re.findall(r'^([CHTE]+)\s*$', content, re.MULTILINE)
		if len(ss_matches) < 2:
			raise ValueError(f'Expected 2 secondary structure lines, found {len(ss_matches)}')
		ss_raw1, ss_raw2 = ss_matches[0], ss_matches[1]  # Structure_1, Structure_2

		# USalign metrics
		pdbA = re.search(r'Name of Structure_1:\s*(\S+?)(?:\.pdb)?:.*', content).group(1)
		pdbB = re.search(r'Name of Structure_2:\s*(\S+?)(?:\.pdb)?:.*', content).group(1)
		L1   = int(re.search(r'Length of Structure_1:\s*(\d+)', content).group(1))
		L2   = int(re.search(r'Length of Structure_2:\s*(\d+)', content).group(1))
		Lali = re.search(r'Aligned length=\s*(\d+)', content).group(1)
		RMSD = re.search(r'RMSD=\s*([\d.]+)', content).group(1)
		TM1  = re.search(r'TM-score=\s*([\d.]+)\s*\(normalized by length of Structure_1', content).group(1)
		TM2  = re.search(r'TM-score=\s*([\d.]+)\s*\(normalized by length of Structure_2', content).group(1)

		# alignment
		aln_block = re.search(r'\(":" denotes.*?\n(.*?)\n([\.: ]+)\n(.*?)\n', content, re.DOTALL)
		seq1 = np.array(list(aln_block.group(1).strip()))
		aln  = np.array(list(aln_block.group(2)))
		seq2 = np.array(list(aln_block.group(3).strip()))

		# classify aligned columns and subset seqs
		pos_wali = aln == ':'
		pos_ali  = (aln == ':') | (aln == '.')
		wali_r1, wali_r2 = seq1[pos_wali], seq2[pos_wali]
		ali_r1,  ali_r2  = seq1[pos_ali],  seq2[pos_ali]

		# calculate USalign metrics
		Lwali = pos_wali.sum()
		Lall = len(aln)
		n_ident_wali = np.sum(wali_r1 == wali_r2)
		n_ident_ali  = np.sum(ali_r1  == ali_r2)
		score_wali, pval_wali, bg_mean_wali, bg_std_wali, zscore_wali = bootstrap_pvalue(wali_r1, wali_r2)
		score_ali,  pval_ali,  bg_mean_ali,  bg_std_ali,  zscore_ali  = bootstrap_pvalue(ali_r1,  ali_r2)

		# calculate SS metrics
		## assign short and long to the two input structures
		if L1 <= L2:
			pdb_s, pdb_l = pdbA, pdbB
			L_s, L_l = L1, L2
			TM_s, TM_l = TM1, TM2
			ss_s, ss_l = ss_raw1, ss_raw2
		else:
			pdb_s, pdb_l = pdbB, pdbA
			L_s, L_l = L2, L1
			TM_s, TM_l = TM2, TM1
			ss_s, ss_l = ss_raw2, ss_raw1			

		# secondary structure metrics
		coil_s, helix_s, turn_s, strand_s, switches_s = ss_metrics(ss_s)
		coil_l, helix_l, turn_l, strand_l, switches_l = ss_metrics(ss_l)

		print('\t'.join([
			pdb_s, pdb_l,
			TM_s, TM_l, RMSD, str(L_s), str(L_l), str(Lwali), Lali, str(Lall),
			str(n_ident_wali), str(n_ident_ali),
			str(score_wali), str(pval_wali), str(bg_mean_wali), str(bg_std_wali), str(zscore_wali),
			str(score_ali),  str(pval_ali),  str(bg_mean_ali),  str(bg_std_ali),  str(zscore_ali),
			coil_s, helix_s, turn_s, strand_s, switches_s,
			coil_l, helix_l, turn_l, strand_l, switches_l
		]))

	except Exception as e:
		print(f"# ERROR parsing {filepath}: {e}", flush=True)