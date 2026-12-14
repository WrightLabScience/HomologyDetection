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

parser = argparse.ArgumentParser()
parser.add_argument('--in_dir', default='.', help='Directory containing outfmt0_*.txt files')
parser.add_argument('--in_file_pattern', default='outfmt0_*.txt', help='Pattern of input files')
parser.add_argument('--bootstraps', default=1000, type=int, help='Number of bootstraps')
parser.add_argument('--pred_cutoff', default=0, type=float, help='Predicted probability cutoff for writing output')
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

# coefs from glm model
Intercept = -9.82671141078298
coefs = {'TMmin_zscoreali':0.816424313242711, 'TMmin_RMSD':1.83969672781465, 'TMmin_Lwali':0.041748771449579, 'TMmin_scorewali':-0.0185851278514185, 'TMmin_turnS':88.2288344126883, 'TMmin_alicov':17.3357095127976, 'TMmin_coilS':5.39695685790113, 'TMmin_Lmin':0.0446424110894414, 'TMmin_turnL':-64.1976957917192, 'TMmin_coilL':-21.8195567010222, 'TMmin_TMmax':3.40588285738916, 'TMmin_helixL':-13.0413332079881, 'TMmin_strandL':19.137499289751, 'TMmin_bgMeanali':-0.0292484039830471, 'TMmin_bgStdali':0.0119221763206156, 'zscoreali_RMSD':-0.187078924859661, 'zscoreali_Lwali':-0.00134986296543583, 'zscoreali_scorewali':0.0047094613151998, 'zscoreali_turnS':0.162923226686804, 'zscoreali_alicov':-1.89765891824939e-05, 'zscoreali_coilS':0.194232424138559, 'zscoreali_Lmin':0.00160433848509126, 'zscoreali_turnL':0.94612878243536, 'zscoreali_coilL':1.0830115933406, 'zscoreali_TMmax':-0.021306595060088, 'zscoreali_helixL':-0.406812933862118, 'zscoreali_strandL':0.193713108817687, 'zscoreali_bgMeanali':0, 'zscoreali_bgStdali':0.0017342631369255, 'RMSD_Lwali':-0.0179997320317996, 'RMSD_scorewali':0.00445605415560323, 'RMSD_turnS':1.44669737334459, 'RMSD_alicov':0.513050812757021, 'RMSD_coilS':-0.284319556197968, 'RMSD_Lmin':-0.000185387937691065, 'RMSD_turnL':-1.05829236306673, 'RMSD_coilL':-1.46353766081377, 'RMSD_TMmax':-0.651157996470981, 'RMSD_helixL':-0.189433094183221, 'RMSD_strandL':0.169400433312891, 'RMSD_bgMeanali':-0.000107029512086623, 'RMSD_bgStdali':0.0680879451151617, 'Lwali_scorewali':-9.33004455225869e-05, 'Lwali_turnS':0.300671715852755, 'Lwali_alicov':-0.0462664929779369, 'Lwali_coilS':-0.00346593320213005, 'Lwali_Lmin':3.28461191916614e-05, 'Lwali_turnL':0.678219278745245, 'Lwali_coilL':-1.22853396555289e-07, 'Lwali_TMmax':2.1061016343021e-06, 'Lwali_helixL':-0.0423327341350034, 'Lwali_strandL':-0.0345050405105794, 'Lwali_bgMeanali':-0.000102793574309372, 'Lwali_bgStdali':-0.00081749311006482, 'scorewali_turnS':-0.0732578563263017, 'scorewali_alicov':0, 'scorewali_coilS':0.00524974061132085, 'scorewali_Lmin':4.80222157553648e-05, 'scorewali_turnL':-0.0527501630966014, 'scorewali_coilL':-0.0248734676293286, 'scorewali_TMmax':-0.00766772486926521, 'scorewali_helixL':0.0408840214531396, 'scorewali_strandL':-0.0215566434508205, 'scorewali_bgMeanali':3.64314794953557e-05, 'scorewali_bgStdali':1.62067919780884e-08, 'turnS_alicov':-75.2971853437066, 'turnS_coilS':-17.9067578618005, 'turnS_Lmin':0.0118554689953336, 'turnS_turnL':112.331506969285, 'turnS_coilL':0, 'turnS_TMmax':29.5983394722157, 'turnS_helixL':-28.257060327358, 'turnS_strandL':-55.6973138347204, 'turnS_bgMeanali':0.267780389026301, 'turnS_bgStdali':0.790962611399126, 'alicov_coilS':-10.5026187814508, 'alicov_Lmin':-0.0883047265694396, 'alicov_turnL':24.674861257275, 'alicov_coilL':7.38984715295348, 'alicov_TMmax':0.948868783680958, 'alicov_helixL':12.476245933185, 'alicov_strandL':0, 'alicov_bgMeanali':0.0668076113439204, 'alicov_bgStdali':0.0854332926626018, 'coilS_Lmin':0.0355193569664875, 'coilS_turnL':49.128627522982, 'coilS_coilL':-10.9435219011294, 'coilS_TMmax':16.2932823917242, 'coilS_helixL':3.11075342116101, 'coilS_strandL':12.4879044496001, 'coilS_bgMeanali':0.0601403315017009, 'coilS_bgStdali':-0.216265656076749, 'Lmin_turnL':-0.173146414698531, 'Lmin_coilL':-0.0156275190938377, 'Lmin_TMmax':0.0442308083049931, 'Lmin_helixL':0.0411769179403472, 'Lmin_strandL':0.00890542734655965, 'Lmin_bgMeanali':7.0223907458361e-06, 'Lmin_bgStdali':-0.000208659679925677, 'turnL_coilL':84.5912166364676, 'turnL_TMmax':-14.1837223811672, 'turnL_helixL':51.48281317823, 'turnL_strandL':2.70062283270476, 'turnL_bgMeanali':0.132355261416379, 'turnL_bgStdali':0.501646650717027, 'coilL_TMmax':-10.7921753758984, 'coilL_helixL':11.1078412183597, 'coilL_strandL':20.2376289694409, 'coilL_bgMeanali':-0.0567104086385545, 'coilL_bgStdali':-0.207996992008787, 'TMmax_helixL':2.32345727265595, 'TMmax_strandL':0.560357705522789, 'TMmax_bgMeanali':-0.0484640923653313, 'TMmax_bgStdali':-2.85941725735659e-06, 'helixL_strandL':16.9421290633339, 'helixL_bgMeanali':0.014775905831905, 'helixL_bgStdali':-0.0973267816522403, 'strandL_bgMeanali':0.0594637163310733, 'strandL_bgStdali':0.163881700568004, 'bgMeanali_bgStdali':-0.00015412862059334, 'TMmin':-0.32233525060166, 'zscoreali':0.212244932536817, 'RMSD':-0.40712775933372, 'Lwali':0.0169630523831354, 'scorewali':-0.000245153438835469, 'turnS':-12.4233992684386, 'alicov':4.29653523816857, 'coilS':0.0741053669535381, 'Lmin':0.00584183928173811, 'turnL':-69.4815530992089, 'coilL':12.8568300284119, 'TMmax':-0.00606961702861736, 'helixL':1.26623195405781, 'strandL':-12.1767865582927, 'bgMeanali':0.00134547469188358, 'bgStdali':-0.0426464240206441}


# permutation test by bootstrapping, input two aligned AAs
def bootstrap_pvalue(r1_list, r2_list):
	np.random.seed(123)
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
	zscore  = (score - bg_mean) / bg_std if bg_std > 0 else float('nan')
	return score, pval, bg_mean, bg_std, zscore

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
	return coil, helix, turn, strand, switches


######################## main ########################
header_cols = [
    'PDBS','PDBL','TMS','TML','RMSD','LS','LL','Lwali','Lali','Lall',
    'nIdentwali','nIdentali',
    'scorewali','pvalwali','bgMeanwali','bgStdwali','zscorewali',
    'scoreali','pvalali','bgMeanali','bgStdali','zscoreali',
    'coilS','helixS','turnS','strandS','switchesS',
    'coilL','helixL','turnL','strandL','switchesL',
    'globalpid','localpid','localwpid','TMmin','TMmax',
    'alicov','aliwcov','Ldiff','Lmin','Lmax','gaps',
    'pred','prob',
]
print('\t'.join(header_cols))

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
		Lali = int(re.search(r'Aligned length=\s*(\d+)', content).group(1))
		RMSD = float(re.search(r'RMSD=\s*([\d.]+)', content).group(1))
		TM1  = float(re.search(r'TM-score=\s*([\d.]+)\s*\(normalized by length of Structure_1', content).group(1))
		TM2  = float(re.search(r'TM-score=\s*([\d.]+)\s*\(normalized by length of Structure_2', content).group(1))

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
		Lwali = int(pos_wali.sum())
		Lall = len(aln)
		n_ident_wali = int(np.sum(wali_r1 == wali_r2))
		n_ident_ali  = int(np.sum(ali_r1  == ali_r2))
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

		# variables
		feat = {
			'PDBS': pdb_s, 'PDBL': pdb_l,
			'TMS': TM_s, 'TML': TM_l, 'RMSD': RMSD,
			'LS': L_s, 'LL': L_l, 'Lwali': Lwali, 'Lali': Lali, 'Lall': Lall,
			'nIdentwali': n_ident_wali, 'nIdentali': n_ident_ali,
			'scorewali': score_wali, 'pvalwali': pval_wali, 'bgMeanwali': bg_mean_wali, 'bgStdwali': bg_std_wali, 'zscorewali':zscore_wali,
			'scoreali': score_ali, 'pvalali': pval_ali, 'bgMeanali': bg_mean_ali, 'bgStdali': bg_std_ali, 'zscoreali': zscore_ali,
			'coilS': coil_s, 'helixS': helix_s, 'turnS': turn_s, 'strandS': strand_s, 'switchesS': switches_s,
			'coilL': coil_l, 'helixL': helix_l, 'turnL': turn_l, 'strandL': strand_l, 'switchesL': switches_l,
			'globalpid':  100 * n_ident_ali / Lall,
			'localpid':   100 * n_ident_ali / Lali if Lali > 0 else float('nan'),
			'localwpid':  100 * n_ident_wali / Lwali if Lwali > 0 else float('nan'),
			'TMmin':      min(TM_s, TM_l),
			'TMmax':      max(TM_s, TM_l),
			'alicov':     Lali / Lall,
			'aliwcov':    Lwali / Lall,
			'Ldiff':      abs(L_s - L_l) / min(L_s, L_l),
			'Lmin':       min(L_s, L_l),
			'Lmax':       max(L_s, L_l),
			'gaps':       Lall - Lali,
		}

		# logistic model
		pred = Intercept
		for name, coef in coefs.items():
			if name in feat: # main effect
				pred += coef * feat[name]
			else: # interaction
				nms = name.split('_')
				if len(nms) != 2:
					raise ValueError(f'Naming problem: {name}')
				pred += coef * feat[nms[0]] * feat[nms[1]]
		prob = np.exp(pred) / (1 + np.exp(pred))

		feat['pred'] = f'{pred:.6f}'
		feat['prob'] = f'{prob:.6f}'
		values_row = [str(feat.get(c, 'NA')) for c in header_cols]
		print('\t'.join(values_row))

	except Exception as e:
		print(f"# ERROR parsing {filepath}: {e}", flush=True)