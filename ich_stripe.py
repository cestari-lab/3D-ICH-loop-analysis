import os
import cooler
import numpy as np
import pandas as pd
import random
from scipy.stats import fisher_exact

# ==========================================
# 1. SETUP PARAMETERS & PATHS
# ==========================================
# Switch between WT_norm_scaled_clean.cool and DAC4_norm_scaled_clean.cool
clr = cooler.Cooler("./cool/WT_norm_scaled_clean.cool")

STRIPES_INPUT_FILE = "./stripes/wt_stripes_cf7.bedpe" 
ICH_INPUT_FILE     = "./bedgraphs/aligned_dots_WT.bed"

ICH_WINDOW   = 20_000    
w_bins = ICH_WINDOW // clr.binsize
TRANS_ENRICHMENT_FACTOR = 1.20

print(f"Initializing High-Speed Dual-Layer Spatial Pipeline on: {os.path.basename(clr.filename)}")

# ==========================================
# 2. LOAD NATIVE ANCHOR TRACKS
# ==========================================
real_ich_coordinates = []
with open(ICH_INPUT_FILE, 'r') as f:
    for line in f:
        if line.startswith('#') or line.startswith('track') or line.startswith('browser'): continue
        parts = line.strip().split()
        if not parts or len(parts) < 2: continue
        real_ich_coordinates.append((parts[0], int(parts[1]) // clr.binsize))

stripe_targets = []
with open(STRIPES_INPUT_FILE, 'r') as f:
    for line_idx, line in enumerate(f, 1):
        if line.startswith('#') or line.startswith('track') or line.startswith('chrom1'): continue
        parts = line.strip().split()
        if not parts or len(parts) < 6: continue
        
        chrom_name = parts[0]
        start_1, end_1 = int(parts[1]), int(parts[2])
        start_2, end_2 = int(parts[4]), int(parts[5])
        bin_1 = ((start_1 + end_1) // 2) // clr.binsize
        bin_2 = ((start_2 + end_2) // 2) // clr.binsize
        
        stripe_targets.append({
            'stripe_id': f"stripe_{line_idx}",
            'chrom_1': chrom_name, 
            'start_1': start_1, 'end_1': end_1, 'bin_1': bin_1,
            'start_2': start_2, 'end_2': end_2, 'bin_2': bin_2
        })

print(f"[+] Total Validated Stripes Loaded: {len(stripe_targets)}")

# ==========================================
# 3. HIGH-SPEED MATRIX PRE-CACHING
# ==========================================
print("Caching raw Hi-C contact layers into RAM...")
matrix_cache = {}
sampled_values = []

for chrom in clr.chromnames:
    matrix_cache[chrom] = clr.matrix(balance=False).fetch(chrom)

all_chroms = list(clr.chromnames)
for i, c1 in enumerate(all_chroms):
    for c2 in all_chroms[i+1:]:
        matrix_cache[(c1, c2)] = clr.matrix(balance=False).fetch(c1, c2)
        matrix_cache[(c2, c1)] = matrix_cache[(c1, c2)].T

for chrom in list(clr.chromnames)[:5]:
    chunk = matrix_cache[chrom]
    sampled_values.extend(chunk[chunk > 0][:5000])
global_baseline_noise = np.nanmedian(sampled_values)
TRANS_THRESHOLD = global_baseline_noise * TRANS_ENRICHMENT_FACTOR

print("Generating genomic shuffled mock control hubs...")
mock_ich_coordinates = []
random.seed(42)  

for chrom, real_b in real_ich_coordinates:
    chrom_len_bins = clr.chromsizes[chrom] // clr.binsize
    mock_b = random.randint(0, chrom_len_bins - 1)
    mock_ich_coordinates.append((chrom, mock_b))
# ==========================================
# 4. EXECUTE SPATIAL INTERACTION RUNS & RECORD ROW DATA
# ==========================================
print("Evaluating physical contact matrices for true spatial loops...")
detailed_rows = []

real_cis_co, real_cis_ind = 0, 0
mock_cis_co, mock_cis_ind = 0, 0
real_trans_co, real_trans_ind = 0, 0
mock_trans_co, mock_trans_ind = 0, 0

for stripe in stripe_targets:
    chrom_1, bin_1 = stripe['chrom_1'], stripe['bin_1']
    
    # --- PART A: CIS-CHROMOSOMAL PHYSICAL CONTACT CHECK ---
    real_cis_match = False
    mock_cis_match = False
    max_real_cis_contact = 0.0
    max_mock_cis_contact = 0.0
    
    cis_matrix = matrix_cache[chrom_1]
    num_bins = cis_matrix.shape
    
    r_min = max(0, bin_1 - w_bins)
    r_max = min(num_bins[0], bin_1 + w_bins + 1) 

    for ich_chrom, ich_b in real_ich_coordinates:
        if ich_chrom == chrom_1:
            c_min_r = max(0, ich_b - w_bins)
            c_max_r = min(num_bins[1], ich_b + w_bins + 1) 
            real_cis_contact = np.nanmax(cis_matrix[r_min:r_max, c_min_r:c_max_r]) if cis_matrix[r_min:r_max, c_min_r:c_max_r].size > 0 else 0
            max_real_cis_contact = real_cis_contact
            
            bg_c_min = min(num_bins[1] - 3, ich_b + 4) if ich_b + 4 < num_bins[1] else max(0, ich_b - 7)
            bg_c_max = min(num_bins[1], ich_b + 7) if ich_b + 4 < num_bins[1] else max(3, ich_b - 4)
            local_bg_val = np.nanmean(cis_matrix[r_min:r_max, bg_c_min:bg_c_max]) if cis_matrix[r_min:r_max, bg_c_min:bg_c_max].size > 0 else 1
            
            if real_cis_contact > (local_bg_val * 2.0):  
                real_cis_match = True
                
            random.seed(int(42 + bin_1))  
            possible_mock_chroms = [c for c in all_chroms if c != chrom_1]
            mock_chrom = random.choice(possible_mock_chroms)
            
            trans_matrix_mock = matrix_cache[(chrom_1, mock_chrom)]
            mock_chrom_len = clr.chromsizes[mock_chrom] // clr.binsize
            mock_b = random.randint(0, mock_chrom_len - 1)
            
            c_min_m = max(0, mock_b - w_bins)
            c_max_m = min(trans_matrix_mock.shape[1], mock_b + w_bins + 1)
            r_max_m = min(trans_matrix_mock.shape[0], r_max)
            
            mock_cis_contact = np.nanmax(trans_matrix_mock[r_min:r_max_m, c_min_m:c_max_m]) if trans_matrix_mock[r_min:r_max_m, c_min_m:c_max_m].size > 0 else 0
            max_mock_cis_contact = mock_cis_contact
            if mock_cis_contact > TRANS_THRESHOLD:
                mock_cis_match = True

    if real_cis_match: real_cis_co += 1
    else: real_cis_ind += 1
    if mock_cis_match: mock_cis_co += 1
    else: mock_cis_ind += 1

    # --- PART B: TRANS-CHROMOSOMAL PHYSICAL CONTACT CHECK ---
    real_trans_match = False
    mock_trans_match = False
    max_real_trans_signal = 0.0
    max_mock_trans_signal = 0.0
    
    for ich_chrom, ich_b in real_ich_coordinates:
        if ich_chrom == chrom_1: continue
        
        try:
            trans_matrix = matrix_cache[(chrom_1, ich_chrom)]
            r_min_t = max(0, bin_1 - w_bins)
            r_max_t = min(trans_matrix.shape[0], bin_1 + w_bins + 1)
            
            c_min_r = max(0, ich_b - w_bins)
            c_max_r = min(trans_matrix.shape[1], ich_b + w_bins + 1)
            real_box_val = np.nanmax(trans_matrix[r_min_t:r_max_t, c_min_r:c_max_r]) if trans_matrix[r_min_t:r_max_t, c_min_r:c_max_r].size > 0 else 0
            if real_box_val > max_real_trans_signal: max_real_trans_signal = real_box_val
            if real_box_val > TRANS_THRESHOLD: real_trans_match = True
                
            chrom_len_bins = clr.chromsizes[ich_chrom] // clr.binsize
            random.seed(int(24 + bin_1))
            mock_b_t = random.randint(0, chrom_len_bins - 1)
            c_min_m = max(0, mock_b_t - w_bins)
            c_max_m = min(trans_matrix.shape[1], mock_b_t + w_bins + 1)
            mock_box_val = np.nanmax(trans_matrix[r_min_t:r_max_t, c_min_m:c_max_m]) if trans_matrix[r_min_t:r_max_t, c_min_m:c_max_m].size > 0 else 0
            if mock_box_val > max_mock_trans_signal: max_mock_trans_signal = mock_box_val
            if mock_box_val > TRANS_THRESHOLD: mock_trans_match = True
        except Exception: continue

    if real_trans_match: real_trans_co += 1
    else: real_trans_ind += 1
    if mock_trans_match: mock_trans_co += 1
    else: mock_trans_ind += 1

    detailed_rows.append({
        "stripe_id": stripe['stripe_id'], "chrom": chrom_1,
        "anchor_1_start": stripe['start_1'], "anchor_1_end": stripe['end_1'],
        "anchor_2_start": stripe['start_2'], "anchor_2_end": stripe['end_2'],
        "real_cis_max_contact": round(float(max_real_cis_contact), 4),
        "mock_cis_max_contact": round(float(max_mock_cis_contact), 4),
        "real_cis_match_flag": int(real_cis_match), "mock_cis_match_flag": int(mock_cis_match),
        "real_trans_max_contact": round(float(max_real_trans_signal), 4),
        "mock_trans_max_contact": round(float(max_mock_trans_signal), 4),
        "real_trans_match_flag": int(real_trans_match), "mock_trans_match_flag": int(mock_trans_match)
    })

# ==========================================
# 6. EXPORT SPREADSHEET MATRIX
# ==========================================
df_export = pd.DataFrame(detailed_rows)
output_csv_path = "stripepy_spatial_contact_matrix.csv"
df_export.to_csv(output_csv_path, index=False)
print(f"\n[+] SUCCESS: Row-by-row data values cleanly saved to '{output_csv_path}'")

# ==========================================
# 7. LAB REPORT GENERATION
# ==========================================
print("\n" + "="*65)
print(f"  UNIFIED SPATIAL CONTACT PERMUTATION REPORT ({os.path.basename(clr.filename)})")
print("="*65)

total_cis = real_cis_co + real_cis_ind
_, cis_p_value = fisher_exact([[real_cis_co, real_cis_ind], [mock_cis_co, mock_cis_ind]])
print("[PART A: CIS-CHROMOSOMAL (3D SPATIAL LOOP CONTACT)]")
print(f"  Real Dataset Contact (True Cis-Hubs) : {real_cis_co} / {total_cis} stripes ({real_cis_co/total_cis*100:.2f}%)")
print(f"  Mock Control Contact (Random Regions): {mock_cis_co} / {total_cis} stripes ({mock_cis_co/total_cis*100:.2f}%)")
print(f"  --> Repaired Fisher's Exact p-value: {cis_p_value:.8e}")

total_trans = real_trans_co + real_trans_ind
_, trans_p_value = fisher_exact([[real_trans_co, real_trans_ind], [mock_trans_co, mock_trans_ind]])
print("\n[PART B: TRANS-CHROMOSOMAL (CROSS-CHROMOSOME MATRIX SIGNAL)]")
print(f"  Real Dataset Overlap (True ICH Hubs) : {real_trans_co} / {total_trans} stripes ({real_trans_co/total_trans*100:.2f}%)")
print(f"  Mock Control Overlap (Random Regions): {mock_trans_co} / {total_trans} stripes ({mock_trans_co/total_trans*100:.2f}%)")
print(f"  --> Repaired Fisher's Exact p-value: {trans_p_value:.8e}")
print("="*65 + "\n")
