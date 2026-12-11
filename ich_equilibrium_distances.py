import os
import re
import itertools
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

# ==========================================
# 1. SETUP PARAMETERS & PATHS
# ==========================================
CMM_FOLDER       = "./3D_model/dac4ko_1000_cmm_files/"
ICH_INPUT_FILE   = "./bedgraphs/aligned_dots_WT.bed"
LOOPS_INPUT_FILE = "./bedgraphs/Wildtype.bedpe"

NUCLEAR_RADIUS_NM      = 1000.0  # Physical nuclear radius in nm (1000 nm = 2.0 um diameter)
BEAD_RADIUS_MULTIPLIER = 3.51 #5.263157894736842     # Contact cutoff multiplier
CONVERGED_WINDOW       = 200     # Number of final equilibrated models to average

# ==========================================
# 2. LOAD & SORT CONVERGED .CMM MODELS
# ==========================================
# Sort by the LAST number in the filename (the iteration step) so final models are at the end
cmm_files = sorted(
    [f for f in os.listdir(CMM_FOLDER) if f.endswith('.cmm')],
    key=lambda x: int(re.findall(r'(\d+)', x)[-1]) if re.findall(r'(\d+)', x) else 0
)

if not cmm_files:
    raise FileNotFoundError(f"No .cmm files found in {CMM_FOLDER}")

eq_files = cmm_files[-CONVERGED_WINDOW:]
first_root = ET.parse(os.path.join(CMM_FOLDER, eq_files[-1])).getroot()

bead_radius = float(first_root.find('marker').get('radius'))
THRESHOLD = round(bead_radius * BEAD_RADIUS_MULTIPLIER, 4)
print(f"[+] Using final {len(eq_files)} converged models (Final model: {eq_files[-1]})")
print(f"[+] Bead Radius: {bead_radius:.5f} ({bead_radius * NUCLEAR_RADIUS_NM:.1f} nm) | Contact Cutoff: {THRESHOLD} ({THRESHOLD * NUCLEAR_RADIUS_NM:.1f} nm)")

# Build fast genomic-to-bead lookup tables
chrom_beads_map = {}
chrom_bead_pool = {}
for m in first_root.findall('marker'):
    c = m.get('chrID')
    b_id = int(m.get('id'))
    s, e = map(int, m.get('beadID').split(':')[-1].split('-'))
    chrom_beads_map.setdefault(c, []).append((s, e, b_id))
    chrom_bead_pool.setdefault(c, []).append(b_id)

def get_bead_id(chrom, pos):
    for s, e, b_id in chrom_beads_map.get(chrom, []):
        if s <= pos <= e:
            return b_id
    return None

# ==========================================
# 3. MAP ICH HUBS & DEDUPLICATED LOOPS
# ==========================================
ich_targets = []
ich_by_chrom = {}
with open(ICH_INPUT_FILE, 'r') as f:
    for line in f:
        if line.startswith(('#', 'track', 'browser')): continue
        parts = line.strip().split()
        if len(parts) < 2: continue
        c, pos = parts[0], int(parts[1])
        b_id = get_bead_id(c, pos)
        if b_id is not None:
            ich_targets.append({'chrom': c, 'pos': pos, 'bead_id': b_id})
            ich_by_chrom[c] = {'pos': pos, 'bead_id': b_id}

loop_targets = []
seen_bead_pairs = set()
with open(LOOPS_INPUT_FILE, 'r') as f:
    for line in f:
        if line.startswith(('#', 'track', 'chrom1')): continue
        parts = line.strip().split()
        if len(parts) < 6: continue
        c = parts[0]
        p1, p2 = int(parts[1]), int(parts[4])
        b1, b2 = get_bead_id(c, p1), get_bead_id(c, p2)
        if b1 is not None and b2 is not None and c in ich_by_chrom:
            key = (c, min(b1, b2), max(b1, b2))
            if key not in seen_bead_pairs:
                seen_bead_pairs.add(key)
                loop_targets.append({
                    'chrom': c, 'pos_1': p1, 'pos_2': p2,
                    'id_l1': b1, 'id_l2': b2,
                    'ich_pos': ich_by_chrom[c]['pos'], 'id_ich': ich_by_chrom[c]['bead_id']
                })

print(f"[+] Mapped {len(ich_targets)} ICH Hubs and {len(loop_targets)} Unique Loop Targets.")

# ==========================================
# 4. CACHE EQUILIBRIUM MODEL COORDINATES
# ==========================================
eq_coords = []
for fname in eq_files:
    root = ET.parse(os.path.join(CMM_FOLDER, fname)).getroot()
    eq_coords.append({
        int(m.get('id')): np.array([float(m.get('x')), float(m.get('y')), float(m.get('z'))])
        for m in root.findall('marker')
    })
final_cell = eq_coords[-1]  # Single final converged structure

# ==========================================
# 5. PART A: ICH-TO-ICH & PER-MODEL CLUSTERING
# ==========================================
np.random.seed(42)
real_ich_ids = [x['bead_id'] for x in ich_targets]
per_model_rows = []

for idx, cell in enumerate(eq_coords, 1):
    present = [b for b in real_ich_ids if b in cell]
    mat = np.array([cell[b] for b in present])
    dmat = np.sqrt(np.sum((mat[:, None, :] - mat[None, :, :]) ** 2, axis=-1))
    upper = dmat[np.triu_indices(len(present), k=1)]
    touching_mat = (dmat < THRESHOLD) & (dmat > 0)
    active_hubs = int(np.sum(np.any(touching_mat, axis=1)))
    per_model_rows.append({
        "model_file": eq_files[idx - 1],
        "touching_ich_pairs": int(np.sum(upper < THRESHOLD)),
        "active_ich_hubs_clustered": active_hubs,
        "has_any_ich_contact": int(np.sum(upper < THRESHOLD) >= 1),
        "has_3plus_ich_cluster": int(active_hubs >= 3)
    })

ich_pair_rows = []
for a, b in itertools.combinations(ich_targets, 2):
    id_a, id_b = a['bead_id'], b['bead_id']
    dists = np.array([np.linalg.norm(c[id_a] - c[id_b]) for c in eq_coords if id_a in c and id_b in c])
    final_d = float(np.linalg.norm(final_cell[id_a] - final_cell[id_b]))
    
    mock_d = []
    for _ in range(10):
        ra, rb = np.random.choice(chrom_bead_pool[a['chrom']]), np.random.choice(chrom_bead_pool[b['chrom']])
        mock_d.append(np.mean([np.linalg.norm(c[ra] - c[rb]) for c in eq_coords]))
        
    ich_pair_rows.append({
        "ich_1_chrom": a['chrom'], "ich_2_chrom": b['chrom'],
        "final_model_dist": round(final_d, 4),
        "final_model_dist_nm": round(final_d * NUCLEAR_RADIUS_NM, 1),
        "eq_mean_dist": round(float(np.mean(dists)), 4),
        "eq_std_dist": round(float(np.std(dists)), 4),
        "eq_mean_dist_nm": round(float(np.mean(dists)) * NUCLEAR_RADIUS_NM, 1),
        "mock_random_dist_nm": round(float(np.mean(mock_d)) * NUCLEAR_RADIUS_NM, 1),
        "eq_contact_freq_pct": round(float(np.mean(dists < THRESHOLD)) * 100, 2)
    })

# ==========================================
# 6. PART B: CIS LOOP-TO-LOOP & CIS/TRANS LOOP-TO-ICH DISTANCES
# ==========================================
loop_dist_rows = []
for t in loop_targets:
    c_name = t['chrom']
    l1, l2, cis_ich = t['id_l1'], t['id_l2'], t['id_ich']
    
    # Gather all trans-ICH bead IDs (located on different chromosomes)
    trans_ich_ids = [x['bead_id'] for x in ich_targets if x['chrom'] != c_name]
    
    # 1. Cis Loop Anchor-to-Anchor Distance (Same Chromosome)
    d_loop = np.array([np.linalg.norm(c[l1] - c[l2]) for c in eq_coords])
    closed_d_loop = d_loop[d_loop < THRESHOLD]
    mean_closed_nm = round(float(np.mean(closed_d_loop)) * NUCLEAR_RADIUS_NM, 1) if len(closed_d_loop) > 0 else np.nan
    median_loop_nm = round(float(np.median(d_loop)) * NUCLEAR_RADIUS_NM, 1)
    
    f_loop = float(np.linalg.norm(final_cell[l1] - final_cell[l2]))
    
    # 2. Cis Loop Anchor-to-ICH Distance (Same Chromosome ICH)
    d_a1_cis_ich = np.array([np.linalg.norm(c[l1] - c[cis_ich]) for c in eq_coords])
    d_a2_cis_ich = np.array([np.linalg.norm(c[l2] - c[cis_ich]) for c in eq_coords])
    d_min_cis_ich = np.minimum(d_a1_cis_ich, d_a2_cis_ich)
    
    f_min_cis_ich = min(
        float(np.linalg.norm(final_cell[l1] - final_cell[cis_ich])),
        float(np.linalg.norm(final_cell[l2] - final_cell[cis_ich]))
    )
    
    # 3. Trans Loop Anchor-to-Nearest-ICH Distance (Different Chromosome ICH)
    d_min_trans_ich = []
    for c in eq_coords:
        trans_dists = [
            min(np.linalg.norm(c[l1] - c[t_id]), np.linalg.norm(c[l2] - c[t_id]))
            for t_id in trans_ich_ids if t_id in c
        ]
        if trans_dists:
            d_min_trans_ich.append(min(trans_dists))
    d_min_trans_ich = np.array(d_min_trans_ich)
    
    f_min_trans_ich = min([
        min(np.linalg.norm(final_cell[l1] - final_cell[t_id]), np.linalg.norm(final_cell[l2] - final_cell[t_id]))
        for t_id in trans_ich_ids if t_id in final_cell
    ])
    
    # 4. Random Intra-Chromosomal Control (Same Chromosome)
    pool = [b for b in chrom_bead_pool[c_name] if b not in (l1, l2, cis_ich)]
    mock_cis_d = []
    for rb in np.random.choice(pool, size=min(10, len(pool)), replace=False):
        md1 = np.array([np.linalg.norm(c[l1] - c[rb]) for c in eq_coords])
        md2 = np.array([np.linalg.norm(c[l2] - c[rb]) for c in eq_coords])
        mock_cis_d.append(np.mean(np.minimum(md1, md2)))
        
    loop_dist_rows.append({
        "chrom": c_name, "loop_pos_1": t['pos_1'], "loop_pos_2": t['pos_2'], "cis_ich_pos": t['ich_pos'],
        "final_cis_loop_to_loop_nm": round(f_loop * NUCLEAR_RADIUS_NM, 1),
        "eq_mean_cis_loop_to_loop_nm": round(float(np.mean(d_loop)) * NUCLEAR_RADIUS_NM, 1),
        "eq_median_cis_loop_to_loop_nm": median_loop_nm,
        "eq_closed_only_cis_loop_nm": mean_closed_nm,
        "final_cis_anchor_to_ich_nm": round(f_min_cis_ich * NUCLEAR_RADIUS_NM, 1),
        "eq_mean_cis_anchor_to_ich_nm": round(float(np.mean(d_min_cis_ich)) * NUCLEAR_RADIUS_NM, 1),
        "mock_random_cis_anchor_to_ich_nm": round(float(np.mean(mock_cis_d)) * NUCLEAR_RADIUS_NM, 1),
        "final_nearest_trans_ich_nm": round(f_min_trans_ich * NUCLEAR_RADIUS_NM, 1),
        "eq_mean_nearest_trans_ich_nm": round(float(np.mean(d_min_trans_ich)) * NUCLEAR_RADIUS_NM, 1)
    })

# ==========================================
# 7. EXPORT CSVS & PRINT EQUILIBRIUM REPORT
# ==========================================
df_ich = pd.DataFrame(ich_pair_rows)
df_loops = pd.DataFrame(loop_dist_rows)
df_models = pd.DataFrame(per_model_rows)

df_ich.to_csv("./3D_model/chrom3d_eq_ich_to_ich_distances_dac4ko.csv", index=False)
df_loops.to_csv("./3D_model/chrom3d_eq_cis_trans_loop_ich_distances_dac4ko.csv", index=False)
df_models.to_csv("./3D_model/chrom3d_eq_per_model_ich_assembly_dac4ko.csv", index=False)

_, p_ich = wilcoxon(df_ich['eq_mean_dist_nm'], df_ich['mock_random_dist_nm'])
_, p_cis_loop_ich = wilcoxon(df_loops['eq_mean_cis_anchor_to_ich_nm'], df_loops['mock_random_cis_anchor_to_ich_nm'])
_, p_cis_vs_trans = wilcoxon(df_loops['eq_mean_cis_anchor_to_ich_nm'], df_loops['eq_mean_nearest_trans_ich_nm'])

print("\n" + "="*68)
print(f"   EQUILIBRIUM CIS vs. TRANS 3D DISTANCE REPORT (LAST {len(eq_files)} MODELS)")
print("="*68)
print("[1. TRANS ICH-TO-ICH INTER-CHROMOSOMAL DISTANCES]")
print(f"  Final Model Mean ICH-to-ICH        : {df_ich['final_model_dist_nm'].mean():.1f} nm")
print(f"  Converged Plateau Mean ICH-to-ICH  : {df_ich['eq_mean_dist_nm'].mean():.1f} nm")
print(f"  Random Control Mean Distance       : {df_ich['mock_random_dist_nm'].mean():.1f} nm (Wilcoxon p = {p_ich:.4e})")
print("-" * 68)
print("[2. CIS LOOP ANCHOR-TO-ANCHOR DISTANCES (SAME CHROMOSOME)]")
print(f"  Final Model Cis Loop-to-Loop       : {df_loops['final_cis_loop_to_loop_nm'].mean():.1f} nm")
print(f"  Converged Mean Cis Loop-to-Loop    : {df_loops['eq_mean_cis_loop_to_loop_nm'].mean():.1f} nm (Median: {df_loops['eq_median_cis_loop_to_loop_nm'].mean():.1f} nm)")
print(f"  Closed-Only Cis Loop (<99.8 nm)    : {df_loops['eq_closed_only_cis_loop_nm'].mean():.1f} nm")
print("-" * 68)
print("[3. CIS vs. TRANS LOOP ANCHOR-TO-ICH DISTANCES]")
print(f"  Cis Anchor-to-Same-Chrom ICH       : {df_loops['eq_mean_cis_anchor_to_ich_nm'].mean():.1f} nm (Final: {df_loops['final_cis_anchor_to_ich_nm'].mean():.1f} nm)")
print(f"  Random Same-Chrom Control          : {df_loops['mock_random_cis_anchor_to_ich_nm'].mean():.1f} nm (Wilcoxon p = {p_cis_loop_ich:.4e})")
print(f"  Trans Anchor-to-Nearest-Other ICH  : {df_loops['eq_mean_nearest_trans_ich_nm'].mean():.1f} nm (Cis vs. Trans p = {p_cis_vs_trans:.4e})")
print("="*68)
print("[+] Saved 'chrom3d_eq_cis_trans_loop_ich_distances.csv' successfully.")
