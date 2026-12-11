import os
import re
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

# ==========================================
# 1. SETUP PARAMETERS & PATHS
# ==========================================
CMM_FOLDER       = "./3D_model/dac4ab_1000_cmm_files/"
ICH_INPUT_FILE   = "./bedgraphs/aligned_dots_WT.bed"
LOOPS_INPUT_FILE = "./bedgraphs/Wildtype.bedpe"

BEAD_RADIUS_MULTIPLIER = 3.5
OUTPUT_TIMING_CSV = "./3D_model/ich_loop_dac4ab/chrom3d_first_appearance_timing.csv"

# ==========================================
# 2. SORT TRAJECTORY FILES CHRONOLOGICALLY
# ==========================================
cmm_files = sorted(
    [f for f in os.listdir(CMM_FOLDER) if f.endswith('.cmm')],
    key=lambda x: int(re.findall(r'(\d+)', x)[-1]) if re.findall(r'(\d+)', x) else 0
)
if not cmm_files:
    raise FileNotFoundError(f"No .cmm files found in {CMM_FOLDER}")

first_root = ET.parse(os.path.join(CMM_FOLDER, cmm_files[0])).getroot()
bead_radius = float(first_root.find('marker').get('radius'))
THRESHOLD = round(bead_radius * BEAD_RADIUS_MULTIPLIER, 4)

chrom_beads_map = {}
for m in first_root.findall('marker'):
    c = m.get('chrID')
    b_id = int(m.get('id'))
    s, e = map(int, m.get('beadID').split(':')[-1].split('-'))
    chrom_beads_map.setdefault(c, []).append((s, e, b_id))

def get_bead_id(chrom, pos):
    for s, e, b_id in chrom_beads_map.get(chrom, []):
        if s <= pos <= e:
            return b_id
    return None

# ==========================================
# 3. LOAD ICH HUBS & UNIQUE LOOP TARGETS
# ==========================================
ich_by_chrom = {}
with open(ICH_INPUT_FILE, 'r') as f:
    for line in f:
        if line.startswith(('#', 'track', 'browser')): continue
        parts = line.strip().split()
        if len(parts) < 2: continue
        c, pos = parts[0], int(parts[1])
        b_id = get_bead_id(c, pos)
        if b_id is not None:
            ich_by_chrom[c] = {'pos': pos, 'bead_id': b_id}

loop_targets = []
seen_pairs = set()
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
            if key not in seen_pairs:
                seen_pairs.add(key)
                loop_targets.append({
                    'chrom': c, 'pos_1': p1, 'pos_2': p2,
                    'id_l1': b1, 'id_l2': b2, 'id_ich': ich_by_chrom[c]['bead_id']
                })

# ==========================================
# 4. CACHE CHRONOLOGICAL TRAJECTORY FRAMES
# ==========================================
print(f"Loading {len(cmm_files)} sequential trajectory frames (Threshold = {THRESHOLD})...")
trajectory = []
for step_idx, fname in enumerate(cmm_files, 1):
    iter_match = re.findall(r'(\d+)', fname)
    iter_num = int(iter_match[-1]) if iter_match else step_idx
    root = ET.parse(os.path.join(CMM_FOLDER, fname)).getroot()
    coords = {
        int(m.get('id')): np.array([float(m.get('x')), float(m.get('y')), float(m.get('z'))])
        for m in root.findall('marker')
    }
    trajectory.append((step_idx, iter_num, coords))

# ==========================================
# 5. RECORD FIRST-APPEARANCE STEP PER LOCUS
# ==========================================
timing_rows = []
for t in loop_targets:
    l1, l2, ich = t['id_l1'], t['id_l2'], t['id_ich']
    first_loop_step, first_loop_iter = np.nan, np.nan
    first_ich_step, first_ich_iter   = np.nan, np.nan
    
    for step_idx, iter_num, cell in trajectory:
        if l1 not in cell or l2 not in cell or ich not in cell:
            continue
            
        # Check if loop anchors closed (< THRESHOLD)
        if np.isnan(first_loop_step):
            if np.linalg.norm(cell[l1] - cell[l2]) < THRESHOLD:
                first_loop_step, first_loop_iter = step_idx, iter_num
                
        # Check if either loop anchor docked at the ICH (< THRESHOLD)
        if np.isnan(first_ich_step):
            d_min_ich = min(np.linalg.norm(cell[l1] - cell[ich]), np.linalg.norm(cell[l2] - cell[ich]))
            if d_min_ich < THRESHOLD:
                first_ich_step, first_ich_iter = step_idx, iter_num
                
        if not np.isnan(first_loop_step) and not np.isnan(first_ich_step):
            break
            
    if not np.isnan(first_loop_step) and not np.isnan(first_ich_step):
        order = "ICH_First" if first_ich_step < first_loop_step else ("Loop_First" if first_loop_step < first_ich_step else "Simultaneous")
    elif not np.isnan(first_ich_step):
        order = "ICH_Only_Never_Closed"
    elif not np.isnan(first_loop_step):
        order = "Loop_Only_Never_Docked"
    else:
        order = "Neither_Formed"
        
    timing_rows.append({
        "chrom": t['chrom'], "loop_pos_1": t['pos_1'], "loop_pos_2": t['pos_2'],
        "first_ich_step": first_ich_step, "first_ich_iter": first_ich_iter,
        "first_loop_step": first_loop_step, "first_loop_iter": first_loop_iter,
        "step_lag_loop_minus_ich": first_loop_step - first_ich_step,
        "assembly_order": order
    })

df_timing = pd.DataFrame(timing_rows)
df_timing.to_csv(OUTPUT_TIMING_CSV, index=False)

# ==========================================
# 6. STATISTICAL SUMMARY
# ==========================================
both_formed = df_timing.dropna(subset=["first_ich_step", "first_loop_step"])
_, p_val_timing = wilcoxon(both_formed["first_ich_step"], both_formed["first_loop_step"])

print("\n" + "="*66)
print("       CHROM3D TRAJECTORY FIRST-APPEARANCE ORDER REPORT")
print("="*66)
print(df_timing["assembly_order"].value_counts().to_string())
print("-" * 66)
print(f"  Loci Forming Both Structures      : {len(both_formed)} / {len(df_timing)}")
print(f"  Median First ICH Docking Step     : Model #{both_formed['first_ich_step'].median():.0f} (Iter {both_formed['first_ich_iter'].median():.0f})")
print(f"  Median First Loop Closure Step    : Model #{both_formed['first_loop_step'].median():.0f} (Iter {both_formed['first_loop_iter'].median():.0f})")
print(f"  Wilcoxon Temporal Order p-value   : {p_val_timing:.8e}")
print("="*66)
print(f"[+] Saved chronological timing table to: {OUTPUT_TIMING_CSV}\n")
