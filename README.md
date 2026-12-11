# 3D-ICH-loop-analysis

Scripts for testing how chromatin loops and stripes relate to ICH hubs, using Hi-C contact maps and Chrom3D 3D genome models.

## Scripts

| Script | Input | What it does | Output |
|---|---|---|---|
| `scripts/ich_equilibrium_distances.py` | Chrom3D `.cmm` models, ICH `.bed`, loops `.bedpe` | Uses the last 200 converged models to measure ICH-to-ICH distances, cis loop anchor-to-anchor distances, and loop anchor distances to the same-chromosome ICH vs. the nearest other-chromosome ICH. Compares each to random-bead controls (Wilcoxon). | 3 CSVs: ICH pair distances, loop/ICH distances, per-model ICH clustering |
| `scripts/ich_loop_first_appearance_timing.py` | Chrom3D `.cmm` trajectory, ICH `.bed`, loops `.bedpe` | Walks the simulation frames in order and records, for each loop, the first step the loop closes and the first step an anchor docks at its ICH. Classifies order (ICH first / loop first / simultaneous) and tests it with Wilcoxon. | `chrom3d_first_appearance_timing.csv` |
| `scripts/ich_stripe.py` | Hi-C `.cool`, stripes `.bedpe`, ICH `.bed` | For each stripe anchor, checks Hi-C contact with ICH hubs in cis (vs. local background) and in trans (vs. a genome-wide noise threshold), each against shuffled mock hubs (Fisher's exact test). | `stripepy_spatial_contact_matrix.csv` |

## Expected folder layout

Paths are set at the top of each script. By default they expect:

```
3D_model/<sample>_1000_cmm_files/*.cmm
bedgraphs/aligned_dots_WT.bed
bedgraphs/Wildtype.bedpe
cool/WT_norm_scaled_clean.cool
stripes/wt_stripes_cf7.bedpe
```

Data files are not stored in this repo (see `.gitignore`).

## Key parameters

- `BEAD_RADIUS_MULTIPLIER` — contact cutoff = bead radius × this value (3.51 in the equilibrium script, 3.5 in the timing script)
- `NUCLEAR_RADIUS_NM` — converts model units to nm (1000 nm)
- `CONVERGED_WINDOW` — number of final models averaged (200)
- `ICH_WINDOW` — search window around stripe/ICH bins in the Hi-C script (20 kb)
- `TRANS_ENRICHMENT_FACTOR` — trans contact threshold over baseline noise (1.2×)

To switch samples (e.g. WT vs. DAC4 knockout), change the `CMM_FOLDER` / `.cool` path and output file names at the top of each script.

## Install and run

```bash
pip install -r requirements.txt
python scripts/ich_equilibrium_distances.py
python scripts/ich_loop_first_appearance_timing.py
python scripts/ich_stripe.py
```
