# CausalReversal

Code, manuscript sources and numerical results for the paper

**Causal Analysis of Learning Reversal under Selective Verification in Skin Cancer Classification**
Quang Toan Dao and Viet Anh Nguyen, Institute of Information Technology, Vietnam Academy of Science and Technology.

## Layout

| Path | Contents |
| --- | --- |
| `Code/` | Analysis scripts `vr*.py`, their drivers `run_*.sh` and `supervise_*.sh`, the shared modules (`sv_common.py`, `vl_common.py`, `vl_models.py`) and the scripts that build the frozen inputs (`vl0_embed.py`, `vl1_identification.py`, `vl3_learning.py`, `sv2_bracket.py`) |
| `Result/` | JSON output of every script, including per-replicate bootstrap files in `vr19/`, `vr24/`, `vr30/`, `vr36/`, `vr39/`, `vr46/`, `vr51/`, `vr55/`, `vr59/` and `vr61/`, and the frozen patient split `vl_split.json` |
| `paper/` | Manuscript and supplement sources (`paper_src.md`, `supplementary_src.md`), the builders that fill in every number from the JSON files, the built `paper.md` and `supplementary.md`, and the figures |
| `analysis_lock.md` | Analysis lock: primary, secondary and exploratory outcomes and the claims allowed for each |

The last table of Supplementary Section S8 maps every table, figure and number in the paper to the script and output that produce it. Section S8 also gives the command chain that regenerates Table 1 from the data, including the three original fits (`--start -3 --end 0`).

## Data

The two data sets are public and are not redistributed here.

* ISIC-2024 (SLICE-3D), from the ISIC Archive. Place `train-metadata.csv` and the image file under `data_ISIC2024/`.
* PAD-UFES-20, from Mendeley Data.

Place both under `data/` at the repository root, or set `CAUSALREVERSAL_DATA` to the folder that holds them:

```bash
export CAUSALREVERSAL_DATA=/path/to/data
```

Model checkpoints, image embeddings (`Result/embeddings/`) and cached nuisance arrays (`Result/vl_nuisance*.npz`) are not included because of their size. `vl0_embed.py`, `vl1_identification.py` and `vl3_learning.py` recreate them. The image features use ResNet-50 with torchvision weights `IMAGENET1K_V2`, pinned in `vl0_embed.py` and recorded in each embedding file; a reused file with other weights stops the script. `Code/vr52_embed_provenance.py` checks that the stored embeddings match these weights (`Result/vr52_embed_provenance.json`).

```bash
cd Code
python3 vl0_embed.py --datasets isic2024   # ISIC-2024 only: every main analysis
python3 vl0_embed.py --datasets padufes    # PAD-UFES-20: Section IV-E
```

Keep `Result/vl_split.json` unchanged: rebuilding the split without retraining every model breaks the patient-disjoint property.

## Rebuilding the manuscript from the stored results

No training is needed for this step, and it needs only Python and NumPy. It rebuilds every table of the paper and the supplement, including all columns of Table 1.

```bash
cd paper
python3 build_supplementary.py
python3 build_paper.py
python3 check_split.py paper.md supplementary.md
```

Table 1 is read from `Result/vr43_three_seed_primary.json`, `vr47_counts_audit.json`, `vr60_stored_checks.json`, `vr61_export_rule.json` and `vr63_stored_checks.json`. Table 2 is read from `Result/vr30_q_bootstrap.json`, `vr38_logit_tail.json` and `vr59_image_bounds.json`. `paper/paper_numbers.py` holds both table builders and asserts the qualitative statements of the text against the same files.

## Rerunning the analyses

```bash
pip install -r requirements-lock.txt   # exact versions of the reported runs; requirements.txt lists the minimum versions
cd Code
python3 -m pytest -q test_reversal_theory.py
```

The reported results were produced with Python 3.13.9, PyTorch 2.10.0 (CUDA 12.8), torchvision 0.25.0, scikit-learn 1.7.2, NumPy 2.3.5 and SciPy 1.18.0 on one NVIDIA A100 GPU. From a clean copy of this repository and the ISIC-2024 archive, `vl0_embed.py --datasets isic2024` followed by `vr50_logit_clip.py` reproduces the point estimates of Δ_M0 and Δ_M2 for all five concepts in both families, including those of Table 1, to within 10⁻⁶ (`Result/vr54_scope_checks.json`, key `clean_rebuild_points`).

Each script writes its JSON to `Result/`. The long bootstrap runs are split into ranges that can run in parallel and resume where they stopped; the `run_*.sh` drivers show the ranges used. The primary three-seed bootstrap of Table 1 needs `vr19_primary_bootstrap.py` and `vr39_seed_variance.py` over replicates 0 to 4,999, followed by `vr43_three_seed_primary.py`. The labels of Table 1 with all splits resampled need `vr30_q_bootstrap.py` (`--start -3 --end 1000` for each family, then `--summarize`) and then `vr47_counts_audit.py` for the full release, and the `vr61` chain below for lesions of at least 2.5 mm. The image-feature disease bounds of Table 2 come from `supervise_vr59.sh`, then `vr59_image_bounds.py point` and `vr59_image_bounds.py summarize`. The refits on lesions of at least 2.5 mm come from `vr61_export_rule.py counts`, `vr61_export_rule.py fixed` and `supervise_vr61.sh`, then `vr61_export_rule.py summarize`. `vr56_stored_checks.py`, `vr60_stored_checks.py`, `vr63_stored_checks.py`, `vr64_stored_checks.py`, `vr65_stored_checks.py`, `vr67_stored_checks.py` and `vr68_family_contrast.py` recompute, from stored outputs and cohort counts, the checks that need no refit. `vr68_family_contrast.py` reads `Result/vr68_family_replicates.csv`, one line per replicate, comparison, scale and concept with the observed effect and the offset of each family, and no lesion-level data. Its option `--replicates` collects that file from the replicate outputs of `vr22_pointwise_bridge.py` (not distributed), `vr46_dose_fixed_val.py` and `vr55_checks.py`. `vr66_source_counts.py` adds the count benchmark for the change in the source of training negatives; its option `--fit` refits only the pool propensity, one family, arm and seed per call. A GPU is used for the learners when one is available.

## License

MIT, see `LICENSE`.
