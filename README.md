# ASD_ThaCor_sensory
Neuroimaging and behavioral analysis scripts for the article:

> Ta-Cheng Lin, Tsung-Ren Huang, Min Liu, Li-Ying Fan, Susan Shur-Fen Gau, Yi-Ling Chien (2027).
> **Explore the sexual dimorphism in thalamocortical connectivity linked to auditory sensory
> features and social difficulties in autistic adults.**
> *Psychiatry Research: Neuroimaging*, 365, 112408.
> https://doi.org/10.1016/j.pscychresns.2026.112408
> ([ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/S0925492726002738))
>
> Correspondence: Yi-Ling Chien, MD, PhD (ylchien71@ntu.edu.tw), Department of Psychiatry,
> National Taiwan University Hospital and College of Medicine, Taipei, Taiwan.

If you use this code, please cite the article above.

```bibtex
@article{Lin2027ThalamocorticalASD,
  author  = {Lin, Ta-Cheng and Huang, Tsung-Ren and Liu, Min and Fan, Li-Ying and
             Gau, Susan Shur-Fen and Chien, Yi-Ling},
  title   = {Explore the sexual dimorphism in thalamocortical connectivity linked to auditory
             sensory features and social difficulties in autistic adults},
  journal = {Psychiatry Research: Neuroimaging},
  volume  = {365},
  pages   = {112408},
  year    = {2027},
  doi     = {10.1016/j.pscychresns.2026.112408}
}
```

This repository documents exactly how the published results were produced. It is a read-only
mirror of the analysis scripts. Please read the [Reproducibility notes](#reproducibility-notes)
before you try to run anything.

---

## Study in brief

The study used resting-state fMRI seed-based functional connectivity (FC) between the bilateral
thalamus and sensory-regulating cortical ROIs (auditory, somatosensory, visual, gustatory). It
tested for diagnosis, sex, and diagnosis × sex effects in autistic adults.

Two samples:

| Sample | N | Description |
|---|---|---|
| **NTUH cohort** (primary) | 96 (47 ASD / 49 non-autistic controls; all Asian) | Recruited at the Adult Autism Clinic, National Taiwan University Hospital. Single Siemens MAGNETOM Prisma 3T scanner. |
| **ABIDE combined sample** (corroboration) | 189 (103 ASD / 86 NAC; 65 female) | NTUH cohort combined with adults from ABIDE I & II, assembled by propensity-score matching. It includes the NTUH cohort, so it is not an independent replication. |

Headline findings reproduced by this code:

- Thalamus–superior temporal gyrus (STG) hyperconnectivity in ASD.
- A group × sex interaction, with the hyperconnectivity confined to females in the
  sex-stratified analyses.
- Female-specific brain–behaviour associations with AASP auditory and SRS Social Communication
  scores.
- An exploratory mediation in which auditory sensory features link FC to social communication
  difficulties.

## Repository contents

```
.
└── code/
    ├── ABIDE/              ABIDE arm + the combined ABIDE+NTUH models
    │   ├── S1_ABIDE_ASD_preprocess_multisite.m
    │   ├── S2_ABIDE_motion_profiles_report.m
    │   ├── S3_ABIDE_MatchIt_NTUH_skipIQ.R
    │   ├── S4_ABIDE_ThaCor_GLM_NTUH_loop_no_site.m
    │   └── rescue/         Re-run scripts for subjects that failed the main pass
    └── NTUH/               NTUH-only arm
        ├── S1_CYL_batch_denoising_analysis_loop_for_ASD.m
        ├── S2_CYL_FC_difference_GLM_fitlm.m
        ├── S3_CYL_FC_difference_GLM_fitlm_sex.m
        ├── S4_CYL_FC_difference_raw.m
        ├── S5_ForGraph_lm_FC.R
        ├── S6_ForGraph_lm_fsocom_auditory.R
        ├── S7_ForGraph_sim_AuM_lm_lavaan.R
        ├── sub_extract.m       FDR correction + heat-map helper
        ├── motion_analx.m      Motion QC
        └── outlier_summary.m   ART scrubbing summary
```

Scripts are prefixed `S1…S7` in the intended order of execution within each arm. The
`S`-numbering is a reading order, not a build system. Each script is run on its own.

---

## Pipeline and mapping to the article

### NTUH arm (primary analyses)

| Script | What it does | Article element |
|---|---|---|
| `NTUH/S1_CYL_batch_denoising_analysis_loop_for_ASD.m` | Spatial preprocessing was done beforehand in the CONN graphical interface with CONN's default MNI pipeline (realignment & unwarp, slice-timing correction, ART outlier detection, direct segmentation & normalisation, structural segmentation & normalisation, smoothing); the only change from the defaults was a 6-mm FWHM smoothing kernel. The steps and the resulting files are documented in the script header. The script itself runs CONN denoising + first-level ROI-to-ROI analysis per subject (band-pass 0.01–0.08 Hz; WM/CSF principal components, six realignment parameters, ART scrubbing regressors, rest-condition effects). | §2.4 *Image acquisition and preprocessing* |
| `NTUH/motion_analx.m`, `NTUH/outlier_summary.m` | Mean framewise displacement (rotations converted to mm on a 50-mm sphere) and scrubbed-frame proportions. These were used for the mean-FD exclusion (> 2 SD above the sample mean) and the < 10 % scrubbing check. | §2.1 *Participants*; §2.4 |
| `NTUH/S2_CYL_FC_difference_GLM_fitlm.m` | Whole-sample effect-coded GLM per ROI pair: `FC ~ Age + MeanFD + Sex + Group + Sex×Group` with Group = ±0.5 and Sex = ±0.5 (see [Statistical settings](#statistical-settings)). It exports β, the 95 % CI half-width and p for the group main effect, sex main effect and interaction, and also the female and male simple group effects as linear contrasts of the same model. Results cover thalamus × {auditory, somatosensory, visual, insular} ROI sets. | §2.5; Figure 2; Tables S3–S5 |
| `NTUH/S3_CYL_FC_difference_GLM_fitlm_sex.m` | Sex-stratified GLM within each sex: `FC ~ Age + MeanFD + Group`. | Figure 3; Tables S6–S7 |
| `NTUH/S4_CYL_FC_difference_raw.m` | Extracts raw (Fisher-z) FC values per subject per thalamus × sensory ROI pair. These values are the FC input to all brain–behaviour and mediation models (assembled into the R input sheet by hand; see [Manual steps](#manual-steps-not-scripted)). | Input to S5–S7 |
| `NTUH/S5_ForGraph_lm_FC.R` | Standardised linear regressions of FC on the AASP auditory subscore and the SRS Social Communication subscore, across subgroups (full / male / female / ASD / NAC / ASD×sex / NAC×sex). Covariates are age, mean FD, and sex in mixed-sex groups, and age and mean FD only within each sex. BH-FDR is applied within each subgroup and outcome across the same 11 thalamus–auditory pairs used in S7 (8 thalamus–STG + 3 thalamus–HG). The script also produces forest and scatter plots. | §2.6; Figures 4 and 5 |
| `NTUH/S6_ForGraph_lm_fsocom_auditory.R` | The direct AASP auditory → SRS Social Communication path, with the same subgroup and covariate scheme. | Figure 6 |
| `NTUH/S7_ForGraph_sim_AuM_lm_lavaan.R` | Simple mediation (Hayes Model 4) in the female subgroup: X = FC, M = AASP auditory, Y = SRS Social Communication. Paths `a`, `b`, `c'` and `c` are estimated by OLS with t-distribution CIs. The indirect effect uses `lavaan::sem(se = "bootstrap", bootstrap = 5000)` with percentile CIs. BH-FDR is applied to each of the four paths across the **11 thalamus–auditory pairs** that showed significant group effects (8 thalamus–STG pairs + right thalamus–HG L/R + left thalamus–HG R). | §2.7; Table 2 |

### ABIDE arm (corroboration in the combined sample)

| Script | What it does | Article element |
|---|---|---|
| `ABIDE/S1_ABIDE_ASD_preprocess_multisite.m` | Full CONN pipeline for ABIDE I/II subjects: setup + preprocessing (`default_mni`: realign → coregister → segment → normalise to 2 mm MNI → 6 mm FWHM smoothing), denoising (0.01–0.08 Hz), and first-level bivariate-correlation analysis. It contains a per-site parameter library (TR, TE, slice count, slice order, multiband factor) transcribed from each site's published protocol and applied individually during slice-timing correction and CONN project setup. | §2.4 (ABIDE paragraph) |
| `ABIDE/rescue/*.m` | Targeted re-runs for subjects that were missing or produced empty first-level output in the main pass (`ABIDE_OILH_preprocess_rescue.m`, `ABIDE_empty_analysis_rescue.m`, `ABIDE_IP_rerun.m`). Same pipeline, restricted subject lists. | — |
| `ABIDE/S2_ABIDE_motion_profiles_report.m` | Builds the motion/phenotype profile table (mean FD, scrubbed frames, scrub proportion, age, FIQ, site one-hot columns) that feeds the matching step. | Input to S3 |
| `ABIDE/S3_ABIDE_MatchIt_NTUH_skipIQ.R` | Propensity-score matching that constructs the ABIDE combined sample (`MatchIt`, `method = "nearest"`, `distance = "glm"`). See [Matching design](#matching-design) below. | §2.2; Supplementary *Selection of ABIDE combined sample*; Table S2 |
| `ABIDE/S4_ABIDE_ThaCor_GLM_NTUH_loop_no_site.m` | Re-runs the effect-coded GLM on the matched combined sample: group / sex / group×sex main effects and female / male simple effects from the full model, plus the sex-stratified models. It runs once for every matched profile file found and exports one Excel workbook per profile (`All` / `Female` / `Male` sheets, BH-FDR q values) and one heat map per contrast × modality. | §3.4; Figure S1; Tables S8–S10 |

### Matching design

Autistic females are scarce across ABIDE sites, so **all 40 female ASD participants are kept as
anchors** and every other cell is matched to them (`ABIDE/S3_…skipIQ.R`):

1. Female NAC matched 1:1 to female ASD.
2. Male ASD selected 3:1 against female ASD.
3. Male NAC selected 3:1 against female NAC.

Settings:

- Covariates `~ Age + MeanFD`
- Calipers of 3 years and 0.1 mm (unstandardised)
- `exact = ~ Site`
- `set.seed(123)`

The 3:1 ratio reflects the male:female proportion in the NTUH cohort. Full-scale IQ is
deliberately **not** a matching covariate, hence the `skipIQ` suffix. In the article (§2.5), IQ
differences are treated as intrinsic to the condition. Participants with FSIQ < 70, age < 18, or
high-motion flags are removed beforehand.

Resulting sample: 40 female ASD, 25 female NAC, 63 male ASD, 61 male NAC (N = 189; 82 from
ABIDE I, 40 from ABIDE II, 67 from NTUH).

The script writes `profile_ABIDE+fullNTUH_matched<suffix>.xlsx`, where the suffix encodes the
matching parameters as `_<covariate initials>_<age caliper>_<meanFD caliper>_<y|n exact site>`
(A = Age, F = FSIQ, M = MeanFD). The configuration above yields **`_AM_3_0.1_y`**. The profiles
used for analysis were given a `use_` prefix (`use_profile_ABIDE+fullNTUH_matched_AM_3_0.1_y.xlsx`)
and placed in `Processed_matched_files/`. `S4` globs these files and fits every profile it finds,
which is how sensitivity checks on the matching parameters were run.

### Manual steps (not scripted)

Three steps of the pipeline were done by hand and have no script in this repository:

1. **Demographic and clinical comparisons (Table 1, Table S1).** Group and sex-stratified
   comparisons of age, FSIQ, mean FD, SRS and AASP scores (t-tests; chi-squared test for sex
   distribution) were computed manually from the NTUH profile sheet.
2. **R input sheet for the brain–behaviour and mediation analyses.** The Fisher-z FC values
   exported by `NTUH/S4_CYL_FC_difference_raw.m` for the 11 thalamus–auditory pairs with
   significant group effects were combined by subject ID with age, mean FD, sex, the AASP
   auditory subscore and the SRS Social Communication subscore into
   `Combine_All_cleaned_0.01-0.08_drop_nosig_raw_AuTha.xlsx` (sheet `工作表1`), which is read by
   `S5`–`S7`. Expected columns: `ID`, `age`, `meanFD`, `gender(M1F0)`, `auditory`, `fso_com`,
   and one column per FC pair named `<thalamus ROI>*<cortical ROI>` as in CONN (e.g.
   `Default_atlas.Thalamus r*Default_atlas.aSTG r (Superior Temporal Gyrus, anterior division Right)`).
3. **Inputs to the ABIDE matching.** `profile_ABIDE+NTUH.xlsx`, read by `ABIDE/S3`, is the
   `ABIDE/S2` output with the NTUH participants added by hand (`Site = "NTUH"`). Participant selection
   for the combined sample is then done entirely by `ABIDE/S3`. For `ABIDE/S4`, the NTUH CONN
   first-level results sit in `ImageFiles/NTUH/batch_output/` under the same
   `[m|f][a|c]<ID>_session_1` folder names as the ABIDE subjects, and the matched profile is
   renamed with a `use_` prefix (see [Matching design](#matching-design)).

---

## Regions of interest

The thalamic seeds are the bilateral thalamus from the FSL Harvard–Oxford subcortical atlas
(CONN's built-in atlas). Cortical ROIs come from the Harvard–Oxford cortical atlas and CONN's
HCP ICA-derived networks, grouped by sensory modality in the analysis scripts:

| Modality | ROIs |
|---|---|
| Auditory | aSTG L/R, pSTG L/R, Heschl's gyrus L/R |
| Somatosensory | Postcentral gyrus, superior parietal lobule, anterior/posterior supramarginal gyrus, parietal operculum (L/R) |
| Visual | Occipital, medial and lateral visual networks |
| Gustatory | Insular cortex L/R |

ROI indices are recovered by matching names against the `names` field of each subject's CONN
`resultsROI_Subject001_Condition001.mat`, then relabelled to the short names used in the figures
and tables. The GLM scripts check that every ROI set is found and that the number of
indices matches the number of display names.

## Statistical settings

- FC values are bivariate correlations, Fisher z-transformed, taken from CONN first-level output.
- GLMs are fitted with MATLAB `fitlm`; 95 % confidence intervals come from `coefCI(model, 0.05)`.
  Simple effects are linear contrasts of the full model (estimate `L·β`, SE `sqrt(L·Cov·L')`,
  p from `coefTest`).
- Multiple comparisons use Benjamini–Hochberg FDR at **q = 0.05**. For the FC GLMs it is applied
  **within each sensory modality** (`sub_extract.m`). For the brain–behaviour and mediation
  analyses it is applied across the 11 thalamus–auditory pairs with significant group effects
  (the pairs listed in Table 2): within each subgroup and outcome for S5, and separately for
  the a, b, c′ and c paths for S7.
- Brain–behaviour models use z-standardised FC, age, mean FD and clinical scores, so the reported
  β are standardised coefficients. z-scores are computed on the full NTUH sample before
  subsetting, so that male and female estimates are on a common scale.
- Mediation uses 5,000 bootstrap resamples with percentile CIs. An indirect-effect CI that
  excludes zero is the criterion for significance; bootstrap CIs are not adjusted for multiple
  comparisons.
- Seeds: `set.seed(123)` in the matching script and `set.seed(42)` in the R analysis/plotting
  scripts. The MATLAB scripts are deterministic.

### Effect coding of sex and group

The FC GLMs use effect coding, as stated in the article (§2.5; Kraemer & Blasey, 2004):

| Variable | Coding in the GLM |
|---|---|
| Group | ASD = +0.5, NAC = −0.5 |
| Sex | Male = +0.5, Female = −0.5 |
| Group × Sex | product of the two |

```
FC = β0 + βgroup·Group + βsex·Sex + βgroup×sex·(Group × Sex) + βage·Age + βmeanFD·meanFD + ε
```

- **βgroup** is the ASD − NAC difference averaged over the two sexes (main effect), and
  βgroup > 0 means hyperconnectivity in ASD.
- **βsex** is the male − female difference averaged over the two diagnostic groups.
- **βgroup×sex** is (male ASD − male NAC) − (female ASD − female NAC). βgroup×sex < 0 means the
  ASD hyperconnectivity is attenuated in males relative to females.
- The female and male simple group effects are βgroup − ½βgroup×sex and βgroup + ½βgroup×sex.

The sex-stratified models (`NTUH/S3`, and the `Female` / `Male` sheets of `ABIDE/S4`) contain no
interaction term. Their group coefficient is therefore identical whether group is coded 0/1 or
±0.5.

## Variable coding in data files

The coding of group and sex **changes at the R → MATLAB boundary** (function
`recode_for_export()` in `ABIDE/S3_ABIDE_MatchIt_NTUH_skipIQ.R`). The GLM scripts
then convert the stored 0/1 values to ±0.5 internally.

| Stage | GROUP | Sex |
|---|---|---|
| Raw profile sheets and R scripts | 1 = ASD, 2 = Control | 1 = Male, 2 = Female |
| Exported `matched_all` sheet and NTUH `All_profile.xlsx` | 1 = ASD, 0 = Control | 1 = Male, 0 = Female |
| Inside the effect-coded GLMs | +0.5 = ASD, −0.5 = Control | +0.5 = Male, −0.5 = Female |

Subject folder names carry group and sex:

- **ABIDE arm**: `[m|f][a|c]<numeric ID>_session_<n>`, where `m`/`f` = male/female and `a`/`c` =
  ASD/control (e.g. `ma0050952_session_1`). `S4` takes the session listed in the profile's
  `Session` column, or the lowest session if that column is absent. It checks that the folder
  prefix agrees with the profile's Sex and GROUP.
- **NTUH arm**: CONN output folders `conn_1*` = control and `conn_2*` = ASD. Sex is read from a
  separate `gender_index.xlsx` (M = 1, F = 0). `NTUH/S2` checks that the profile's GROUP and Sex
  agree with the folder prefix and with `gender_index.xlsx` for every row.

---

## Software requirements

**MATLAB** (the Statistics and Machine Learning Toolbox is required for `fitlm` / `coefCI` /
`coefTest`), with **SPM12** ([RRID:SCR_002592](https://www.nitrc.org/projects/spm)) and the
**CONN toolbox** v21+ ([RRID:SCR_009550](https://www.conn-toolbox.org/)) on the path. CONN v21+
is recommended for native `.nii.gz` support; earlier versions need the ABIDE images decompressed
first.

**R 4.5.3**, with `MatchIt` 4.7.2 ([RRID:SCR_025618](https://CRAN.R-project.org/package=MatchIt)),
`lavaan` ([RRID:SCR_027663](https://cran.r-project.org/package=lavaan)), `readxl`, `openxlsx`,
`writexl`, `dplyr`, `tidyr`, `ggplot2` and `patchwork`.

`sub_extract.m` calls `fdr_BH`, a Benjamini–Hochberg implementation that must also be on the
MATLAB path. The ABIDE GLM scripts recompute the BH q values independently and stop if
they disagree with `sub_extract`.

## Data availability

No participant data are included in this repository.

- **NTUH cohort**: data supporting the findings are available on reasonable request from the
  corresponding author. Some data cannot be made public because of privacy and ethical
  restrictions.
- **ABIDE I / II**: publicly available from
  <https://fcon_1000.projects.nitrc.org/indi/abide/>, under those repositories' own terms.

Ethics: approved by the Research Ethics Committee of National Taiwan University Hospital
(REC no. 201903126RINA); conducted in accordance with the Declaration of Helsinki; written
informed consent obtained from all participants.

---

## Reproducibility notes

Please read these before judging whether the code is runnable. Several are deliberate properties
of the working environment rather than oversights.

1. **Paths are absolute and hardcoded** to the external volumes the analyses were run from
   (`/Volumes/Milk/CYL/ASD_ThaCor/…` for the ABIDE arm and `/Volumes/Sea/CYL/ASD_ThaCor/NTUH/…`
   for the NTUH arm; some NTUH scripts still point at `Milk`, and the R scripts read from a local
   `~/Desktop/CYL/…` copy). They are kept verbatim so that the provenance of every input and
   output file is visible. To run the pipeline elsewhere, edit the `dataDir` / `rootDir` /
   `data_file` / `out_dir` lines at the top of each script.

2. **Scripts are run interactively**: `.m` files from the MATLAB desktop and `.R` files from
   RStudio. This is why `S3_ABIDE_MatchIt_NTUH_skipIQ.R` opens with an unconditional
   `install.packages()`. There is no build, test or driver script, and none is implied.

3. **Preprocessing is long-running and cannot be resumed automatically.**
   `S1_ABIDE_ASD_preprocess_multisite.m` runs for hours to days per site, writes gigabytes of
   CONN output, and begins with `clear all` without resume logic. The `rescue/` scripts and the
   hand-edited restart indices (`start_from` in `ABIDE/S1`; `for subNum = 71:…` in `NTUH/S1`)
   exist for exactly that reason and record where the original runs were resumed.

4. **`sub_extract.m` exists in two signatures.** The copy in this repository
   (`NTUH/sub_extract.m`) takes 5 arguments and is called by `NTUH/S2` and `NTUH/S3`. A
   6-argument variant with a leading title argument lived next to the ABIDE scripts on the
   analysis volume and is not mirrored here. `ABIDE/S4` calls it
   through a wrapper (`call_sub_extract`) that works with either version. The FDR logic is the
   same in both.

5. **`S4` does not include site covariates** (the "no_site" variant), and its ROI matrices are
   cropped. NTUH CONN outputs are 171 × 172 (atlas + network ROIs + Yeo2011) and ABIDE outputs
   are 164 × 167. `S4` keeps only the leading block of ROIs whose names are identical across all
   subjects (ignoring the atlas prefix) and never passes NaN-padded values to `fitlm`. All ROIs
   analysed lie inside this common block.

6. **Safety checks in the GLM scripts.** By default, `ABIDE/S4` stops with an
   error in any of these cases: a profile subject has no CONN result (`ALLOW_MISSING = false`),
   a profile ID is duplicated, folder prefixes disagree with the profile's Sex or GROUP, or
   `fitlm` drops observations.

7. **A stale comment in the matching script.** The inline comments above matchings 2 and 3 in
   `S3_ABIDE_MatchIt_NTUH_skipIQ.R` read "No exact = ~ Site", but both calls pass
   `exact = match_exact`, i.e. `~ Site`. The executed behaviour (exact matching within
   acquisition site throughout) is what the Supplementary Materials describe. The comment is left
   over from an earlier configuration and does not reflect the code.

8. **Traditional-Chinese identifiers.** The R analysis scripts read the Excel sheet named
   `工作表1` (the default Chinese sheet name), and some source filenames on the analysis volume
   contain Chinese characters.

## Funding

Supported by grants from the Ministry of Science and Technology
(113-2314-B-002-186-MY2, 114-2410-H-002-117-MY3), National Taiwan University Hospital
(VN113-01, 113-S0148, 114-CTC0011), and the National Health Research Institute
(NHRI-EX110-110008PC, NHRI-EX111-110008PC, NHRI-EX112-110008PC, NHRI-EX113-110008PC), Taiwan.

We thank the participants and their families for their contribution to this study, and the
ABIDE consortium for making their data publicly available.
