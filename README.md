# Posterior-Predominant Amyloid PET — Cluster Projection Code

Supplementary code for:

> Giorgio et al., *An anterior-to-posterior gradient in amyloid-β PET binding is associated with clinical impairment, APOE-ε4 frequency, and cerebral amyloid angiopathy.*

This code projects a new amyloid (Aβ) PET scan into the latent ICA/PCA space learnt on the IDEAS cohort and assigns it to one of three Aβ-PET clusters: **Aβ-negative**, **Aβ+(posterior)**, and **Aβ+(typical)**. It reproduces the "Applying new data to the IDEAS model" procedure described in the Methods.

## Contents

| File | Description |
|------|-------------|
| `extract_pet_latent_dimensions.m` | Main script: projects scans and assigns clusters |
| `MODEL_PARAMETERS.mat` | Fitted model parameters learnt on IDEAS (struct `model_params`) |
| `ICA_COMPONENTS.nii.gz` | Spatial ICA component maps (4D), compressed. The script unzips it to `ICA_COMPONENTS.nii` on first run |
| `MASK.nii` | Binary CSF + grey matter + white matter mask in MNI space |

The `model_params` struct contains:

- `IC_SCALING_F18` — per-component mean and SD from the IDEAS [18F] sample (used to standardise scores)
- `IC_INDS` — indices of the retained grey-matter ICA components
- `PCA_COEFF` — PCA coefficients for projection into the leading PC subspace
- `CLUSTER_CENTROIDS` — k-means centroid locations in standardised IC-score space
- `IC_NAMES` — labels for the grey-matter components (used for plotting)

## Requirements

- MATLAB **R2023b** or later
- Statistics and Machine Learning Toolbox (`pdist2`)
- [SPM12](https://www.fil.ion.ucl.ac.uk/spm/) on the MATLAB path (`spm_vol`, `spm_data_read`, `spm_select`)

## Input requirements

Input scans must be **amyloid PET SUVR images in MNI space**, pre-processed as described in the Methods:

- MRI-free processing via [rPOP](https://github.com/leoiacca/rPOP)
- MNI template space, smoothed to 10 mm and resliced to 2 mm (`[101 116 96]`) voxels
- SUVR normalised to a **whole-cerebellum** reference region

Scans must already be on the `[101 116 96]` 2 mm MNI grid. The script stops with an error if a scan has different dimensions.

### Reslicing to the model grid

If a scan is in MNI space but not on the `[101 116 96]` grid, reslice it to `MASK.nii` in SPM12 before running the script.

In the SPM GUI, select **Coregister (Reslice)** and set:
- Image Defining Space = `MASK.nii`
- Images to Reslice = your PET image

## Usage

1. Place the four files above in the same folder and make that folder the MATLAB working directory. The first run unzips `ICA_COMPONENTS.nii.gz` (about 172 MB once unzipped).
2. Ensure SPM12 is on the path.
3. Run:

   ```matlab
   extract_pet_latent_dimensions
   ```

4. Select one or more amyloid PET images when prompted.

### Outputs

- `pet_cluster_assignments.csv` — one row per scan with the assigned cluster and the first two PC scores
- Workspace variables `NEWDATA_PCS` (PC scores) and `NEWDATA_CLUSTER` (cluster IDs)
- A diagnostic bar plot of the standardised IC scores for the last processed scan

### Interpreting PC1 and PC2

`PC1` and `PC2` place each scan in the two leading principal components of grey-matter Aβ-PET binding learnt in IDEAS (Figure 1 of the paper, where PC2 is the x-axis and PC1 the y-axis).

- **PC1 (Aβ positivity axis, 36% of variance).** All grey-matter components load positively, so PC1 tracks global Aβ burden and is closely related to centiloid. Higher values indicate greater overall binding and separate Aβ-positive from Aβ-negative scans.
- **PC2 (anterior-posterior axis, 20% of variance).** Occipital (visual) components load positively and frontal and anterior cingulate components load negatively. **PC2 > 0 indicates relatively more posterior binding** and PC2 < 0 relatively more anterior (frontal) binding. Among Aβ-positive scans, PC2 separates Aβ+(posterior) from Aβ+(typical).


## Method summary

For a given scan, the script:

1. Projects the masked SUVR image onto the ICA component basis (`pinv(ICA) * (PET − mean)`).
2. Standardises the component scores using the IDEAS scaling vectors.
3. Projects the retained grey-matter scores into the leading IDEAS PCs.
4. Assigns the scan to the nearest k-means centroid (squared Euclidean distance).

## Note on PET tracer

`IC_SCALING_F18` is the scaling derived from the IDEAS **[18F]** tracers (Florbetaben, Florbetapir, Flutemetamol). For **[11C]-PiB** data (e.g. the UCSF cohort), the Methods re-derive component means and SDs *within sample* before cluster assignment. To project PiB scans, different scaling parameters will need to be substituted for `IC_SCALING_F18` in the script. Email author for more details. 

## Data availability

Cohort data are available on request from each study:

- IDEAS — https://www.ideas-study.org/Original-Study/Data-Request
- LEADS — https://leads-study.medicine.iu.edu/researchers/leads-data-request-application/
- ADNI — https://ida.loni.usc.edu/collaboration/access/appLicense.jsp
- UCSF — https://memory.ucsf.edu/research-trials/professional/open-science

## Citation

If you use this code, please cite the associated publication (Giorgio et al.).
