# Functional connectome individuality

Analysis code accompanying *Functional connectome individuality manifests as hierarchical expression and idiosyncratic fingerprints* (author manuscript, manuscript2.tex). Replace this citation with the final author list, year and DOI at publication.

## Start here

From the repository root, run `Rscript --vanilla tests/smoke.R`. Base R is sufficient for projection, residuals and identification. The seeded example generates its own BOLD-like Gaussian time series and artificial templates for software tests. With a directory of authorized reference arrays, run `Rscript --vanilla tests/smoke.R /path/to/reference-directory` to test the real templates on synthetic FC. The directory must contain schaefer100.rds and schaefer400.rds. The public candidate contains no reference arrays pending confirmation of redistribution rights.

## Project a scan

Use raw Pearson correlations of cortical BOLD time series (without Fisher transformation). Supply an R double matrix of 100 × 100 or 400 × 400 parcels. Both axes must carry unique matching Schaefer 2018 seven-network parcel names in the exact order of the reference array. Inspect `dimnames(bases)[[1]]` before use. Align FC by existing ROI names and verify complete coverage. Never assign reference names to an unlabeled matrix without checking its extraction order. For the original repeated-measures 114-region inputs only, the cortical rows/columns were 15–114.

Set CONNECTOME_FC and CONNECTOME_BASES to the FC and atlas-specific reference RDS files, and CONNECTOME_RESULT to a new private output file. Run `Rscript --vanilla project.R`. From R, call `source("core.R")` and `project_fc(fc,bases)` directly. Returns five named coefficients, a symmetric reconstruction and a symmetric residual. Both output matrices use zero diagonals. Subject-level outputs belong outside the repository.

Edges follow the strict upper triangle in R column-major order, beginning (1,2), (1,3), (2,3), (1,4). Separately regress positive-clipped edges on all four positive bases by unconstrained OLS through the origin, and negative-clipped edges on the signed antagonistic basis through the origin. Subtract both fitted contributions from the original signed edges. The positive-part coefficients can be negative. Keep basis magnitudes unchanged.

## Reference provenance

Each author-review RDS is one numeric P × P × 5 array with parcel and component names as its only attributes besides dimensions. Release order is assoc, inter, uni_high, uni_low, antag. The sensory–association display sequence is assoc, antag, inter, uni_high, uni_low.

| Atlas | Rank-four NMF source and original column indices for the first four output bases | Fifth basis |
|---|---|---|
| 100 | nmf_list_schaefer100_all8.rda, list element 3, columns 1,2,4,3 | Exact negative of the stored positive magnitude in neg_basis_schaefer100.rda |
| 400 | nmf_list_all8.rda, list element 3, columns 2,3,1,4 | Signed neg_basis.rda, unchanged |

All eight positive matrices match Figure1_refined/data/existing_full_basis_matrices.rds exactly. The 400 antagonistic matrix also matches that object exactly. The two 100-parcel CSV sources agree with the binary originals within 1e-12. The original 100-parcel magnitude is minus the mean of the negative-clipped discovery edges times 25 (schaefer100_neg.R). Using its negative here also negates the historical V5 loading, preserving its reconstructed contribution. In historical 100-parcel tables use V1,V2,V4,V3,-V5 for this release convention. Avoid reversing that sign again for plotting.

ROI names come from Shaefer100.rda and schaefer400.rda in ascending ROI.Label order. All 4,950 repeated-measures edge labels and indices agree with the 100-parcel lookup after removal of the 7Networks_ prefix. All 400 names and indices match the corresponding seven-network centroid CSV. The original NMF basis vectors do not store anatomical identifiers. This check establishes agreement across working files; the authors should confirm the acquisition-to-template mapping before redistribution.

## Discovery and identification

Source private/discovery.R. Supply signed edges × scans to derive(v,k) for k=3 through 8. It uses the original R NMF call (five runs, seed 123, serial backend), returns W, H, the scaled mean negative vector, and its through-origin loadings. H is jointly fitted on discovery data. Projecting held-out individuals uses the fixed W instead. The reference exporter only reads existing fits and never calls derive. To audit or rebuild the author-only arrays, invoke private/export_reference.R using Rscript and pass the original NMF directory and an existing **absolute** private destination directory.

For a model-order sweep, fit each of the two author-specified disjoint discovery halves independently at each rank, then call cdi(left$W,right$W). Select the largest CDI (weakest matched Pearson r minus largest unmatched r). Default matching follows the manuscript's maximum-sum Hungarian assignment; method="greedy" implements the historical Schaefer 100 script. Run Rscript private/check_model_order.R with the authorized NMF directory as its argument. The historical greedy matcher reproduces all 12 archived values for both atlases. Hungarian changes ranks 6 and 7 for Schaefer 100 and ranks 7 and 8 for Schaefer 400. Both select rank 4. Reconcile the manuscript method and plotted series before publication.

identify(a,b) expects two participant × feature matrices with unique aligned row names and identically ordered features. It returns directional top-1 credits and self-minus-best-other margins, plus average bidirectional accuracy. Use fractional tie credit for within-scan identification and strict=TRUE for the strict cross-scanner rule. Clinical longitudinal analyses and matching across multiple scanners additionally require the authorized pairing, visit and site metadata.

## Restricted figure analyses

The six figure scripts consume the study's saved panel inputs. With the original authorized folder layout, run the following from the checkout. Choose a private destination because diagrams can contain individual FC. The builder stages inputs temporarily. Figure 3/4 schematic sources and Figure 5 projection objects are resolved relative to the original figures directory as in the study builder.

```sh
python3 -m pip install -r requirements.txt
FIGURE1_PYTHON="$(command -v python3)" python3 private/build.py --source "$FIGURES_DIR" --output "$PRIVATE_OUTPUT"
```

The six stems correspond to overview, basis derivation/CDI, biological organization, within-scan identification, scanner/state effects, and longitudinal clinical analyses. The renderer consumes precomputed statistics. To rerun the included longitudinal models, place copies of private/clinical/*.R in the original Figure6_refined/analysis layout in a private working copy with adjacent data/ and data/results/ directories. Run Figure6_direct_interaction.R, Figure6_time_hierarchy.R and Figure6_interaction_plots.R there. They write study-specific results locally.

Test environment: R 4.3.1. Optional discovery dependencies NMF 0.28 and clue 0.3-66. Private figures use ggplot2 3.5.1, ggtext 0.1.2, ggpubr 0.6.0, gtable 0.3.4, gridtext 0.1.5, scales 1.3.0, png 0.1-8, RNifti 1.6.1, sandwich 3.0-2, standard R grid, Python packages in requirements.txt and Poppler pdftoppm on PATH. Install the R add-ons in a dedicated R library, for example with the following R command. The clinical interaction plots use the macOS Quartz graphics device.

```r
install.packages(c("NMF","clue","ggplot2","ggtext","ggpubr","gtable","gridtext","scales","png","RNifti","sandwich"))
```

## Availability and scope

PROUD individual FC, imaging, coefficients, clinical records, scan identifiers, fitted NMF objects containing individual loadings, and cached panels are excluded. Author approval of the data access procedure, code license and separate aggregate-template terms is pending. The synthetic test exercises numerical routines without private data. Regenerating cohort estimates requires authorized inputs and original splits. Full preprocessing, original split membership, all upstream panel-generation analyses and third-party datasets are outside the public package.
