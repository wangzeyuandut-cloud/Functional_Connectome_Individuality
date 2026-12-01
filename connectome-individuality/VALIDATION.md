# Verification record

The two real aggregate arrays were checked outside the repository using seeded synthetic Pearson FC. QR estimates were compared against independent normal-equation estimates and edgewise residuals.

| Atlas | Edges | Max absolute coefficient error | Max absolute residual error |
|---|---:|---:|---:|
| Schaefer 100 | 4,950 | 4.38e-16 | 6.11e-16 |
| Schaefer 400 | 79,800 | 1.96e-15 | 4.02e-15 |

All reference slices passed shape, symmetry, sign, finiteness and zero-diagonal checks. The public-only artificial-template tests passed at both sizes. Bidirectional identification passed exact-match and tied-match checks. A separate five-run rank-four NMF fit on synthetic edges returned the expected nonnegative factors.

Against private saved split fits, greedy CDI reproduced all 12 archived observations within 1e-10. Both matchers peaked at k=4 with CDI 0.167486 (100) and 0.172115 (400). This reruns matching from archived factors, not discovery from raw scans.

All six main figures rendered from authorized local inputs. The paired longitudinal hierarchy and direct interaction result tables matched both stored CSVs using R all.equal(). Successful rendering checks file compatibility; it does not independently verify every upstream statistic or source-panel annotation.

Only script and documentation text enters the candidate repository. Individual-level data, original fitted objects, plotting caches and image/PDF outputs were excluded. Real templates are in a separate author-review directory. The basis arrays contain numeric values, dimensions, verified parcel labels and component names only. File checks included hidden entries, symlinks, personal-path and credential patterns, RDS attributes and macOS extended attribute names. Use Git-tracked files for publication, not a recursive archive of the parent directory.
