# Collection and release plan

Keep three separate collections.

* Package repository: R and Stan source, tests, documentation and a small synthetic example.
* Private working files: source downloads, cell identifiers, intermediate matrices and fits. Keep these outside the repository.
* Study archive: versioned scripts, manifest, permitted derived matrices, plots and tables. Record package commit, software versions and checksums. Link a stable archive identifier from the paper.

## Real data

Start with the draft's GSE96769 lead. Verify the exact samples, file names, genome build and redistribution terms before sharing. Record exclusions and QC thresholds. Preserve upstream fragment/peak files separately from the model inputs. Keep the peak calling, motif matching (draft specifies JASPAR2024), trajectory inference and root selection scripts. Record database release, motif IDs, matching thresholds and branch definitions.

Create one directory per dataset/donor/replicate/branch. Use the manifest template to track each. Store A and B with dimension names in RDS format. Use stable peak IDs including genome build and coordinates. Keep a cell table with cell_id, donor, replicate, branch and pseudotime and a motif table with motif_id and symbol. Save the aggregate_bnb output locally. For sharing, review the counts and windows separately and omit the cells component. Inspect library depth and cell coverage alongside state changes.

## Simulation and validation

Track design, scenario, replicate, seed, sequence length, initial probabilities, transition matrix, mu, theta and generation script version. Keep latent truth separate from inputs. Reconcile the manuscript's simulation settings with the actual available runs. Test the likelihood on short enumerated sequences, check parameter recovery with repeated simulations, and compare decoded states with truth. Do not claim historical reproduction from one example.

## Before GitHub release

Replace temporary Authors@R and select a license with collaborators. Verify author permissions and exclude unpublished or restricted files. Run R CMD build and R CMD check on the final package. Start with a private repository, review its contents, then tag a validated release. Update the incomplete Data Availability sentence in section 6 with separate links for raw data, derived data and software.
