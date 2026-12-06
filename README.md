# NPASS–BindingDB prediction benchmark: public release candidate

This folder is a curated staging copy for the manuscript **Group-Aware Evaluation of Natural-Product–Human Target Prediction**. It contains selected analysis scripts, aggregate figure source tables, publication figures, and environment notes.

## Included

- `code/`: selected scripts for strict PMID and dual-cold analyses, BindingDB preparation/evaluation, resampling, and source-compound mapping reconstruction. Original code is licensed under MIT; see `code/LICENSE`.
- `data/figure_source/`: four aggregate CSVs used for Figures 1–3. They contain metrics and cohort-level counts, not compound IDs, target IDs, PMID memberships, or assay-level rows. These project-generated aggregates are licensed under CC BY 4.0; see `data/LICENSE.md`.
- `figures/`: PDF/SVG figures and the R figure script.
- `metadata/environment.txt`: environment versions recorded for the analysis reruns.

## Reused data

The source databases are not included. Obtain NPASS activity, target, structure, taxonomy, and compound–species files from the [NPASS download portal](https://bidd.group/NPASS/downloadnpass.html). Obtain the article-curated BindingDB TSV from the [BindingDB download page](https://www.bindingdb.org/rwd/bind/chemsearch/marvin/Download.jsp). The manuscript identifies the analyzed BindingDB snapshot as `BindingDB_BindingDB_Articles_202611_tsv.zip`, SHA-256 `423609987c3589ca204d59380da7087fe7c67fe0e73b411347e0698ed5fbbdc8`.

BindingDB identifies its own curated records as CC BY 4.0 and ChEMBL-imported records as CC BY-SA 3.0. The analysis uses a mixed-source BindingDB snapshot. No BindingDB row-level data are redistributed here. NPASS can be downloaded from its official portal; no explicit database redistribution licence was identified in the official material reviewed for this package. The licences above apply only to the project-generated code and aggregate CSVs, not to source databases.

## Scope and limitations

This is a **public-release candidate**, not a complete turnkey reproduction package. It excludes raw databases, row-level predictions, NPASS compound/source mappings, fold manifests, and source-audit ledgers. The scripts expect source inputs and generated intermediates in the project-relative `work/npass_audit/` layout; the complete clean-checkout workflow and dependency lockfile have not yet been verified. Do not describe the package as independently reproducing all manuscript results until that run is completed.

The aggregate values document and support inspection of the reported cohort-level results. They should not be treated as independent experimental validation. See the manuscript for the evaluation populations, prevalence, resampling units, and source-provenance limitations.

## Deposit status

The intended public repository is `https://github.com/sunzheng011404-droid/npass-bindingdb-group-aware-evaluation`. The repository has not yet been created, so no files have been uploaded publicly. A persistent DOI can be obtained after depositing a versioned release, for example through Zenodo-GitHub integration.

Input file URLs and SHA-256 values are recorded in `metadata/source_manifest.csv`; exact retrieval dates were not recorded contemporaneously. Use `Rscript figures/make_figures.R .` from the package root to regenerate figures from the included aggregate CSVs. This does not regenerate model predictions.

