# Architecture

`main.nf` handles initialization, resource selection and completion. `EXECUTE_PROFILING_GRAPH` resolves reference files and invokes `PROFILE_TUMOR_SAMPLE` in `analysis_graph/tumor_profiling.nf`.

Local subworkflows prepare the genome, tabix indices and annotation databases; `run_control/session.nf` owns pipeline-specific setup and reporting helpers. Vendored nf-core components retain their canonical locations and update metadata.

## Channel contracts

Sample-specific outputs carry a metadata map as the first tuple element. Join BAM, index and variant outputs using that map, rather than relying on execution order. Missing optional resources are represented as empty path lists; contamination joins retain unmatched samples.

The workflow is tumor-only. The TMB branch filters eligible SNPs before optional CIViC annotation and excludes annotated driver variants before calculation. The primary variant calls remain separate from this restricted subset.

## Testing

Run `nextflow run main.nf -profile test,docker --outdir results/test` from the root. The inherited minimal profile skips several annotation and biomarker processes; a successful smoke test is not proof of analytical equivalence. 

CLI parameter names are unchanged. Fully qualified process names reflect the workflow hierarchy.

## Source layout

- `analysis_graph/`: sample analysis graph.
- `modules/project/`: project-specific executable tasks.
- `subworkflows/project/`: resource preparation and run lifecycle.
- `resources/`: schemas, report definitions, fixtures and utilities.
- `settings/`: execution profiles and task configuration.
- `checks/`: project test definitions.
