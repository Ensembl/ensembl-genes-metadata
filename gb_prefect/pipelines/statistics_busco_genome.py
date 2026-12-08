"""Spec for ensembl-genes-nf's statistics pipeline in BUSCO genome mode."""

from typing import Optional

from gb_prefect.models.nextflow import CsvInput, NextflowRun


def busco_run(  # pylint: disable=too-many-arguments
    gca: str,
    taxon_id: str,
    outdir: str,
    enscode: str,
    busco_dataset: Optional[str] = None,
    update_registry: bool = False,
    metadata_params_string: Optional[str] = None,
) -> NextflowRun:
    """Return the --run_busco_ncbi run for one GCA; outdir is the GCA's own directory.

    busco_dataset: default chosen by the pipeline from the taxon.
    update_registry: load the results into the metadata DB and mark the GCA done. Needs
        metadata_params_string, passed as asm_metadata in the owner-only -params-file.
    """
    if update_registry and metadata_params_string is None:
        raise ValueError("metadata_params_string is required when update_registry is True")

    return NextflowRun(
        name=gca,
        enscode=enscode,
        pipeline="ensembl-genes-nf/pipelines/statistics/main.nf",
        outdir=outdir,
        csv_input=CsvInput(
            param="csvFile",
            columns=("gca", "taxon_id", "busco_dataset"),
            rows=[{"gca": gca, "taxon_id": taxon_id, "busco_dataset": busco_dataset}],
        ),
        params={
            "run_busco_ncbi": True,
            "outdir": outdir,
            "enscode": enscode,
            "buscoDataset": busco_dataset or None,
            "update_registry": update_registry or None,
        },
        secret_params={"asm_metadata": metadata_params_string} if update_registry else {},
        metro_map="ensembl-genes-nf/pipelines/statistics/assets/metro_map_busco_genome.mmd",
    )
