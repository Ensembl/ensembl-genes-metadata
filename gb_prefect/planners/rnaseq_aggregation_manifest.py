"""Build the explicit membership manifest consumed by track_file_aggregation."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import tempfile
from pathlib import Path


FIELDS = (
    "aggregate_id",
    "aggregate_type",
    "source_entity_id",
    "source_entity_type",
    "aggregation_method",
    "aggregate_label",
    "gca_accession",
    "metadata_json",
)
RUN_INPUT_FIELDS = (
    "entity_id",
    "entity_type",
    "gca_accession",
    "assembly_release",
    "bam",
    "gtf",
    "track_types",
    "bai",
    "sj_out_tab",
    "source_entity_ids",
    "run_accession",
    "sample_id",
)
GCA_PATTERN = re.compile(r"^GCA_[0-9]+\.[0-9]+$")
GROUP_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"{path} has no header")
        return list(reader)


def create_run_input_manifest(selected_runs_path: Path, output_path: Path) -> list[dict[str, str]]:
    """Normalize selected-run metadata to track_file_preparation's entity-manifest contract."""
    source_rows = _read_tsv(selected_runs_path)
    rows: list[dict[str, str]] = []
    seen: set[str] = set()
    assemblies: set[str] = set()
    for line_number, source in enumerate(source_rows, 2):
        def value(*keys: str) -> str:
            return next((source.get(key, "").strip() for key in keys if source.get(key, "").strip()), "")

        run_id = value("run_accession", "run_id", "entity_id")
        gca = value("gca_accession", "assembly_accession")
        assembly_release = value("assembly_release")
        if not run_id or not gca or not assembly_release:
            raise ValueError(
                f"{selected_runs_path}:{line_number}: run_accession, GCA accession, and assembly_release are required"
            )
        if run_id in seen:
            raise ValueError(f"{selected_runs_path}:{line_number}: duplicate run {run_id}")
        if not GCA_PATTERN.fullmatch(gca):
            raise ValueError(f"{selected_runs_path}:{line_number}: invalid GCA accession {gca!r}")
        bam = value("bam", "bam_path", "bam_file")
        gtf = value("gtf", "gtf_path")
        sj = value("sj_out_tab", "sj_tab", "splice_junction_file")
        if not bam or not gtf or not sj:
            raise ValueError(
                f"{selected_runs_path}:{line_number}: BAM, GTF, and STAR SJ.out.tab paths are required for {run_id}"
            )
        seen.add(run_id)
        assemblies.add(gca)
        rows.append(
            {
                "entity_id": run_id,
                "entity_type": "run",
                "gca_accession": gca,
                "assembly_release": assembly_release,
                "bam": bam,
                "gtf": gtf,
                "track_types": "all",
                "bai": value("bai", "bai_path"),
                "sj_out_tab": sj,
                "source_entity_ids": value("source_entity_ids") or run_id,
                "run_accession": run_id,
                "sample_id": value("sample_id", "biosample_accession"),
            }
        )
    if len(assemblies) != 1:
        raise ValueError(f"run track preparation requires exactly one assembly: {sorted(assemblies)}")
    _write_tsv(output_path, RUN_INPUT_FIELDS, rows)
    return rows


def _write_tsv(output_path: Path, fields: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{output_path.name}.", dir=output_path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, output_path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def create_aggregation_manifest(
    selected_runs_path: Path,
    reviewed_mapping_path: Path,
    output_path: Path,
) -> list[dict[str, str]]:
    """Write one aggregation membership row for each selected reviewed run."""
    selected_rows = _read_tsv(selected_runs_path)
    mapping_rows = _read_tsv(reviewed_mapping_path)
    selected: dict[str, str] = {}
    for line_number, row in enumerate(selected_rows, 2):
        run_id = next(
            (
                row.get(key, "").strip()
                for key in ("run_accession", "run_id", "entity_id")
                if row.get(key, "").strip()
            ),
            "",
        )
        gca = (row.get("gca_accession") or row.get("assembly_accession") or "").strip()
        if not run_id:
            raise ValueError(f"{selected_runs_path}:{line_number}: missing run accession")
        if run_id in selected:
            raise ValueError(f"{selected_runs_path}:{line_number}: duplicate run {run_id}")
        if not gca:
            raise ValueError(f"{selected_runs_path}:{line_number}: missing GCA accession for {run_id}")
        if not GCA_PATTERN.fullmatch(gca):
            raise ValueError(f"{selected_runs_path}:{line_number}: invalid GCA accession {gca!r}")
        selected[run_id] = gca
    assemblies = set(selected.values())
    if len(assemblies) != 1:
        raise ValueError(f"aggregation requires selected runs from exactly one assembly: {sorted(assemblies)}")

    mapping: dict[str, str] = {}
    for line_number, row in enumerate(mapping_rows, 2):
        run_id = next(
            (
                row.get(key, "").strip()
                for key in ("run_accession", "source_entity_id", "run_id")
                if row.get(key, "").strip()
            ),
            "",
        )
        group = row.get("tissue_group", "").strip()
        if not run_id or not group:
            raise ValueError(f"{reviewed_mapping_path}:{line_number}: run accession and tissue_group are required")
        if not GROUP_PATTERN.fullmatch(group):
            raise ValueError(f"{reviewed_mapping_path}:{line_number}: unsafe tissue_group label {group!r}")
        if run_id in mapping:
            raise ValueError(f"{reviewed_mapping_path}:{line_number}: duplicate mapping for {run_id}")
        if (row.get("review_status") or "").strip().casefold() != "reviewed":
            raise ValueError(f"{reviewed_mapping_path}:{line_number}: assignment for {run_id} is not reviewed")
        if not (row.get("reviewed_by") or "").strip() or not (row.get("reviewed_at") or "").strip():
            raise ValueError(f"{reviewed_mapping_path}:{line_number}: assignment for {run_id} lacks review evidence")
        if group.casefold() in {"uncharacterized", "unknown", "none"}:
            raise ValueError(f"{reviewed_mapping_path}:{line_number}: unresolved tissue_group for {run_id}")
        mapping[run_id] = group
    if set(mapping) != set(selected):
        raise ValueError(
            "reviewed mapping must cover selected runs exactly; "
            f"missing={sorted(set(selected) - set(mapping))}, extra={sorted(set(mapping) - set(selected))}"
        )

    rows = [
        {
            "aggregate_id": mapping[run_id],
            "aggregate_type": "tissue",
            "source_entity_id": run_id,
            "source_entity_type": "run",
            "aggregation_method": "raw",
            "aggregate_label": mapping[run_id],
            "gca_accession": gca,
            "metadata_json": json.dumps({"tissue_group": mapping[run_id]}, sort_keys=True),
        }
        for run_id, gca in sorted(selected.items())
    ]
    _write_tsv(output_path, FIELDS, rows)
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected-runs", required=True, type=Path)
    parser.add_argument("--reviewed-mapping", required=True, type=Path)
    parser.add_argument("--run-input-output", required=True, type=Path)
    parser.add_argument("--aggregation-output", required=True, type=Path)
    args = parser.parse_args()
    run_rows = create_run_input_manifest(args.selected_runs, args.run_input_output)
    aggregate_rows = create_aggregation_manifest(args.selected_runs, args.reviewed_mapping, args.aggregation_output)
    print(f"Wrote {len(run_rows)} run inputs to {args.run_input_output}")
    print(f"Wrote {len(aggregate_rows)} reviewed aggregation memberships to {args.aggregation_output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
