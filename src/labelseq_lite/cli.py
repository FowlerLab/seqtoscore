"""Click CLI entrypoint for labelseq-lite."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import click

from labelseq_lite import __version__
from labelseq_lite.config import (
    PipelineConfig,
    load_config,
    load_manifest,
    save_config,
)
from labelseq_lite.count import count_all_samples
from labelseq_lite.maps import load_registry, parse_map_arg
from labelseq_lite.pipeline import run_pipeline, run_scoring
from labelseq_lite.probe import build_probed_config, probe_fastq
from labelseq_lite.sge import import_pooling_sheet, write_sge_scripts


def _resolve_maps_and_standards(
    map_args: tuple[str, ...],
    standards_arg: Path | None,
    cfg: PipelineConfig,
) -> tuple[list[tuple[str | None, Path]], Path | None]:
    specs: list[tuple[str | None, Path]] = []
    if map_args:
        specs = [parse_map_arg(m) for m in map_args]
    elif cfg.maps:
        specs = [(k, Path(v)) for k, v in cfg.maps.items()]
    if not specs:
        raise click.UsageError(
            "Provide at least one barcode-variant map via `--map [lib=]path.csv.gz` or `maps:` in config.yaml."
        )
    std_path = standards_arg if standards_arg is not None else (Path(cfg.standards) if cfg.standards else None)
    return specs, std_path


@click.group()
@click.version_option(version=__version__)
def main() -> None:
    """labelseq-lite: Fast, modular barcode counting & variant scoring for LABEL-seq."""


@main.command("probe")
@click.argument("r1", type=click.Path(exists=True, path_type=Path))
@click.option("--r2", type=click.Path(exists=True, path_type=Path), default=None, help="Optional paired R2 FASTQ(.gz).")
@click.option("--map", "map_args", multiple=True, required=True, help="Barcode-variant map `[lib=]path.csv.gz` (repeatable).")
@click.option("--standards", type=click.Path(exists=True, path_type=Path), default=None, help="Optional separate standards.csv.")
@click.option("--n-reads", type=int, default=50_000, show_default=True, help="Number of reads to sample.")
@click.option("--write-config", type=click.Path(path_type=Path), default=None, help="Write probed config.yaml.")
def cmd_probe(
    r1: Path,
    r2: Path | None,
    map_args: tuple[str, ...],
    standards: Path | None,
    n_reads: int,
    write_config: Path | None,
) -> None:
    """Inspect FASTQ(s) against map(s) & standards to auto-detect read geometry and orientation."""
    specs = [parse_map_arg(m) for m in map_args]
    registry = load_registry(specs, standards_path=standards)
    res = probe_fastq(r1, registry, r2_path=r2, n_reads=n_reads)
    click.echo(json.dumps(res, indent=2))

    if write_config is not None:
        cfg = build_probed_config(res)
        cfg.maps = {lib: str(p) for lib, p in zip(registry.library_names, [p for _, p in specs])}
        if standards is not None:
            cfg.standards = str(standards)
        save_config(cfg, write_config)
        click.echo(f"\nWrote config to {write_config}", err=True)


@main.command("count")
@click.argument("manifest", type=click.Path(exists=True, path_type=Path))
@click.option("--map", "map_args", multiple=True, help="Barcode-variant map `[lib=]path.csv.gz` (repeatable).")
@click.option("--standards", type=click.Path(exists=True, path_type=Path), default=None, help="Optional separate standards.csv.")
@click.option("--config", "config_path", type=click.Path(exists=True, path_type=Path), default=None, help="Optional config.yaml.")
@click.option("--data-dir", type=click.Path(path_type=Path), default=None, help="Base directory for relative FASTQ paths.")
@click.option("--workspace", type=click.Path(path_type=Path), required=True, help="Output workspace directory (creates counts/).")
@click.option("--cpus", type=int, default=1, show_default=True, help="Parallel worker processes across samples.")
@click.option("--sample-index", type=int, default=None, help="1-based row index to count (for SGE array jobs).")
@click.option("--sample-id", type=str, default=None, help="Count only the entry matching this sample_id.")
@click.option("--force", is_flag=True, help="Re-count even if a matching cached count file exists.")
@click.option("--max-reads", type=int, default=None, help="Limit reads per FASTQ (for smoke testing).")
def cmd_count(
    manifest: Path,
    map_args: tuple[str, ...],
    standards: Path | None,
    config_path: Path | None,
    data_dir: Path | None,
    workspace: Path,
    cpus: int,
    sample_index: int | None,
    sample_id: str | None,
    force: bool,
    max_reads: int | None,
) -> None:
    """Stage 1: Count barcodes per FASTQ into the atomic immutable count cache."""
    cfg = load_config(config_path)
    specs, std_path = _resolve_maps_and_standards(map_args, standards, cfg)
    registry = load_registry(specs, standards_path=std_path)
    samples = load_manifest(manifest, data_dir=data_dir)

    if sample_index is not None:
        if not (1 <= sample_index <= len(samples)):
            raise click.UsageError(f"--sample-index {sample_index} out of range (1..{len(samples)})")
        samples = [samples[sample_index - 1]]
    elif sample_id is not None:
        samples = [s for s in samples if s.sample_id == sample_id]
        if not samples:
            raise click.UsageError(f"No sample_id matching {sample_id!r} in {manifest}")

    count_all_samples(
        samples,
        registry,
        specs,
        std_path,
        cfg.extract,
        workspace / "counts",
        cpus=cpus,
        force=force,
        max_reads=max_reads,
        log_fn=click.echo,
    )


@main.command("score")
@click.argument("manifest", type=click.Path(exists=True, path_type=Path))
@click.option("--map", "map_args", multiple=True, help="Barcode-variant map `[lib=]path.csv.gz` (repeatable).")
@click.option("--standards", type=click.Path(exists=True, path_type=Path), default=None, help="Optional separate standards.csv.")
@click.option("--config", "config_path", type=click.Path(exists=True, path_type=Path), default=None, help="Optional config.yaml.")
@click.option("--data-dir", type=click.Path(path_type=Path), default=None, help="Base directory for relative FASTQ paths.")
@click.option("--workspace", type=click.Path(path_type=Path), required=True, help="Workspace directory containing counts/.")
@click.option("--cache-dir", type=click.Path(path_type=Path), default=None, help="Optional alternate Stage 1 count cache directory.")
@click.option("--library-build-qc", type=click.Path(exists=True, path_type=Path), default=None, help="Optional future library-build QC report/folder to copy into qc/.")
@click.option("--skip-qc", is_flag=True, help="Skip generating QC plots/HTML (still writes summary.json).")
def cmd_score(
    manifest: Path,
    map_args: tuple[str, ...],
    standards: Path | None,
    config_path: Path | None,
    data_dir: Path | None,
    workspace: Path,
    cache_dir: Path | None,
    library_build_qc: Path | None,
    skip_qc: bool,
) -> None:
    """Stage 2: Score all (library, assay, condition) cells from cached barcode counts."""
    cfg = load_config(config_path)
    specs, std_path = _resolve_maps_and_standards(map_args, standards, cfg)
    registry = load_registry(specs, standards_path=std_path)
    samples = load_manifest(manifest, data_dir=data_dir)
    map_paths_by_lib = {lib: p for lib, (_, p) in zip(registry.library_names, specs)}
    run_scoring(
        samples,
        registry,
        cfg,
        workspace,
        map_paths_by_lib=map_paths_by_lib,
        cache_dir=cache_dir,
        library_build_qc=library_build_qc,
        skip_qc=skip_qc,
        log_fn=click.echo,
    )


@main.command("run")
@click.argument("manifest", type=click.Path(exists=True, path_type=Path))
@click.option("--map", "map_args", multiple=True, help="Barcode-variant map `[lib=]path.csv.gz` (repeatable).")
@click.option("--standards", type=click.Path(exists=True, path_type=Path), default=None, help="Optional separate standards.csv.")
@click.option("--config", "config_path", type=click.Path(exists=True, path_type=Path), default=None, help="Optional config.yaml.")
@click.option("--data-dir", type=click.Path(path_type=Path), default=None, help="Base directory for relative FASTQ paths.")
@click.option("--workspace", type=click.Path(path_type=Path), required=True, help="Output workspace directory.")
@click.option("--cpus", type=int, default=1, show_default=True, help="Parallel worker processes for counting.")
@click.option("--cache-dir", type=click.Path(path_type=Path), default=None, help="Optional alternate Stage 1 count cache directory.")
@click.option("--library-build-qc", type=click.Path(exists=True, path_type=Path), default=None, help="Optional future library-build QC report/folder to copy into qc/.")
@click.option("--force-count", is_flag=True, help="Ignore cached counts and re-count all FASTQs.")
@click.option("--max-reads", type=int, default=None, help="Limit reads per FASTQ (smoke testing).")
@click.option("--skip-qc", is_flag=True, help="Skip generating QC plots/HTML.")
def cmd_run(
    manifest: Path,
    map_args: tuple[str, ...],
    standards: Path | None,
    config_path: Path | None,
    data_dir: Path | None,
    workspace: Path,
    cpus: int,
    cache_dir: Path | None,
    library_build_qc: Path | None,
    force_count: bool,
    max_reads: int | None,
    skip_qc: bool,
) -> None:
    """Run Stage 1 (incremental cached counting) + Stage 2 (full scoring & QC) end-to-end."""
    cfg = load_config(config_path)
    specs, std_path = _resolve_maps_and_standards(map_args, standards, cfg)
    registry = load_registry(specs, standards_path=std_path)
    samples = load_manifest(manifest, data_dir=data_dir)
    run_pipeline(
        samples,
        registry,
        specs,
        std_path,
        cfg,
        workspace,
        cpus=cpus,
        cache_dir=cache_dir,
        library_build_qc=library_build_qc,
        force_count=force_count,
        max_reads=max_reads,
        skip_qc=skip_qc,
        log_fn=click.echo,
    )


@main.command("import-sheet")
@click.argument("sheet", type=click.Path(exists=True, path_type=Path))
@click.option("--fastq-dir", type=click.Path(path_type=Path), default=None, help="Directory of demuxed FASTQs to match.")
@click.option("--run-id", type=str, default=None, help="Run identifier (defaults to sheet filename stem).")
@click.option("--filter", "project_filter", type=str, default=None, help="Keep only rows matching this substring.")
@click.option("--library", "default_library", type=str, default="library1", show_default=True, help="Default library name.")
@click.option("--output", type=click.Path(path_type=Path), required=True, help="Draft manifest.csv output path.")
def cmd_import_sheet(
    sheet: Path,
    fastq_dir: Path | None,
    run_id: str | None,
    project_filter: str | None,
    default_library: str,
    output: Path,
) -> None:
    """Parse a lab NextSeq pooling-sheet CSV export into a clean draft manifest.csv."""
    rows = import_pooling_sheet(
        sheet,
        fastq_dir=fastq_dir,
        run_id=run_id,
        project_filter=project_filter,
        default_library=default_library,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "library", "assay", "condition", "replicate", "channel",
        "run_id", "r1", "r2", "merge_mode", "sample_id",
    ]
    with output.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    click.echo(f"Wrote {len(rows)} draft sample row(s) to {output}")


@main.command("sge-script")
@click.argument("manifest", type=click.Path(exists=True, path_type=Path))
@click.option("--map", "map_args", multiple=True, required=True, help="Barcode-variant map `[lib=]path.csv.gz`.")
@click.option("--standards", type=click.Path(exists=True, path_type=Path), default=None, help="Optional separate standards.csv.")
@click.option("--config", "config_path", type=click.Path(exists=True, path_type=Path), default=None, help="Optional config.yaml.")
@click.option("--data-dir", type=click.Path(path_type=Path), default=None, help="Base directory for FASTQs.")
@click.option("--workspace", type=click.Path(path_type=Path), required=True, help="Workspace directory on shared storage.")
@click.option("--output-dir", type=click.Path(path_type=Path), required=True, help="Directory to write SGE job scripts.")
@click.option("--mem-count", default="8G", show_default=True)
@click.option("--mem-score", default="16G", show_default=True)
@click.option("--h-rt-count", default="02:00:00", show_default=True)
@click.option("--h-rt-score", default="01:00:00", show_default=True)
@click.option("--job-prefix", default="labelseq", show_default=True)
@click.option("--project", type=str, default=None, help="Optional SGE project flag (`#$ -P <project>`, e.g. shendure_bbi).")
def cmd_sge_script(
    manifest: Path,
    map_args: tuple[str, ...],
    standards: Path | None,
    config_path: Path | None,
    data_dir: Path | None,
    workspace: Path,
    output_dir: Path,
    mem_count: str,
    mem_score: str,
    h_rt_count: str,
    h_rt_score: str,
    job_prefix: str,
    project: str | None,
) -> None:
    """Generate SGE array-job (count) + hold_jid (score) submission scripts."""
    samples = load_manifest(manifest, data_dir=data_dir)
    paths = write_sge_scripts(
        manifest_path=manifest,
        workspace=workspace,
        output_dir=output_dir,
        map_args=list(map_args),
        standards_path=standards,
        config_path=config_path,
        data_dir=data_dir,
        n_samples=len(samples),
        mem_count=mem_count,
        mem_score=mem_score,
        h_rt_count=h_rt_count,
        h_rt_score=h_rt_score,
        job_prefix=job_prefix,
        project=project,
    )
    for k, p in paths.items():
        click.echo(f"  {k}: {p}")


if __name__ == "__main__":
    main()
