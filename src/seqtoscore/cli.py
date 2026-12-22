"""Click CLI entrypoint for seqtoscore."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import click

from seqtoscore import __version__
from seqtoscore.barcode_qc import run_barcode_qc_batch
from seqtoscore.config import (
    PipelineConfig,
    load_config,
    load_manifest,
    save_config,
)
from seqtoscore.count import count_all_samples
from seqtoscore.maps import load_registry, parse_map_arg
from seqtoscore.pipeline import run_pipeline, run_scoring
from seqtoscore.probe import build_probed_config, probe_fastq
from seqtoscore.provenance import build_catalog, verify_workspace
from seqtoscore.sge import import_pooling_sheet, write_sge_scripts
from seqtoscore.slack import (
    DEFAULT_CHANNEL,
    DEFAULT_RSYNC_HOST,
    post_slack_report,
    resolve_slack_channel,
    resolve_slack_token,
    slack_setup_instructions,
)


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
    """seqtoscore: Fast, modular barcode counting & variant scoring for MAVE assays."""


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
    eff_data_dir = data_dir if data_dir is not None else (Path(cfg.data_dir) if cfg.data_dir else None)
    samples = load_manifest(manifest, data_dir=eff_data_dir)

    if sample_index is not None:
        unique_samples = list({s.sample_id: s for s in samples}.values())
        if not (1 <= sample_index <= len(unique_samples)):
            raise click.UsageError(
                f"--sample-index {sample_index} out of range (1..{len(unique_samples)})"
            )
        samples = [unique_samples[sample_index - 1]]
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
@click.option("--catalog-root", type=click.Path(path_type=Path), envvar="SEQTOSCORE_OUTPUTS_ROOT", default=None, help="Optional pipeline_outputs root whose experiments.tsv/.html catalog is refreshed on completion.")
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
    catalog_root: Path | None,
    skip_qc: bool,
) -> None:
    """Stage 2: Score all (library, assay, condition) cells from cached barcode counts."""
    cfg = load_config(config_path)
    specs, std_path = _resolve_maps_and_standards(map_args, standards, cfg)
    registry = load_registry(specs, standards_path=std_path)
    eff_data_dir = data_dir if data_dir is not None else (Path(cfg.data_dir) if cfg.data_dir else None)
    samples = load_manifest(manifest, data_dir=eff_data_dir)
    map_paths_by_lib = {lib: p for lib, (_, p) in zip(registry.library_names, specs)}
    run_scoring(
        samples,
        registry,
        cfg,
        workspace,
        map_paths_by_lib=map_paths_by_lib,
        standards_path=std_path,
        manifest_path=manifest,
        config_path=config_path,
        cache_dir=cache_dir,
        library_build_qc=library_build_qc,
        catalog_root=catalog_root,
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
@click.option("--catalog-root", type=click.Path(path_type=Path), envvar="SEQTOSCORE_OUTPUTS_ROOT", default=None, help="Optional pipeline_outputs root whose experiments.tsv/.html catalog is refreshed on completion.")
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
    catalog_root: Path | None,
    force_count: bool,
    max_reads: int | None,
    skip_qc: bool,
) -> None:
    """Run Stage 1 (incremental cached counting) + Stage 2 (full scoring & QC) end-to-end."""
    cfg = load_config(config_path)
    specs, std_path = _resolve_maps_and_standards(map_args, standards, cfg)
    registry = load_registry(specs, standards_path=std_path)
    eff_data_dir = data_dir if data_dir is not None else (Path(cfg.data_dir) if cfg.data_dir else None)
    samples = load_manifest(manifest, data_dir=eff_data_dir)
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
        manifest_path=manifest,
        config_path=config_path,
        catalog_root=catalog_root,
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
@click.option("--job-prefix", default="s2s", show_default=True)
@click.option("--project", type=str, default=None, help="Optional SGE project flag (`#$ -P <project>`, e.g. shendure_bbi).")
@click.option("--bin", "cli_bin", type=str, default=None, help="Explicit path to seqtoscore executable for SGE compute nodes.")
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
    cli_bin: str | None,
) -> None:
    """Generate SGE array-job (count) + hold_jid (score) submission scripts."""
    cfg = load_config(config_path)
    eff_data_dir = data_dir if data_dir is not None else (Path(cfg.data_dir) if cfg.data_dir else None)
    samples = load_manifest(manifest, data_dir=eff_data_dir)
    n_unique = len({s.sample_id for s in samples})
    paths = write_sge_scripts(
        manifest_path=manifest,
        workspace=workspace,
        output_dir=output_dir,
        map_args=list(map_args),
        standards_path=standards,
        config_path=config_path,
        data_dir=eff_data_dir,
        n_samples=n_unique,
        mem_count=mem_count,
        mem_score=mem_score,
        h_rt_count=h_rt_count,
        h_rt_score=h_rt_score,
        job_prefix=job_prefix,
        project=project,
        cli_bin=cli_bin,
    )
    for k, p in paths.items():
        click.echo(f"  {k}: {p}")


@main.command("barcode-qc")
@click.option("--manifest", "manifest_path", type=click.Path(exists=True, path_type=Path), default=None, help="CSV/TSV with columns `sample_name` (or `sample_id`), `r1`, optional `r2`.")
@click.option("--sample", "sample_args", multiple=True, help="Explicit sample spec `name=r1.fastq.gz[,r2.fastq.gz]` (repeatable).")
@click.option("--data-dir", type=click.Path(path_type=Path), default=None, help="Base directory for relative FASTQ paths.")
@click.option("--output-dir", type=click.Path(path_type=Path), required=True, help="Output directory for real barcode counts, summary, and HTML report.")
@click.option("--barcode-len", type=int, default=None, help="Optional fixed barcode length (auto-detected from PE overlap if omitted).")
@click.option("--parent-ratio", type=float, default=2.0, show_default=True, help="Minimum parent/child count ratio for 1-bp directional error collapse.")
@click.option("--cpus", type=int, default=1, show_default=True, help="Parallel worker processes across samples.")
@click.option("--max-reads", type=int, default=None, help="Limit reads per FASTQ (smoke testing).")
@click.option("--owner", type=str, default="", help="Username/initials of person running barcode-qc.")
@click.option("--description", type=str, default="", help="Short experiment description for provenance.json.")
@click.option("--catalog-root", type=click.Path(path_type=Path), envvar="SEQTOSCORE_OUTPUTS_ROOT", default=None, help="Optional pipeline_outputs root whose catalog is refreshed.")
@click.option("--skip-plots", is_flag=True, help="Skip HTML report plots.")
def cmd_barcode_qc(
    manifest_path: Path | None,
    sample_args: tuple[str, ...],
    data_dir: Path | None,
    output_dir: Path,
    barcode_len: int | None,
    parent_ratio: float,
    cpus: int,
    max_reads: int | None,
    owner: str,
    description: str,
    catalog_root: Path | None,
    skip_plots: bool,
) -> None:
    """Map-free library barcode diversity QC (PE Q-consensus + 1-bp error-cloud collapse)."""
    specs: list[tuple[str, Path, Path | None]] = []
    base_dir = data_dir if data_dir is not None else (manifest_path.parent if manifest_path else Path.cwd())

    if manifest_path is not None:
        delim = "\t" if manifest_path.suffix.lower() in (".tsv", ".txt") else ","
        with manifest_path.open("r", encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh, delimiter=delim):
                norm = {str(k).strip().lower(): ("" if v is None else str(v).strip()) for k, v in row.items() if k}
                name = norm.get("sample_name") or norm.get("sample_id") or norm.get("sample") or ""
                r1_s = norm.get("r1") or ""
                if not name or not r1_s:
                    continue
                r1 = Path(r1_s) if Path(r1_s).is_absolute() else (base_dir / r1_s)
                r2_s = norm.get("r2") or ""
                r2 = None if not r2_s or r2_s.lower() in ("na", "none", "null") else (
                    Path(r2_s) if Path(r2_s).is_absolute() else (base_dir / r2_s)
                )
                specs.append((name, r1, r2))

    for arg in sample_args:
        if "=" not in arg:
            raise click.UsageError(f"--sample must be `name=r1[,r2]`; got {arg!r}")
        name, paths_s = arg.split("=", 1)
        parts = [p.strip() for p in paths_s.split(",") if p.strip()]
        r1 = Path(parts[0]) if Path(parts[0]).is_absolute() else (base_dir / parts[0])
        r2 = (
            Path(parts[1]) if Path(parts[1]).is_absolute() else (base_dir / parts[1])
        ) if len(parts) > 1 else None
        specs.append((name.strip(), r1, r2))

    if not specs:
        raise click.UsageError("Provide at least one sample via `--manifest` or `--sample name=r1[,r2]`.")

    run_barcode_qc_batch(
        specs,
        output_dir,
        barcode_len=barcode_len,
        parent_ratio=parent_ratio,
        cpus=cpus,
        max_reads=max_reads,
        skip_plots=skip_plots,
        manifest_path=manifest_path,
        owner=owner,
        description=description,
        catalog_root=catalog_root,
        log_fn=click.echo,
    )


@main.command("verify")
@click.argument("workspace", type=click.Path(exists=True, path_type=Path))
@click.option(
    "--raw-data-root",
    "raw_data_roots",
    multiple=True,
    type=click.Path(path_type=Path),
    help="Optional expected raw_data root(s); sibling pipeline_outputs/SUBASSEMBLY & reference_data are auto-allowed.",
)
@click.option(
    "--lut-root",
    "lut_roots",
    multiple=True,
    type=click.Path(path_type=Path),
    help="Optional expected BC LUT root(s) (e.g. pipeline_outputs/SUBASSEMBLY).",
)
@click.option("--strict", is_flag=True, help="Exit non-zero on warnings as well as errors.")
def cmd_verify(
    workspace: Path,
    raw_data_roots: tuple[Path, ...],
    lut_roots: tuple[Path, ...],
    strict: bool,
) -> None:
    """Verify that all raw_data FASTQs, pipeline_outputs/SUBASSEMBLY BC LUTs, and scored outputs match provenance.json."""
    res = verify_workspace(
        workspace,
        raw_data_roots=list(raw_data_roots) or None,
        lut_roots=list(lut_roots) or None,
    )
    status = "OK" if res["ok"] else "FAILED"
    click.echo(
        f"[{status}] {res.get('experiment_id', workspace.name)}: "
        f"{res['n_inputs_checked']} input(s), {res['n_outputs_checked']} output(s) checked, "
        f"{len(res['errors'])} error(s), {len(res['warnings'])} warning(s)"
    )
    for w in res["warnings"]:
        click.echo(f"  WARN:  {w}")
    for e in res["errors"]:
        click.echo(f"  ERROR: {e}")
    if not res["ok"] or (strict and res["warnings"]):
        raise SystemExit(1)


@main.command("catalog")
@click.argument("outputs_root", type=click.Path(exists=True, path_type=Path))
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path),
    default=None,
    help="Optional alternate directory to write experiments.tsv and experiments.html.",
)
def cmd_catalog(outputs_root: Path, output_dir: Path | None) -> None:
    """Rebuild multi-user NFS-safe experiments.tsv + searchable experiments.html from provenance.json files."""
    res = build_catalog(outputs_root, output_dir=output_dir)
    click.echo(
        f"Cataloged {res['n_experiments']} experiment(s) ({res['n_cells']} cell(s)):"
    )
    click.echo(f"  TSV:  {res['tsv_path']}")
    click.echo(f"  HTML: {res['html_path']}")
    for s in res["skipped"]:
        click.echo(f"  SKIP: {s}")


@main.command("notify-slack")
@click.argument("workspaces", nargs=-1, required=True, type=click.Path(exists=True, path_type=Path))
@click.option("--channel", type=str, default=None, help=f"Target Slack channel name or ID (default: {DEFAULT_CHANNEL}).")
@click.option("--run-label", type=str, default=None, help="Short run header label (e.g. 20261217).")
@click.option("--attach", "attachments", multiple=True, type=click.Path(exists=True, path_type=Path), help="Additional PDF/PNG file(s) to attach (repeatable).")
@click.option("--no-qc-pdf", is_flag=True, help="Skip compiling and attaching the multi-page QC summary PDF.")
@click.option("--qc-pdf-out", type=click.Path(path_type=Path), default=None, help="Explicit output path for the compiled QC summary PDF.")
@click.option("--catalog-path", type=str, default=None, help="Optional catalog path/link to include in the footer.")
@click.option("--token", type=str, default=None, help="Slack bot token (`xoxb-...`); prefer ~/.config/seqtoscore/slack_bot_token or $SEQTOSCORE_SLACK_BOT_TOKEN.")
@click.option("--no-channel-mention", is_flag=True, help="Do not prefix the message with @channel (<!channel>).")
@click.option("--rsync-host", type=str, default=None, help=f"SSH host for copy-pasteable rsync download commands (default: {DEFAULT_RSYNC_HOST}).")
@click.option("--no-rsync", is_flag=True, help="Omit copy-pasteable rsync download commands from the Slack summary.")
@click.option("--send", is_flag=True, help="Actually post to Slack (default is safe dry-run preview).")
def cmd_notify_slack(
    workspaces: tuple[Path, ...],
    channel: str | None,
    run_label: str | None,
    attachments: tuple[Path, ...],
    no_qc_pdf: bool,
    qc_pdf_out: Path | None,
    catalog_path: str | None,
    token: str | None,
    no_channel_mention: bool,
    rsync_host: str | None,
    no_rsync: bool,
    send: bool,
) -> None:
    """Preview or post a run summary + native QC PDF attachment to Slack via SeqToScore Bot."""
    eff_channel = resolve_slack_channel(channel)
    eff_token = resolve_slack_token(token)

    if send and not eff_token:
        click.echo(slack_setup_instructions(eff_channel), err=True)
        raise SystemExit(2)

    res = post_slack_report(
        list(workspaces),
        token=eff_token or "",
        channel=eff_channel,
        run_label=run_label,
        extra_attachments=list(attachments),
        include_qc_pdf=not no_qc_pdf,
        qc_pdf_path=qc_pdf_out,
        catalog_path=catalog_path,
        mention_channel=not no_channel_mention,
        include_rsync=not no_rsync,
        rsync_host=rsync_host,
        dry_run=not send,
    )

    if res["dry_run"]:
        click.echo(f"[DRY RUN] Target Slack channel: {res['channel']}")
        click.echo(f"[DRY RUN] Bot token configured: {'yes' if eff_token else 'NO'}")
        click.echo("--- MESSAGE ---")
        click.echo(res["message"])
        click.echo("--- ATTACHMENTS ---")
        for a in res["attachments"] or ["(none)"]:
            click.echo(f"  {a}")
        if not eff_token:
            click.echo("")
            click.echo(slack_setup_instructions(eff_channel))
        else:
            click.echo("\nRe-run with `--send` to post to Slack.")
    else:
        click.echo(
            f"Posted run summary to {res['channel']} ({res['channel_id']}, ts={res['ts']}) "
            f"with {len(res['attachments'])} attachment(s)."
        )


if __name__ == "__main__":
    main()
