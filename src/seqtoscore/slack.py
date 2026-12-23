"""Slack bot notification helper for posting run summaries + native QC PDFs to #ngs_sequencing.

Uses pure-Python stdlib (`urllib.request`) + Slack's v2 file upload API
(`files.getUploadURLExternal` -> upload -> `files.completeUploadExternal`)
and `chat.postMessage` — zero extra dependencies.
"""

from __future__ import annotations

import base64
import html as html_lib
import io
import json
import os
import re
import shlex
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

SLACK_API_BASE = "https://slack.com/api"
DEFAULT_CHANNEL = "#ngs_sequencing"
DEFAULT_RSYNC_HOST = "nexus.gs.washington.edu"
CLUSTER_PATH_PREFIXES = ("/net/", "/gscratch/", "/projects/")
DEFAULT_CONFIG_DIR = Path.home() / ".config" / "seqtoscore"
CONFIG_DIRS = (
    DEFAULT_CONFIG_DIR,
    Path.home() / ".config" / "fowlerlab",
)
TOKEN_FILENAME = "slack_bot_token"
CHANNEL_FILENAME = "slack_channel"
RSYNC_HOST_FILENAME = "rsync_host"
PROMPTED_FILENAME = "slack_prompted"


def resolve_slack_token(
    explicit_token: str | None = None,
    *,
    config_dir: Path | None = None,
) -> str | None:
    """Resolve Slack bot token (`xoxb-...`) from flag, env vars, or user config file."""
    if explicit_token and explicit_token.strip():
        return explicit_token.strip()

    for env_key in ("SEQTOSCORE_SLACK_BOT_TOKEN", "SLACK_BOT_TOKEN"):
        val = os.environ.get(env_key, "").strip()
        if val:
            return val

    cfg_dirs = (config_dir,) if config_dir is not None else CONFIG_DIRS
    for cfg_dir in cfg_dirs:
        try:
            token_file = cfg_dir / TOKEN_FILENAME
            if token_file.is_file():
                val = token_file.read_text(encoding="utf-8").strip()
                if val:
                    return val
        except OSError:
            continue

    shared_path = os.environ.get("SEQTOSCORE_SLACK_TOKEN_FILE", "").strip()
    if shared_path:
        try:
            p = Path(shared_path)
            if p.is_file():
                val = p.read_text(encoding="utf-8").strip()
                if val:
                    return val
        except OSError:
            pass

    return None


def resolve_slack_channel(
    explicit_channel: str | None = None,
    *,
    config_dir: Path | None = None,
) -> str:
    """Resolve target Slack channel ID (e.g. C0123...) or channel name (#ngs_sequencing)."""
    if explicit_channel and explicit_channel.strip():
        return explicit_channel.strip()

    env_ch = os.environ.get("SEQTOSCORE_SLACK_CHANNEL", "").strip()
    if env_ch:
        return env_ch

    cfg_dirs = (config_dir,) if config_dir is not None else CONFIG_DIRS
    for cfg_dir in cfg_dirs:
        try:
            ch_file = cfg_dir / CHANNEL_FILENAME
            if ch_file.is_file():
                val = ch_file.read_text(encoding="utf-8").strip()
                if val:
                    return val
        except OSError:
            continue

    return DEFAULT_CHANNEL


def resolve_rsync_host(
    explicit_host: str | None = None,
    *,
    config_dir: Path | None = None,
) -> str:
    """Resolve remote SSH host for copy-pasteable rsync download commands."""
    if explicit_host and explicit_host.strip():
        return explicit_host.strip()

    for env_key in ("SEQTOSCORE_RSYNC_HOST", "FOWLERLAB_RSYNC_HOST"):
        val = os.environ.get(env_key, "").strip()
        if val:
            return val

    cfg_dirs = (config_dir,) if config_dir is not None else CONFIG_DIRS
    for cfg_dir in cfg_dirs:
        try:
            host_file = cfg_dir / RSYNC_HOST_FILENAME
            if host_file.is_file():
                val = host_file.read_text(encoding="utf-8").strip()
                if val:
                    return val
        except OSError:
            continue

    return DEFAULT_RSYNC_HOST


def _is_cluster_path(path_str: str) -> bool:
    return path_str.strip().startswith(CLUSTER_PATH_PREFIXES)


def format_rsync_command(
    remote_path: str | Path,
    *,
    host: str = DEFAULT_RSYNC_HOST,
) -> str | None:
    """Format a copy-pasteable `rsync -avhP` command pulling a remote directory into `.`."""
    p = str(remote_path).strip().rstrip("/")
    h = host.strip()
    if not p or not h:
        return None
    return f"rsync -avhP {shlex.quote(f'{h}:{p}')} ."


def slack_setup_instructions(channel: str = DEFAULT_CHANNEL) -> str:
    """Concise setup instructions shown once when a user has no Slack bot token configured."""
    return (
        f"Slack notifications to {channel} are not configured yet.\n"
        "To enable one-click run summaries + attached QC PDFs (takes ~1 minute once):\n"
        "  1. Get the lab's SeqToScore Bot token (`xoxb-...`) from your lab Slack admin "
        "(or create a Slack App at https://api.slack.com/apps with scopes `chat:write`, "
        "`files:write`, and optional `channels:read`, install to workspace, and `/invite` it to "
        f"{channel}).\n"
        "  2. Save the token once locally (never commit to Git):\n"
        "       mkdir -p ~/.config/seqtoscore && chmod 700 ~/.config/seqtoscore\n"
        "       printf '%s\\n' 'xoxb-YOUR-TOKEN' > ~/.config/seqtoscore/slack_bot_token\n"
        "       chmod 600 ~/.config/seqtoscore/slack_bot_token\n"
        "  3. (Optional) Save the target channel ID (e.g. `C0123456789`, avoids needing `channels:read`):\n"
        "       printf '%s\\n' 'C0123456789' > ~/.config/seqtoscore/slack_channel\n"
        "See docs/slack_notifications.md for full details."
    )


def _slack_json_call(
    method: str,
    token: str,
    payload: dict[str, Any] | None = None,
    *,
    http_method: str = "POST",
    timeout: float = 30.0,
) -> dict[str, Any]:
    """Call a Slack Web API JSON/query method and return the parsed JSON body."""
    url = f"{SLACK_API_BASE}/{method}"
    headers = {"Authorization": f"Bearer {token}"}
    data: bytes | None = None

    if http_method.upper() == "GET":
        if payload:
            url = f"{url}?{urllib.parse.urlencode(payload)}"
    else:
        if payload is not None:
            data = json.dumps(payload).encode("utf-8")
            headers["Content-Type"] = "application/json; charset=utf-8"

    req = urllib.request.Request(url, data=data, headers=headers, method=http_method.upper())
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        err_body = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"Slack API HTTP {exc.code} on {method}: {err_body}") from exc
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Slack API network error on {method}: {exc.reason}") from exc

    if not body.get("ok"):
        err = body.get("error", "unknown_error")
        needed = body.get("needed")
        hint = f" (missing scope: {needed})" if needed else ""
        raise RuntimeError(f"Slack API `{method}` failed: {err}{hint}")
    return body


def resolve_channel_id(channel: str, token: str) -> str:
    """Return a Slack channel ID (`C...`/`G...`), resolving `#name` via conversations.list."""
    ch = channel.strip()
    if re.fullmatch(r"[CGD][A-Z0-9]{8,}", ch):
        return ch

    target_name = ch.lstrip("#").lower()
    cursor = ""
    while True:
        params: dict[str, Any] = {
            "types": "public_channel,private_channel",
            "exclude_archived": "true",
            "limit": 200,
        }
        if cursor:
            params["cursor"] = cursor
        resp = _slack_json_call("conversations.list", token, params, http_method="GET")
        for c in resp.get("channels", []):
            if str(c.get("name", "")).lower() == target_name:
                return str(c["id"])
        cursor = str(resp.get("response_metadata", {}).get("next_cursor", "")).strip()
        if not cursor:
            break

    raise RuntimeError(
        f"Could not find Slack channel {channel!r}. Ensure the bot is invited to {channel}, "
        "has `channels:read` (or `groups:read` for private channels), or pass the channel ID "
        "(e.g. `C0123456789`) directly via `--channel` or `~/.config/seqtoscore/slack_channel`."
    )


def _upload_file_v2(
    file_path: Path,
    *,
    token: str,
    channel_id: str,
    title: str | None = None,
    initial_comment: str | None = None,
    thread_ts: str | None = None,
) -> dict[str, Any]:
    """Upload a local file using Slack's v2 external upload workflow."""
    if not file_path.is_file():
        raise FileNotFoundError(f"Attachment not found: {file_path}")
    raw = file_path.read_bytes()
    filename = file_path.name

    # Step 1: Request upload URL (form-urlencoded per Slack files.getUploadURLExternal spec)
    form_data = urllib.parse.urlencode({"filename": filename, "length": len(raw)}).encode("utf-8")
    req1 = urllib.request.Request(
        f"{SLACK_API_BASE}/files.getUploadURLExternal",
        data=form_data,
        headers={
            "Authorization": f"Bearer {token}",
            "Content-Type": "application/x-www-form-urlencoded",
        },
        method="POST",
    )
    with urllib.request.urlopen(req1, timeout=30.0) as resp1:
        up_meta = json.loads(resp1.read().decode("utf-8"))
    if not up_meta.get("ok"):
        raise RuntimeError(
            f"Slack `files.getUploadURLExternal` failed: {up_meta.get('error', 'unknown_error')}"
        )

    upload_url = up_meta["upload_url"]
    file_id = up_meta["file_id"]

    # Step 2: Upload raw file bytes to the presigned URL
    req2 = urllib.request.Request(
        upload_url,
        data=raw,
        headers={"Content-Type": "application/octet-stream"},
        method="POST",
    )
    with urllib.request.urlopen(req2, timeout=60.0) as resp2:
        if resp2.status >= 400:
            raise RuntimeError(f"Slack binary upload failed with HTTP {resp2.status}")

    # Step 3: Complete upload & share into channel (optionally with comment or thread_ts)
    complete_payload: dict[str, Any] = {
        "files": [{"id": file_id, "title": title or filename}],
        "channel_id": channel_id,
    }
    if initial_comment:
        complete_payload["initial_comment"] = initial_comment
    if thread_ts:
        complete_payload["thread_ts"] = thread_ts

    return _slack_json_call("files.completeUploadExternal", token, complete_payload, http_method="POST")


def _load_workspace_metrics(workspace: Path) -> dict[str, Any]:
    """Collect provenance + per-cell QC metrics from one experiment workspace."""
    prov_path = workspace / "provenance.json"
    prov: dict[str, Any] = {}
    if prov_path.is_file():
        try:
            prov = json.loads(prov_path.read_text(encoding="utf-8"))
        except Exception:
            prov = {}

    exp_meta = prov.get("experiment", {}) if isinstance(prov.get("experiment"), dict) else {}
    exp_id = str(exp_meta.get("id") or prov.get("experiment_id") or workspace.name)
    owner = str(exp_meta.get("owner") or prov.get("owner") or "")
    description = str(exp_meta.get("description") or prov.get("description") or "")

    cells: list[dict[str, Any]] = []
    scores_dir = workspace / "scores"
    if scores_dir.is_dir():
        for cell_dir in sorted(p for p in scores_dir.iterdir() if p.is_dir()):
            qc_dir = cell_dir / "qc"
            s_path = qc_dir / "summary.json"
            if not s_path.is_file():
                continue
            try:
                s = json.loads(s_path.read_text(encoding="utf-8"))
            except Exception:
                continue

            rep_corrs = s.get("replicate_correlations") or {}
            pr_vals = [
                float(v["pearson_r"])
                for v in rep_corrs.values()
                if isinstance(v, dict) and v.get("pearson_r") is not None
            ]
            samples = s.get("samples") or []
            tot_reads = sum(int(x.get("total_reads", 0)) for x in samples if isinstance(x, dict))
            map_reads = sum(int(x.get("mapped_reads", 0)) for x in samples if isinstance(x, dict))
            map_pct = (100.0 * map_reads / tot_reads) if tot_reads > 0 else None

            rec = s.get("variant_recovery") or {}
            lut_frac = rec.get("lut_overall_fraction")
            cats = s.get("variant_categories") or {}
            std_meta = s.get("standard_curve") or {}
            dropped_reps = s.get("dropped_incomplete_replicates") or []
            flagged_outliers = s.get("flagged_outlier_replicates") or []
            excluded_reps = s.get("excluded_replicates") or []

            warnings: list[str] = []
            if dropped_reps:
                warnings.append(f"dropped {len(dropped_reps)} incomplete rep(s)")
            if flagged_outliers:
                warnings.append(
                    f"outlier rep(s) {','.join(str(r) for r in flagged_outliers)}"
                )
            if excluded_reps:
                excl_reasons = s.get("excluded_replicate_reasons") or {}
                excl_parts = []
                for r in excluded_reps:
                    rsn = str(excl_reasons.get(str(r)) or "").strip()
                    if rsn and rsn != "Excluded via config.yaml exclude_replicates":
                        excl_parts.append(f"rep {r} ({rsn[:60]})")
                    else:
                        excl_parts.append(f"rep {r}")
                warnings.append(f"excluded {', '.join(excl_parts)}")
            if map_pct is not None and map_pct < 50.0:
                warnings.append(f"low map rate ({map_pct:.1f}%)")
            if pr_vals and min(pr_vals) < 0.65:
                warnings.append(f"low rep r (min {min(pr_vals):.3f})")

            cells.append({
                "cell": str(s.get("cell") or cell_dir.name),
                "library": str(s.get("library") or ""),
                "assay": str(s.get("assay") or ""),
                "condition": str(s.get("condition") or ""),
                "n_scored": int(s.get("n_variants_scored", 0)),
                "n_excluded": int(s.get("n_variants_excluded", 0)),
                "n_missense": int(cats.get("missense", 0)),
                "n_synonymous": int(cats.get("synonymous", 0)),
                "n_nonsense": int(cats.get("nonsense", 0)),
                "n_del3nt": int(cats.get("3nt deletion", 0)),
                "n_standards": int(cats.get("standard", 0)),
                "lut_pct": (100.0 * float(lut_frac)) if lut_frac is not None else None,
                "rep_r_mean": (sum(pr_vals) / len(pr_vals)) if pr_vals else None,
                "rep_r_min": min(pr_vals) if pr_vals else None,
                "rep_r_max": max(pr_vals) if pr_vals else None,
                "n_rep_pairs": len(pr_vals),
                "total_reads": tot_reads,
                "map_pct": map_pct,
                "std_applied": bool(std_meta.get("applied")),
                "warnings": warnings,
                "qc_html": qc_dir / "qc_report.html",
            })

    return {
        "workspace": str(exp_meta.get("workspace") or prov.get("workspace") or workspace),
        "experiment_id": exp_id,
        "owner": owner,
        "description": description,
        "cells": cells,
    }


def build_run_summary_message(
    workspaces: list[Path],
    *,
    run_label: str | None = None,
    catalog_path: str | None = None,
    mention_channel: bool = True,
    include_rsync: bool = True,
    rsync_host: str | None = None,
) -> tuple[str, list[dict[str, Any]]]:
    """Build a crisp Slack mrkdwn run summary across one or more experiment workspaces."""
    metas = [_load_workspace_metrics(Path(ws)) for ws in workspaces]
    owners = sorted({m["owner"] for m in metas if m["owner"]})
    owner_str = ", ".join(owners) if owners else "unknown"
    header_label = run_label or (metas[0]["experiment_id"] if len(metas) == 1 else f"{len(metas)} experiments")
    mention_prefix = "<!channel> " if mention_channel else ""
    explicit_host = bool(rsync_host and rsync_host.strip())
    eff_host = resolve_rsync_host(rsync_host)
    emitted_rsync = False

    lines = [
        f"{mention_prefix}:dna: *seqtoscore Run Summary — `{header_label}`*",
        f"Owner: `{owner_str}` · Experiments: *{len(metas)}*",
        "",
    ]

    for m in metas:
        lines.append(f"*{m['experiment_id']}*")
        if m["description"]:
            lines.append(f"_{m['description']}_")
        if not m["cells"]:
            lines.append("  • _(No scored cells found — barcode-qc or Stage 1 only)_")
        for c in m["cells"]:
            parts = [f"*{c['n_scored']:,}* scored"]
            sub_bits = []
            if c["n_missense"]:
                sub_bits.append(f"{c['n_missense']:,} mis")
            if c["n_synonymous"]:
                sub_bits.append(f"{c['n_synonymous']:,} syn")
            if c["n_del3nt"]:
                sub_bits.append(f"{c['n_del3nt']:,} 3nt-del")
            if c["n_standards"]:
                sub_bits.append(f"{c['n_standards']} stds")
            if sub_bits:
                parts.append(f"({', '.join(sub_bits)})")
            if c["lut_pct"] is not None:
                parts.append(f"LUT rec: *{c['lut_pct']:.1f}%*")
            if c["rep_r_mean"] is not None:
                if c["n_rep_pairs"] > 1:
                    parts.append(
                        f"Rep _r_: *{c['rep_r_mean']:.3f}* ({c['rep_r_min']:.3f}–{c['rep_r_max']:.3f})"
                    )
                else:
                    parts.append(f"Rep _r_: *{c['rep_r_mean']:.3f}*")
            if c["total_reads"] > 0 and c["map_pct"] is not None:
                parts.append(f"{c['total_reads']/1e6:.1f}M reads ({c['map_pct']:.1f}% mapped)")
            warn_str = f" :warning: {'; '.join(c['warnings'])}" if c["warnings"] else ""
            lines.append(f"  • `{c['cell']}`: " + " · ".join(parts) + warn_str)
        ws_path = m["workspace"]
        rsync_cmd = (
            format_rsync_command(ws_path, host=eff_host)
            if include_rsync and (explicit_host or _is_cluster_path(ws_path))
            else None
        )
        if rsync_cmd:
            emitted_rsync = True
            lines.append("```")
            lines.append(rsync_cmd)
            lines.append("```")
        else:
            lines.append(f"  `{ws_path}`")
        lines.append("")

    if emitted_rsync and "@" not in eff_host:
        lines.append(
            f"_Tip: prefix `<netid>@` before `{eff_host}` if your local username differs from your UW NetID._"
        )

    if catalog_path:
        lines.append(f"Catalog: `{catalog_path}`")

    return "\n".join(lines).strip(), metas


_IMG_B64_RE = re.compile(
    r"<h2>([^<]+)</h2>\s*<img\s+src=['\"]data:image/png;base64,([A-Za-z0-9+/=]+)['\"]",
    re.IGNORECASE,
)


def build_qc_pdf(
    workspaces: list[Path],
    output_pdf: Path,
    *,
    run_label: str | None = None,
) -> Path | None:
    """Compile a Slack-previewable multi-page QC PDF from existing `qc_report.html` plots.

    Pure Matplotlib (`PdfPages`) — requires no headless Chrome or external tools.
    Returns `output_pdf` if at least one cell summary was rendered, else `None`.
    """
    _, metas = build_run_summary_message(workspaces, run_label=run_label)
    all_cells = [(m, c) for m in metas for c in m["cells"]]
    if not all_cells:
        return None

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    output_pdf.parent.mkdir(parents=True, exist_ok=True)
    title_label = run_label or (metas[0]["experiment_id"] if len(metas) == 1 else f"{len(metas)} Experiments")

    with PdfPages(output_pdf) as pdf:
        # Page 1: Compact scorecard table across all experiments & cells
        fig, ax = plt.subplots(figsize=(11, 8.5))
        ax.axis("off")
        ax.text(
            0.02, 0.96, f"seqtoscore QC Summary — {title_label}",
            fontsize=15, fontweight="bold", color="#1a365d", va="top",
        )
        owners = sorted({m["owner"] for m in metas if m["owner"]})
        ax.text(
            0.02, 0.92,
            f"Experiments: {len(metas)}   |   Scored cells: {len(all_cells)}   |   Owner: {', '.join(owners) or 'n/a'}",
            fontsize=9.5, color="#4a5568", va="top",
        )

        col_labels = ["Experiment / Cell", "Scored", "Mis / Syn / Del", "LUT Rec", "Rep r", "Reads (Map%)", "Notes"]
        table_rows = []
        for m, c in all_cells:
            r_str = f"{c['rep_r_mean']:.3f}" if c["rep_r_mean"] is not None else "n/a"
            lut_str = f"{c['lut_pct']:.1f}%" if c["lut_pct"] is not None else "n/a"
            rd_str = (
                f"{c['total_reads']/1e6:.0f}M ({c['map_pct']:.0f}%)"
                if c["total_reads"] > 0 and c["map_pct"] is not None
                else "n/a"
            )
            msd = f"{c['n_missense']:,} / {c['n_synonymous']:,} / {c['n_del3nt']:,}"
            note = "; ".join(c["warnings"]) if c["warnings"] else ("OK (stds)" if c["n_standards"] else "OK")
            table_rows.append([
                f"{m['experiment_id']}\n  {c['cell']}",
                f"{c['n_scored']:,}",
                msd,
                lut_str,
                r_str,
                rd_str,
                note,
            ])

        tbl = ax.table(
            cellText=table_rows,
            colLabels=col_labels,
            loc="upper center",
            bbox=[0.01, max(0.08, 0.85 - 0.088 * (len(table_rows) + 1)), 0.98, min(0.77, 0.088 * (len(table_rows) + 1))],
            colWidths=[0.37, 0.07, 0.13, 0.07, 0.07, 0.12, 0.17],
        )
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(7.1)
        for (row_i, col_i), cell in tbl.get_celld().items():
            cell.set_edgecolor("#cbd5e0")
            if row_i == 0:
                cell.set_facecolor("#1a365d")
                cell.set_text_props(color="white", fontweight="bold")
            else:
                cell.set_facecolor("#f7fafc" if row_i % 2 == 0 else "white")
                cell.set_text_props(ha="left" if col_i in (0, 6) else "right")
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

        # Subsequent pages: 2x2 grid of embedded PNG QC plots per cell from qc_report.html
        for m, c in all_cells:
            qc_html: Path = c["qc_html"]
            if not qc_html.is_file():
                continue
            raw_html = qc_html.read_text(encoding="utf-8", errors="replace")
            matches = _IMG_B64_RE.findall(raw_html)
            if not matches:
                continue

            # Place up to 4 plots per landscape letter page
            for start in range(0, len(matches), 4):
                batch = matches[start : start + 4]
                nrows = 1 if len(batch) <= 2 else 2
                ncols = 1 if len(batch) == 1 else 2
                fig, axes = plt.subplots(nrows, ncols, figsize=(11, 8.5), squeeze=False)
                page_suffix = f" (part {start // 4 + 1})" if len(matches) > 4 else ""
                fig.suptitle(
                    f"{m['experiment_id']} — {c['cell']}{page_suffix}",
                    fontsize=12, fontweight="bold", color="#1a365d", y=0.98,
                )
                for idx_ax, ax_p in enumerate(axes.ravel()):
                    ax_p.axis("off")
                    if idx_ax < len(batch):
                        plot_title, b64_data = batch[idx_ax]
                        img = mpimg.imread(io.BytesIO(base64.b64decode(b64_data)), format="png")
                        ax_p.imshow(img)
                        ax_p.set_title(html_lib.unescape(plot_title), fontsize=9.5, color="#2d3748", pad=4)
                fig.tight_layout(rect=[0, 0, 1, 0.95])
                pdf.savefig(fig)
                plt.close(fig)

    return output_pdf


def post_slack_report(
    workspaces: list[Path],
    *,
    token: str,
    channel: str = DEFAULT_CHANNEL,
    run_label: str | None = None,
    extra_attachments: list[Path] | None = None,
    include_qc_pdf: bool = True,
    qc_pdf_path: Path | None = None,
    catalog_path: str | None = None,
    mention_channel: bool = True,
    include_rsync: bool = True,
    rsync_host: str | None = None,
    dry_run: bool = False,
) -> dict[str, Any]:
    """Format run summary, optionally build QC PDF, and post to Slack (or preview if dry_run)."""
    message, metas = build_run_summary_message(
        workspaces,
        run_label=run_label,
        catalog_path=catalog_path,
        mention_channel=mention_channel,
        include_rsync=include_rsync,
        rsync_host=rsync_host,
    )
    attachments: list[Path] = []

    if include_qc_pdf:
        safe_label = re.sub(r"[^A-Za-z0-9._-]+", "_", (run_label or metas[0]["experiment_id"]).strip())
        target_pdf = qc_pdf_path or (Path(workspaces[0]) / f"{safe_label}_qc_summary.pdf")
        built = build_qc_pdf(workspaces, target_pdf, run_label=run_label)
        if built is not None:
            attachments.append(built)

    for p in extra_attachments or []:
        ap = Path(p)
        if not ap.is_file():
            raise FileNotFoundError(f"Attachment not found: {ap}")
        attachments.append(ap)

    if dry_run:
        return {
            "dry_run": True,
            "channel": channel,
            "message": message,
            "attachments": [str(a) for a in attachments],
        }

    channel_id = resolve_channel_id(channel, token)

    # Post the main run summary message first so thread_ts is always available
    post_resp = _slack_json_call(
        "chat.postMessage",
        token,
        {"channel": channel_id, "text": message, "mrkdwn": True},
        http_method="POST",
    )
    ts = str(post_resp.get("ts", ""))

    uploaded: list[dict[str, Any]] = []
    for att in attachments:
        up = _upload_file_v2(
            att,
            token=token,
            channel_id=channel_id,
            title=att.name,
            thread_ts=ts or None,
        )
        uploaded.append({"file": str(att), "ok": bool(up.get("ok"))})

    return {
        "dry_run": False,
        "channel": channel,
        "channel_id": channel_id,
        "ts": ts,
        "message": message,
        "attachments": uploaded,
    }
