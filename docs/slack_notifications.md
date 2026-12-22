# Slack Run Summaries (`#ngs_sequencing`)

`seqtoscore notify-slack` compiles a concise per-run summary (scored variants, LUT recovery, replicate Pearson *r*, mapping rates, and QC warnings) plus a **native Slack-previewable multi-page QC PDF** (built directly from each cell's `qc/qc_report.html` plots using pure Matplotlib — no headless browser needed) and posts them to `#ngs_sequencing` using a dedicated lab **Slack Bot Token** (`xoxb-...`).

---

## 1. One-Time Lab Admin Setup (Create `SeqToScore Bot`, ~3 Minutes)

Only one person in the lab needs to do this once:

1. Go to **[https://api.slack.com/apps](https://api.slack.com/apps)** → **Create New App** → **From scratch**.
   - **App Name:** `SeqToScore Bot`
   - **Workspace:** Fowler Lab Slack workspace
2. In the left sidebar, open **OAuth & Permissions** → **Scopes** → **Bot Token Scopes** and add:
   - `chat:write` — post run summary messages
   - `files:write` — attach QC PDF / PNG reports natively in Slack
   - `channels:read` *(optional)* — resolves `#ngs_sequencing` automatically to its channel ID (you can omit this scope if users store the channel ID `C...` directly)
   - `groups:read` *(only if `#ngs_sequencing` is a private channel and you want name lookup)*
3. Click **Install to Workspace** → **Allow**, then copy the **Bot User OAuth Token** (starts with `xoxb-...`).
4. In Slack, open `#ngs_sequencing` and run:
   ```text
   /invite @SeqToScore Bot
   ```
5. Share the `xoxb-...` token (and `#ngs_sequencing`'s Channel ID, found by clicking the channel name → bottom of the *About* tab, e.g. `C0123456789`) privately with lab members via 1Password / lab wiki. **Never commit the token to Git.**

> **Security:** Because the bot only holds `chat:write` and `files:write` and is only invited to `#ngs_sequencing`, it cannot read DMs, private channels, or workspace message history, and can be rotated or revoked in one click at `api.slack.com/apps`.

---

## 2. One-Time Per-User Setup (~1 Minute)

Run this once on your laptop (or any machine with outbound HTTPS access — note that cluster compute nodes generally have no internet access):

```bash
mkdir -p ~/.config/seqtoscore
chmod 700 ~/.config/seqtoscore
printf '%s\n' 'xoxb-PASTE-LAB-BOT-TOKEN-HERE' > ~/.config/seqtoscore/slack_bot_token
chmod 600 ~/.config/seqtoscore/slack_bot_token

# Optional (recommended if bot doesn't have channels:read):
printf '%s\n' 'C0123456789' > ~/.config/seqtoscore/slack_channel
```

Environment variable alternatives (useful for CI or shared scripts):
- `SEQTOSCORE_SLACK_BOT_TOKEN` (or `SLACK_BOT_TOKEN`)
- `SEQTOSCORE_SLACK_TOKEN_FILE` (path to a `chmod 640` group-only token file)
- `SEQTOSCORE_SLACK_CHANNEL` (channel name `#ngs_sequencing` or channel ID `C...`)

---

## 3. Usage (Preview First, Then Send)

`notify-slack` defaults to **safe dry-run preview mode** — it never posts unless `--send` is explicitly passed:

```bash
# Preview the exact message and compile the combined multi-page QC PDF
MPLCONFIGDIR=/tmp/mpl_cache uv run seqtoscore notify-slack \
  /path/to/20261217_dfowler_EGFR_SB1_abundance_HSP90i \
  /path/to/20261217_dfowler_RET_SB2_abundance_DMSO \
  /path/to/20261217_dfowler_F8_MAVE2_sortseq_antiA2-antiC1 \
  --run-label 20261217 \
  --catalog-path /net/fowler/vol1/shared/pipeline_outputs/experiments.html

# Post to #ngs_sequencing after confirming the preview
MPLCONFIGDIR=/tmp/mpl_cache uv run seqtoscore notify-slack \
  /path/to/20261217_dfowler_EGFR_SB1_abundance_HSP90i \
  /path/to/20261217_dfowler_RET_SB2_abundance_DMSO \
  /path/to/20261217_dfowler_F8_MAVE2_sortseq_antiA2-antiC1 \
  --run-label 20261217 \
  --catalog-path /net/fowler/vol1/shared/pipeline_outputs/experiments.html \
  --send
```

Additional flags:
- `--attach path/to/extra_report.pdf` (repeatable) — attach custom benchmark or run PDFs alongside the auto-generated QC PDF.
- `--no-qc-pdf` — post the text summary only without compiling a QC PDF.
- `--qc-pdf-out /tmp/20261217_qc.pdf` — save the compiled QC PDF to an explicit local path (useful when experiment folders are staged locally or read-only).
- `--no-channel-mention` — omit the default `@channel` (`<!channel>`) prefix (e.g. for retrospective backfills or tests).
- `--rsync-host <host>` — override the SSH host used in copy-pasteable `rsync -avhP <host>:<cluster_path> .` blocks (default: `nexus.gs.washington.edu`, also configurable via `SEQTOSCORE_RSYNC_HOST`, `FOWLERLAB_RSYNC_HOST`, or `~/.config/fowlerlab/rsync_host`). Automatically included for cluster output paths (`/net/...`, `/gscratch/...`, `/projects/...`).
- `--no-rsync` — omit copy-pasteable `rsync` download commands and print bare cluster paths instead.

### Opting Out of Agent Prompts

When running `seqtoscore` via an AI agent (per `AGENTS.md`), if no Slack bot token is configured, the agent will prompt you **once** with these setup instructions. If you decline, it touches `~/.config/seqtoscore/slack_prompted` so future runs will not ask again. Delete that file anytime if you later decide to enable notifications.
