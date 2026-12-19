# dev/

Development process and project record. Everything here supports building the
project; none of it ships. The board mechanic is the `todo-board` skill; the
surrounding lifecycle (handoffs, reviews, closure promotion) is `project-system`.

## Layout

| Path | Holds |
|---|---|
| `TODO.base` | The open-work board, rendered live by Obsidian (Obsidian projects only) |
| `TODO.md` | The open-work board as a generated read-only table (non-Obsidian projects only; `todoboard render` writes it) |
| `LOG.md` | Historical closed-work ledger from before the persistent board; no longer appended |
| `tasks/` | The persistent board: `.board.yml`, one `t<NNN>/` folder per open task, and `_completed/<id>/` for closed tasks with their evidence |
| `drafts/` | Ephemeral task-backing notes: designs, reviews, audits, plans, handoffs -- pruned on ship or by age |
| `decisions/` | Decision records (context, alternatives, consequences) |
| `reviews/` | Periodic and milestone review summaries |
| `workflows/` | Reusable multi-stage process definitions |
| `scripts/` | Runnable developer scripts -- build, lint, profile, and exploratory one-offs |

Disposable scratch goes in the project-root `.tmp/` (gitignored), not under `dev/`.
Generated results, figures, and model outputs go in the project-root `output/`
(gitignored), not `dev/`. Shard `reviews/` into `<year>/` subfolders only if a
flat folder ever grows unwieldy.

## Development setup

Use R >= 4.1, Git, and the Quarto CLI. On Windows, install the matching Rtools when building
dependencies from source. Use a shell with this project's intended R installation; an active pixi
environment from another project can silently select a different R and library.

From the repository root, inspect the interpreter and library before installing or testing:

```powershell
Get-Command Rscript | Select-Object Source
Rscript --vanilla -e 'cat(R.version.string, "\n"); cat("R home:", R.home(), "\n"); print(.libPaths()); cat("cwd:", getwd(), "\n")'
quarto --version
```

If the selected R belongs to another project, open a shell outside that environment or explicitly
prepend the intended R `bin` directory to the process PATH. Do not install into the other project's
library. For example, use your installed R version in place of `<version>`:

```powershell
$env:PATH = "${env:ProgramFiles}\R\R-<version>\bin;$env:PATH"
```

On Windows, inherited `C.UTF-8` locale settings can cause R startup warnings. For check commands in
that shell, use the portable C locale without changing persistent user settings:

```powershell
$env:LC_ALL = 'C'
$env:LC_CTYPE = 'C'
$env:LANG = 'C'
```

Install development dependencies into the selected R's writable user library. The R package `quarto`
and the Quarto CLI are separate requirements; `DESCRIPTION` declares the package dependencies.

```r
install.packages(c("devtools", "lintr", "pkgdown", "rcmdcheck"))
devtools::install_deps(dependencies = TRUE, upgrade = "never")
devtools::install(build_vignettes = FALSE, upgrade = FALSE)
stopifnot(requireNamespace("quarto", quietly = TRUE))
```

Installing the current package matters for PSOCK workers and lint symbol resolution. Run the test,
lint, and check commands in `AGENTS.md`; use `document = FALSE` with `check_only()` when validating
without regenerating documentation. Package dependencies follow `DESCRIPTION` and the CI R matrix;
this repository does not promise an exactly locked research environment.

## Perturbation journal figures

For journal figures of the perturbed climate, run from the repository root:

```powershell
Rscript dev/scripts/perturbation-figures.R         # 20 realizations x 30 years, ~FULL_MIN min
Rscript dev/scripts/perturbation-figures.R smoke   # 4 realizations x 16 years, ~SMOKE_MIN min
```

The script loads the working-tree package, generates a calendar-year ensemble from the
Ntoum fixture, and applies fixed step, transient and stress-grid perturbations. It writes six
figures (PNG, PDF and plotted-data CSV), `captions.md`, `checks.md`, `run-info.txt` and the
interannual-variability tables to `output/perturbation-journal-figures/` (smoke: its `smoke/`
subdirectory). The ensemble is cached in `cache/` and reused while the script's generator
settings are unchanged; per-scenario summaries are rebuilt when the scenario settings,
`SUMMARY_VERSION` or the perturbation source files change, so a rerun that edits only figure
code takes about a minute. Delete `cache/` to force a full rerun. Background: board task t004.

## Agent activation

R package development does not require Brain. For the curated agent setup, install the knowledge and
infrastructure checkouts first and set persistent `BRAIN_ROOT` and `BRAIN_INFRA_ROOT` environment
variables to their respective checkout roots. Follow the infrastructure checkout's
`docs/machine-setup.md` for Python/Conda prerequisites and user-runtime installation. Do not commit
machine-specific roots here.

After those prerequisites, these PowerShell commands activate and inspect only this project, even
when the `brain` shell command is unavailable:

```powershell
if (!(Test-Path "$env:BRAIN_ROOT/wiki/index.md")) { throw 'Check BRAIN_ROOT' }
if (!(Test-Path "$env:BRAIN_INFRA_ROOT/brain.py")) { throw 'Check BRAIN_INFRA_ROOT' }
python "$env:BRAIN_INFRA_ROOT/brain.py" refresh --agent-system --project "$PWD"
python "$env:BRAIN_INFRA_ROOT/brain.py" status --agent-system --project "$PWD" --detail
```

The tracked `.agent-system/agent-manifest.yml` owns the project selection. `.agents/`
and `.github/agents/` are ignored links or generated projections; edit their canonical
sources instead. Start a fresh agent session after activation to verify discovery. A passing status
check establishes configuration compatibility, not execution by every runtime.

For the board CLI without an installed `todoboard` command, run the wrapper, which loads the
activated skill:

```powershell
python dev/scripts/todo.py --help
```

This repository retains its existing R layout without Copier adoption. There is no
`.copier-answers.yml`, so `copier update` is not a supported maintenance command.

## Board

`dev/tasks/` is the source of truth for open work -- one note per item, its
frontmatter the row and its body the working draft. The view is the only
per-project variable:

- **In Obsidian** -- open `TODO.base` for the Queue / Active / Backlog / Blocked
  views.
- **Outside Obsidian (agents, CLI)** -- read the notes in `tasks/` directly,
  sorted by their `queue:` field, or run `todoboard render` to regenerate the
  read-only `dev/TODO.md` table. That table is generated output; never hand-edit
  it.

Both views show the same lean columns: `ID` · `Item` · `Area` · `#` · `State`.

## Working rules

- **Admit before you track.** Add an item when work spans sessions, is
  substantial enough that its scope, progress, or decisions need tracking, or
  needs visibility beyond the current session. Small work fully explained by its
  diff and Git history creates no board item.
- **One note per item** at `tasks/t<NNN>/t<NNN>-<slug>.md`, with its evidence
  beside it. IDs are a project-local sequence (`t001`, `t002`, …) allocated by
  `todoboard add "<title>"`; never reuse one. Tasks t001–t004 were renumbered from
  the earlier timestamp IDs at adoption (2026-11-17) and keep them as `former_id`;
  `LOG.md` and older branch names still use timestamp IDs.
- **Body opens with a `> [!note] Overview`** -- What / Why / Effort, written for
  a reader who has forgotten the context: gloss every name, **What** = the change
  only, **Why** = what it costs to leave it undone, **Effort** = the shape of the
  work and its main unknown.
- **`## Progress` follows the Overview** -- a flat `- [ ]` / `- [x]` checklist,
  one line per step, no nesting, about seven steps at most. A ticked step names
  what it produced; a `blocked` item states what must clear in one italic line
  under the heading. It is evidence for a reader, not a state source: an
  all-ticked list never flips `status:` and never closes the item. Everything
  after it is free-form working draft, `## Refs` by convention for pointers.
- **State = the `status` field** -- `backlog` (default) · `active` · `blocked`.
  Completeness is not a frontmatter field; it lives in `## Progress`.
  Items sort by `queue` (lowest first, unranked last).
- **Long-form backing material lives in the task folder**, pointed at by the
  note's `doc:` field -- not inlined into the task note.
- **Closing = `todoboard done <id> --result "..."`** -- records the result and
  moves the task folder to `tasks/_completed/<id>/`, keeping its evidence. Board
  edits are committed on `main`; implementation branches never carry them.
- **Handoffs are self-contained.** A note handed to another session or runtime
  states objective, state, decisions, location, validation, next action, and
  blockers.
- **Record exact validation** -- the commands run and their outcomes.
- **Log shipped features in the root changelog** (`CHANGELOG.md`, or `NEWS.md`
  for R packages) -- feature-level entries only, linking `decisions/` for the
  detail. It is not a `dev/` file; it lives at the project root.

Create optional folders only when first needed.
