# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

BlastUI is a Streamlit web app that runs BLAST+ queries locally against user-built sequence databases. The app can download the BLAST+ executables itself, build BLAST databases from uploaded FASTA files, run blastn/blastp/blastx/tblastn/tblastx, and visualize/filter/export results. It works entirely offline apart from the BLAST download.

## Commands

Dependency management is migrating from conda (`environment.yaml`, legacy) to **uv** (`pyproject.toml`, `uv.lock`, `.python-version` = 3.12).

```bash
uv sync                      # install dependencies (dev group includes pytest)
uv run python src/run_app.py # run the app (entry point; chdirs into src/ and launches Streamlit on port 8501)
uv run pytest                # run the test suite (tests/ at the repo root)
uv run pytest tests/test_utils.py::test_required_dbtype  # run a single test
```

Alternative dev run (equivalent): `cd src && uv run streamlit run Home.py`.

There is no lint configuration. The test suite in `tests/` covers the pure logic (parser, command building, db metadata, contig filtering); `tests/test_e2e_blast.py` runs a real multi-database blastn with the bundled `src/bin` executables and is skipped if they are absent.

Packaging a standalone executable (PyInstaller):
```bash
cd src
pip install pyinstaller
pyinstaller --clean -y create_package.spec
```
The output must contain `.streamlit/`, `pages/`, and `scripts/` folders at the top level or the app won't work.

## Architecture

### Layout

Everything the app runs from lives in `src/`. `src/run_app.py` is the executable entry point: it `os.chdir`s into `src/` and starts Streamlit programmatically (a modified copy of `streamlit.web.cli`'s run, needed so it works after PyInstaller freezing). `src/Home.py` is the Streamlit entry script; the multipage app is in `src/pages/` (1 Manage Databases, 2 Blast Query, 3 Results, 4 Analysis, 5 Help). Business logic is in `src/scripts/`.

**The app's working directory must be `src/`.** All data paths are relative: `./BlastDatabases/<db>/blastdb*` (BLAST database files), `./Analysis/` (query FASTAs and result TSVs), `./bin/` (downloaded BLAST executables). These folders are created at runtime and gitignored.

### BLAST executable resolution

`utils.get_programs_path()` looks for all 8 required executables (blastn, blastp, blastx, tblastn, tblastx, makeblastdb, makembindex, tblastn_vdb) first in `./bin`, then in `$PATH`. All must be found in the *same* directory, otherwise it returns `None` (to avoid mixing versions). The result is cached in `st.session_state['blast_exec']`; `BlastDownloader` (scripts/blast_downloader.py) fetches the latest BLAST+ from NCBI, verifies md5, and extracts into `./bin`.

### BLAST query lifecycle (pages/2 Blast Query.py)

This is the most intricate flow — a `subprocess.Popen` lives across multiple Streamlit reruns via `st.session_state`:
1. "Blast query" button validates the query (duplicate headers/sequences), builds the command via `prepare_for_blast_command()`, stores it in `st.session_state['command_to_run']`, and calls `st.experimental_rerun()`.
2. On the next run the command is Popen'd; `process`/`process_pid` are stored in session state.
3. Subsequent runs block on `p.communicate()` (spinner) until BLAST finishes, then parse results and set `switch_to_result_page`.
"Stop process" kills the whole process group via psutil (`kill_process_group`).

### Results format contract

BLAST is run with `-outfmt 7` using a **fixed 24-field column order** in `prepare_for_blast_command()`. That order must match the key order of `BlastParser.pd_columns_dtypes` in `scripts/blast_parser.py` — the TSV is read with `header=None` and columns are assigned positionally. Changing one without the other silently corrupts the data. The 24th field is `stitle` (the subject header description, everything after the ID); legacy result files without it parse with `stitle` = `''`.

After BLAST finishes, `write_metadata()` appends a `# [PARAMS] ... # [END PARAMS]` comment block to the result TSV recording the search parameters. `BlastParser._read_metadata()` parses the comment lines (BLAST banner, per-query hit counts, params) and the TSV body. `load_analysis()` is `@st.cache_data`-wrapped and its result is kept in `st.session_state['blast_parser']` for the Results/Analysis pages.

### Header annotation convention (hit_id / species / phylum / source_seq_id)

Databases are built from FASTA headers of the form `>unique_id species=...|phylum=...|source_seq_id=...` (fields in any order, values may be empty). `MakeBlastDB.generate_multifasta()` (scripts/makeblastdb.py) **validates** this format before building (all three keys must be present; headers are never modified) and aborts the build listing every offending header, unless the user checks "Skip header validation". BLAST is run with `-parse_seqids`, so the ID part comes back in `saccver` and the description in `stitle`.

`BlastParser._parse_csv()` derives the display columns from this: `hit_id` (the subject ID), and `species` / `phylum` / `source_seq_id` parsed from `stitle` with per-key regexes (missing → `''`, which is what happens for skip-validation and legacy databases). It also keeps the legacy `strain` / `node` split of `saccver` on `_NODE_` (old databases built with the former auto-renaming); `hit_id` recombinces them (`strain` + `_NODE_` + `node`) so old results still display correctly. The `df` property (the table shown) exposes `hit_id, species, phylum, source_seq_id` instead of `strain, node`; the "multiple hits" analysis groups by `species`, and FASTA downloads emit the full DB header (`>{hit_id} {stitle}`).

### Other notable pieces

- `scripts/blast_parser.py` also contains `Alignment` (reconstructs BLAST-style text alignments from qseq/sseq, with per-program frame multipliers for translated programs) and `plot_alignments()` (alignment visualization, an Altair chart rendered with `st.altair_chart`; altair comes with Streamlit).
- `scripts/substitution_matrix.py` provides BLOSUM/PAM matrices used for the alignment midline.
- `scripts/analysis/` holds user-facing analyses (multiple hits per species, stop codon detection) called from the Analysis page.
- `utils.resource_path()` resolves static assets for both dev and PyInstaller (`sys._MEIPASS`).
- `utils.fragile` is a context manager that lets you break out of a `with` block by raising `fragile.Break` — used to skip the rest of a Streamlit tab.
- Results tables use `st_aggrid.AgGrid` (streamlit-aggrid, recently bumped 0.3.3 → 1.x); downloads (xlsx/csv/fasta/alignments) are done via base64 `components.html` links rendered into a dedicated bottom container (`download_component_container`) to avoid page shifting.
- The Blast Query page supports **multiple databases**: each db's type (nucl/prot) is persisted in `BlastDatabases/<db>/metadata.json` (written at creation, `utils.write_db_metadata`) and validated against the selected BLAST mode (`utils.required_dbtype`) before running; legacy dbs without metadata pass through. BLAST+ 2.17 receives the databases as a space-separated list inside a *single* `-db` argument (`-db "db1 db2"`) — repeated `-db` flags or extra positional args are rejected. Note db names containing spaces cannot be combined in a multi-db search for the same reason.
- `main.py` at the repo root is a leftover uv-init stub, not part of the app.
