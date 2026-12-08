# Multi-database BLAST queries

## Context

Currently the Blast Query page lets the user pick exactly **one** BLAST database (a `selectbox` in `choose_database()`, `src/pages/2 Blast Query.py:85`), and the blast command is built with a single `-db` argument. The user wants to submit a query against **multiple databases at once** — BLAST+ natively accepts several space-separated `-db` arguments, so this is a UI + command-building change, plus (per user decision) persisting each database's type (nucl/prot) so the app can validate selections against the chosen BLAST mode instead of only surfacing BLAST's runtime error.

Scope of the single-db assumption (verified by grep — it does not extend beyond these files):
- `src/pages/2 Blast Query.py` — `choose_database()`, `st.session_state['db']` (lines 94, 118, 609–610, 638, 665, 732–744), `prepare_for_blast_command(db=...)`, `write_metadata()`.
- `src/scripts/blast_parser.py` — `_read_metadata()` regex for the `# database:` params line (line 364). The BLAST banner line `# Database: (.+)` (line 378) already captures the whole line and `blast_db` is never displayed, so no change needed there.
- `src/pages/1 Manage Databases.py` — where the dbtype is known at creation time (`st.session_state['dbtype']`) but currently not persisted.

Results/Analysis pages are unaffected: hits from different databases all land in the same TSV, and the `strain`/`node` split comes from the `_NODE_` header convention, independent of the DB.

## Changes

### 1. `src/scripts/utils.py` — db metadata helpers

Add three small helpers (reused by both pages):

- `write_db_metadata(db_dir: Path, dbtype: str)` — writes `BlastDatabases/<db>/metadata.json` with `{"dbtype": "nucl" | "prot"}`.
- `read_db_metadata(db_dir: Path) -> dict | None` — returns the dict, or `None` if the file is missing/corrupt (pre-existing databases).
- `required_dbtype(blast_mode: str) -> str` — mapping: `blastn`/`blastx`/`tblastn` → `nucl`; `blastp`/`tblastx` → `prot`.

The file lives *inside* the DB folder, so the existing rename flow (`old_db_path.rename(new_db_path)`, `1 Manage Databases.py:127`) and delete flow carry it automatically — no changes there.

### 2. `src/pages/1 Manage Databases.py` — persist type at creation

- After `makeblastdb.run()` succeeds (line ~241), call `utils.write_db_metadata(Path('./BlastDatabases', st.session_state['new_db_name']), st.session_state['dbtype'])`.
- In the "Manage Databases" tab list (line ~104), read `utils.read_db_metadata()` per folder and show the type next to each name (e.g. `my_database (nucleotide)`); show `(type unknown)` when metadata is absent.

### 3. `src/pages/2 Blast Query.py` — multi-select + validation

- **`choose_database()` → `choose_databases()`**: same folder scan, but options get a type label from `utils.read_db_metadata()` (`name (nucleotide)` / `name (protein)` / `name (type unknown)`). Use `st.multiselect('Select Blast Databases', dbs, default=previous_selection)` instead of `selectbox` (preserves the previous selection via `st.session_state.get('dbs')`). Returns `list[Path]` of `./BlastDatabases/<name>/blastdb` — empty list when no databases exist (caller already warns + stops at line 612–614).
- **Session state**: replace `st.session_state['db']` with `st.session_state['dbs']` (list of Paths) at lines 609–610 and 638.
- **Blast button validation** (before `prepare_for_blast_command`, ~line 642):
  - If `st.session_state['dbs']` is empty (multiselect allows deselecting everything): `st.warning('Please select at least one database!')` + `st.stop()`.
  - Type check: for each selected db with *known* metadata, compare `read_db_metadata(...)['dbtype']` against `utils.required_dbtype(st.session_state.blast_mode)`; on mismatch, `st.error(...)` listing the incompatible database names + `st.stop()`. Databases with no metadata are allowed through (BLAST's existing runtime error handling still catches real mismatches).
- **`prepare_for_blast_command()`** (line 20): signature `db: str` → `dbs: list[Path]`; build the command with one quoted path per db: `... -db "db1" "db2" ...`. `shlex.split` yields `['-db', 'db1', 'db2']`, exactly what BLAST+ expects. Everything else (query file naming, outfmt, kwargs) unchanged.
- **`write_metadata()`** (line 108): write one line `# database:db1, db2` (comma-joined names).
- **Error hints** (lines 732–744): the "requires a nucleotide/protein database" messages should list all selected db names (`', '.join(p.parent.name for p in st.session_state['dbs'])`) instead of the single `Path(st.session_state["db"]).parent.name`.

### 4. `src/scripts/blast_parser.py` — params regex

`_read_metadata()` line 364: widen the value class from `[\w ]*` to `[\w ,]*` so the comma-joined `# database:db1, db2` line is parsed (it's displayed verbatim in `show_about()`, `3 Results.py:518–525`).

## Test suite (new `tests/` folder at repo root)

The repo has no tests. Add pytest as a dev dependency (`[dependency-groups] dev = ["pytest"]` in `pyproject.toml`, then `uv sync` updates `uv.lock`). Run with `uv run pytest`.

```
tests/
  conftest.py            # inserts src/ into sys.path so `scripts.*` imports work; shared fixtures
  test_utils.py          # required_dbtype mapping; write_db_metadata/read_db_metadata round-trip,
                         # missing file -> None, corrupt file -> None (tmp_path)
  test_blast_parser.py   # _read_metadata on a synthetic TSV (BLAST banner + PARAMS block,
                         # including the comma-joined `# database:db1, db2` line);
                         # EmptyCSVError on empty file; _parse_csv strain/_NODE_ split and
                         # query_title expansion; Alignment.align() for a blastn row and a
                         # protein row (midline, headers)
  test_makeblastdb.py    # MakeBlastDB._worker_rem_contigs (filters short contigs, raises when
                         # none left) and _rename_fasta_headers (header format)
  test_blast_query.py    # imports the page via importlib (filename has a space);
                         # prepare_for_blast_command with multiple dbs -> cmd contains
                         # ['-db', db1, db2] in order, query file written under tmp cwd;
                         # write_metadata writes the comma-joined database line;
                         # duplicated_headers / duplicated_sequences
```

Notes:
- Page module import: `importlib.util.spec_from_file_location('blast_query_page', 'src/pages/2 Blast Query.py')` — the module top-level imports are runtime-safe (no `main()` side effects).
- `prepare_for_blast_command` / `write_metadata` read `st.session_state`: in tests, `monkeypatch.setattr(st, 'session_state', {...})` with a plain dict, and `monkeypatch.chdir(tmp_path)` so `./Analysis/` files land in a temp dir. These functions only *build* the command — BLAST is never executed.
- No test requires BLAST binaries or a running Streamlit app.

## Out of scope

- No change to `BlastParser` data parsing, `Alignment`, bokeh plotting, or the query subprocess lifecycle (`command_to_run` → Popen → `communicate()`).
- No backfill of metadata for pre-existing databases (they show as "type unknown" and rely on BLAST's runtime check).

## Verification

1. `uv sync && uv run pytest` — full test suite passes.
2. Manual end-to-end: `uv run python src/run_app.py` (from repo root; app serves on port 8501).
2. **Manage Databases**: create two small nucleotide DBs and one protein DB from tiny FASTA files; confirm the type labels appear in the list and `metadata.json` exists in each folder. Rename one → type label survives.
3. **Blast Query**:
   - Select both nucleotide DBs with BLASTN, run a short query → results page loads, "Parameters" block shows `database: db1, db2`, hits from both DBs appear.
   - Select a protein DB under BLASTN → blocked by the new validation error naming the incompatible DB, nothing runs.
   - Switch to BLASTP with the protein DB (+ a second prot DB) → runs.
   - Deselect all databases → "Please select at least one database!" warning.
4. **Legacy DB**: delete a `metadata.json` by hand, refresh → db shows `(type unknown)`, still selectable, and a genuine type mismatch still surfaces via the (updated) BLAST error hint.
