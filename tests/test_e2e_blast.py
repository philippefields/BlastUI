"""
End-to-end test: build the command with the app's prepare_for_blast_command, run it with the
real BLAST executables from src/bin and parse the results with BlastParser.
Skipped when the BLAST executables are not available.
"""
import importlib.util
import subprocess
from pathlib import Path

import pytest
import streamlit as st

from scripts import utils
from scripts.blast_parser import BlastParser

REPO_ROOT = Path(__file__).resolve().parent.parent
BLASTN = REPO_ROOT / 'src' / 'bin' / 'blastn'
MAKEBLASTDB = REPO_ROOT / 'src' / 'bin' / 'makeblastdb'
PAGE_PATH = REPO_ROOT / 'src' / 'pages' / '2 Blast Query.py'

pytestmark = pytest.mark.skipif(
    not (BLASTN.exists() and MAKEBLASTDB.exists()),
    reason='BLAST executables not found in src/bin')


def load_blast_query_page():
    spec = importlib.util.spec_from_file_location('blast_query_page_e2e', PAGE_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def blast_env(tmp_path, monkeypatch):
    """
    Create two small nucleotide databases with unique (non repetitive, DUST resistant) sequences.
    """
    # Unique sequences so that the default DUST filtering of recent BLAST versions keeps them
    (tmp_path / 'db3.fasta').write_text('>genomeC_NODE_1\nATGCGTACGTAGCTAGCTAGCATCGATCGATCGATCGTAGCTAG\n')
    (tmp_path / 'db4.fasta').write_text('>genomeD_NODE_1\nTGCATGCTAGCTAGATCGATCGATCGTAGCTAGCTAGCATCG\n')

    for name in ('db3', 'db4'):
        db_dir = tmp_path / 'BlastDatabases' / name
        db_dir.mkdir(parents=True)
        subprocess.run([str(MAKEBLASTDB),
                        '-in', str(tmp_path / f'{name}.fasta'),
                        '-input_type', 'fasta',
                        '-parse_seqids',
                        '-dbtype', 'nucl',
                        '-out', str(db_dir / 'blastdb'),
                        '-title', name,
                        '-hash_index'], check=True, capture_output=True)
        utils.write_db_metadata(db_dir, 'nucl')

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(st, 'session_state', {'blast_exec': {'blastn': str(BLASTN)}})
    return [Path('./BlastDatabases/db3/blastdb'), Path('./BlastDatabases/db4/blastdb')]


def test_multi_db_blastn_end_to_end(blast_env):
    page = load_blast_query_page()

    out_file, cmd = page.prepare_for_blast_command(
        query='ATGCGTACGTAGCTAGCTAGCATCG',
        blast_mode='blastn',
        dbs=blast_env,
        threads=1,
        task='blastn',
        evalue=10,
        max_target_seqs=500)

    subprocess.run(cmd, check=True, capture_output=True, text=True)

    st.session_state['dbs'] = blast_env
    page.write_metadata(out_file, {'task': 'blastn', 'evalue': '10'})

    parser = BlastParser(Path(out_file))

    assert parser.program == 'blastn'
    assert parser.metadata['params']['database'] == 'db3, db4'
    # Hits are found in both databases. The test databases have no annotation fields in the
    # headers, so the species/phylum/source_seq_id columns are empty
    assert set(parser.df['hit_id']) == {'genomeC_NODE_1', 'genomeD_NODE_1'}
    assert (parser.df['species'] == '').all()
