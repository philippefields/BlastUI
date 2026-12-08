import importlib.util
from pathlib import Path

import pytest
import streamlit as st

PAGE_PATH = Path(__file__).resolve().parent.parent / 'src' / 'pages' / '2 Blast Query.py'


def load_blast_query_page():
    """
    Import the blast query page as a module. The filename contains a space, so it cannot be
    imported with a regular import statement.
    """
    spec = importlib.util.spec_from_file_location('blast_query_page', PAGE_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='module')
def blast_query():
    return load_blast_query_page()


def test_prepare_for_blast_command_multiple_dbs(tmp_path, monkeypatch, blast_query):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(st, 'session_state', {'blast_exec': {'blastn': '/usr/bin/blastn'}})

    out_file, cmd = blast_query.prepare_for_blast_command(
        query='ACGT',
        blast_mode='blastn',
        dbs=[Path('./BlastDatabases/db1/blastdb'), Path('./BlastDatabases/db2/blastdb')],
        threads=2,
        evalue=10,
        max_target_seqs=500)

    assert cmd[0] == '/usr/bin/blastn'

    # The databases are passed as a space separated list inside a single -db argument
    # (Path drops the leading './', as in the original single-db command)
    db_index = cmd.index('-db')
    assert cmd[db_index + 1] == 'BlastDatabases/db1/blastdb BlastDatabases/db2/blastdb'

    assert cmd[cmd.index('-evalue') + 1] == '10'
    assert cmd[cmd.index('-max_target_seqs') + 1] == '500'
    assert cmd[cmd.index('-num_threads') + 1] == '2'

    # The query is written to a fasta file in ./Analysis, a header is added if missing
    query_files = list(Path('Analysis').glob('*_query.fasta'))
    assert len(query_files) == 1
    assert query_files[0].read_text() == '>Query_1\nACGT'

    # The results file is only created by blast itself
    assert not Path(out_file).exists()


def test_prepare_for_blast_command_single_db(tmp_path, monkeypatch, blast_query):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(st, 'session_state', {'blast_exec': {'blastp': '/usr/bin/blastp'}})

    out_file, cmd = blast_query.prepare_for_blast_command(
        query='>my_query\nACDEF',
        blast_mode='blastp',
        dbs=[Path('./BlastDatabases/db1/blastdb')],
        threads=1)

    db_index = cmd.index('-db')
    assert cmd[db_index + 1] == 'BlastDatabases/db1/blastdb'

    # The query already has a header, it is not duplicated
    query_files = list(Path('Analysis').glob('*_query.fasta'))
    assert query_files[0].read_text() == '>my_query\nACDEF'


def test_write_metadata_lists_all_databases(tmp_path, monkeypatch, blast_query):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(st, 'session_state', {
        'dbs': [Path('./BlastDatabases/db1/blastdb'), Path('./BlastDatabases/db2/blastdb')]})

    results = tmp_path / 'results.tsv'
    results.write_text('# BLASTN 2.17.0+\n')

    blast_query.write_metadata(results, {'evalue': '10'})

    content = results.read_text()
    assert '# [PARAMS]' in content
    assert '# database:db1, db2' in content
    assert '# evalue:10' in content
    assert '# [END PARAMS]' in content


def test_duplicated_headers(blast_query):
    assert blast_query.duplicated_headers('>a\nACGT\n>b\nTTTT\n') is None
    assert blast_query.duplicated_headers('>a\nACGT\n>a\nTTTT\n') == ['a']


def test_duplicated_sequences(blast_query):
    assert blast_query.duplicated_sequences('>a\nACGT\n>b\nTTTT\n') is None
    assert blast_query.duplicated_sequences('>a\nACGT\n>b\nACGT\n') == {'ACGT': ['a', 'b']}
