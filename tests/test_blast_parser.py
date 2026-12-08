from pathlib import Path

import altair as alt
import pandas as pd
import pytest

from scripts.blast_parser import Alignment, BlastParser, EmptyCSVError

# Real blastn 2.17.0+ output (outfmt 7) of a query run against two databases
# with the command line used by the app, plus the PARAMS block appended by write_metadata().
MULTI_DB_RESULT = """# BLASTN 2.17.0+
# Query: query4
# Database: db3 db4
# Fields: query acc.ver, subject acc.ver, identical, % identity, query length, alignment length, % query coverage per hsp, gaps, gap opens, mismatches, positives, % positives, q. start, q. end, s. start, s. end, query frame, sbjct frame, score, evalue, bit score, query seq, subject seq
# 3 hits found
query4\tgenomeC_NODE_1\t25\t100.000\t25\t25\t100\t0\t0\t0\t25\t100.00\t1\t25\t1\t25\t1\t1\t50\t1.55e-11\t46.4\tATGCGTACGTAGCTAGCTAGCATCG\tATGCGTACGTAGCTAGCTAGCATCG
query4\tgenomeD_NODE_1\t18\t100.000\t25\t18\t72\t0\t0\t0\t18\t100.00\t8\t25\t25\t42\t1\t1\t36\t9.75e-08\t33.7\tCGTAGCTAGCTAGCATCG\tCGTAGCTAGCTAGCATCG
query4\tgenomeD_NODE_1\t11\t100.000\t25\t11\t44\t0\t0\t0\t11\t100.00\t13\t23\t14\t4\t1\t-1\t22\t6.15e-04\t21.1\tCTAGCTAGCAT\tCTAGCTAGCAT
# BLASTN 2.17.0+
# Query: query5
# Database: db3 db4
# Fields: query acc.ver, subject acc.ver, identical, % identity, query length, alignment length, % query coverage per hsp, gaps, gap opens, mismatches, positives, % positives, q. start, q. end, s. start, s. end, query frame, sbjct frame, score, evalue, bit score, query seq, subject seq
# 2 hits found
query5\tgenomeD_NODE_1\t25\t100.000\t25\t25\t100\t0\t0\t0\t25\t100.00\t1\t25\t1\t25\t1\t1\t50\t1.55e-11\t46.4\tTGCATGCTAGCTAGATCGATCGATC\tTGCATGCTAGCTAGATCGATCGATC
query5\tgenomeC_NODE_1\t19\t95.000\t25\t20\t76\t1\t1\t0\t19\t95.00\t7\t25\t44\t25\t1\t-1\t31\t4.15e-06\t29.2\tCTAGCTA-GATCGATCGATC\tCTAGCTACGATCGATCGATC
# [PARAMS]
# database:db3, db4
# evalue:10
# max_target_seqs:500
# [END PARAMS]
"""


def make_result_file(tmp_path, content: str) -> Path:
    file = tmp_path / 'results.tsv'
    file.write_text(content)
    return file


def test_read_metadata(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, MULTI_DB_RESULT))

    assert parser.program == 'blastn'
    assert parser.metadata['version'] == '2.17.0+'
    assert parser.metadata['blast_db'] == 'db3 db4'
    assert parser.queries == [
        {'query_title': 'query4', 'hits': 3},
        {'query_title': 'query5', 'hits': 2},
    ]


def test_read_metadata_params_with_multiple_databases(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, MULTI_DB_RESULT))

    # The comma-joined database list written by write_metadata() must survive the round trip
    assert parser.metadata['params']['database'] == 'db3, db4'
    assert parser.metadata['params']['evalue'] == '10'
    assert parser.metadata['params']['max_target_seqs'] == '500'


# Result of a database created with auto-renaming off: the headers keep the original names
NO_NODE_RESULT = """# BLASTN 2.17.0+
# Query: query4
# Database: db5
# Fields: query acc.ver, subject acc.ver, identical, % identity, query length, alignment length, % query coverage per hsp, gaps, gap opens, mismatches, positives, % positives, q. start, q. end, s. start, s. end, query frame, sbjct frame, score, evalue, bit score, query seq, subject seq
# 2 hits found
query4\tmyGenome1\t25\t100.000\t25\t25\t100\t0\t0\t0\t25\t100.00\t1\t25\t1\t25\t1\t1\t50\t1.55e-11\t46.4\tATGCGTACGTAGCTAGCTAGCATCG\tATGCGTACGTAGCTAGCTAGCATCG
query4\tmyGenome2\t18\t100.000\t25\t18\t72\t0\t0\t0\t18\t100.00\t8\t25\t25\t42\t1\t1\t36\t9.75e-08\t33.7\tCGTAGCTAGCTAGCATCG\tCGTAGCTAGCTAGCATCG
# [PARAMS]
# database:db5
# [END PARAMS]
"""

# A multi-database search can mix hits from a renamed and a non-renamed database
MIXED_NODE_RESULT = """# BLASTN 2.17.0+
# Query: query4
# Database: db3 db5
# Fields: query acc.ver, subject acc.ver, identical, % identity, query length, alignment length, % query coverage per hsp, gaps, gap opens, mismatches, positives, % positives, q. start, q. end, s. start, s. end, query frame, sbjct frame, score, evalue, bit score, query seq, subject seq
# 2 hits found
query4\tgenomeC_NODE_1\t25\t100.000\t25\t25\t100\t0\t0\t0\t25\t100.00\t1\t25\t1\t25\t1\t1\t50\t1.55e-11\t46.4\tATGCGTACGTAGCTAGCTAGCATCG\tATGCGTACGTAGCTAGCTAGCATCG
query4\tmyGenome2\t18\t100.000\t25\t18\t72\t0\t0\t0\t18\t100.00\t8\t25\t25\t42\t1\t1\t36\t9.75e-08\t33.7\tCGTAGCTAGCTAGCATCG\tCGTAGCTAGCTAGCATCG
# [PARAMS]
# database:db3, db5
# [END PARAMS]
"""

# Result of a database whose headers carry the annotation fields
# (">unique_id species=...|phylum=...|source_seq_id=..."): the 24th field (stitle)
# contains the description of the header, after the ID
STITLE_RESULT = """# BLASTN 2.17.0+
# Query: query4
# Database: db6
# 2 hits found
query4\tuid1\t25\t100.000\t25\t25\t100\t0\t0\t0\t25\t100.00\t1\t25\t1\t25\t1\t1\t50\t1.55e-11\t46.4\tATGCGTACGTAGCTAGCTAGCATCG\tATGCGTACGTAGCTAGCTAGCATCG\tspecies=Escherichia|phylum=Proteobacteria|source_seq_id=S1
query4\tuid2\t18\t100.000\t25\t18\t72\t0\t0\t0\t18\t100.00\t8\t25\t25\t42\t1\t1\t36\t9.75e-08\t33.7\tCGTAGCTAGCTAGCATCG\tCGTAGCTAGCTAGCATCG\tspecies=|phylum=Bacteroidetes|source_seq_id=S2
# [PARAMS]
# database:db6
# [END PARAMS]
"""


def test_empty_file_raises(tmp_path):
    with pytest.raises(EmptyCSVError):
        BlastParser(make_result_file(tmp_path, ''))


def test_parse_csv_splits_strain_and_node(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, MULTI_DB_RESULT))

    # Hits from both databases are in the same dataframe
    assert len(parser.whole_df) == 5
    assert set(parser.whole_df['strain']) == {'genomeC', 'genomeD'}
    assert (parser.whole_df['node'] == '1').all()
    # hit_id is the subject ID as it appears in the database (strain + node)
    assert set(parser.df['hit_id']) == {'genomeC_NODE_1', 'genomeD_NODE_1'}

    # The query title of each row comes from the per-query hit counts in the header
    assert parser.whole_df['query_title'].tolist() == ['query4'] * 3 + ['query5'] * 2


def test_parse_csv_without_node(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, NO_NODE_RESULT))

    # The node column must exist (empty) so that selecting the program columns does not raise a KeyError
    assert len(parser.df) == 2
    assert set(parser.whole_df['strain']) == {'myGenome1', 'myGenome2'}
    assert (parser.whole_df['node'] == '').all()
    # Without a node the hit_id is the strain itself
    assert parser.df['hit_id'].tolist() == ['myGenome1', 'myGenome2']


def test_parse_csv_mixed_node(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, MIXED_NODE_RESULT))

    assert parser.whole_df['strain'].tolist() == ['genomeC', 'myGenome2']
    assert parser.whole_df['node'].tolist() == ['1', '']
    assert parser.df['hit_id'].tolist() == ['genomeC_NODE_1', 'myGenome2']


def test_parse_csv_stitle_fields(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, STITLE_RESULT))

    assert parser.df['hit_id'].tolist() == ['uid1', 'uid2']
    # The fields are parsed from the stitle, in any order, and empty values are kept as ''
    assert parser.df['species'].tolist() == ['Escherichia', '']
    assert parser.df['phylum'].tolist() == ['Proteobacteria', 'Bacteroidetes']
    assert parser.df['source_seq_id'].tolist() == ['S1', 'S2']

    # The alignment header shows the hit id and the full description
    text = parser.alignments(indexes=[0]).iloc[0]
    assert 'Hit = uid1\n' in text
    assert 'Description = species=Escherichia|phylum=Proteobacteria|source_seq_id=S1\n' in text


def test_parse_csv_legacy_file_without_stitle(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, NO_NODE_RESULT))

    # Legacy result files have no stitle column: it and the parsed fields are empty
    assert (parser.whole_df['stitle'] == '').all()
    assert (parser.df['species'] == '').all()
    assert (parser.df['phylum'] == '').all()
    assert (parser.df['source_seq_id'] == '').all()
    assert parser.df['hit_id'].tolist() == ['myGenome1', 'myGenome2']


def test_alignment_without_node(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, NO_NODE_RESULT))

    text = parser.alignments(indexes=[0]).iloc[0]

    assert '>query4' in text
    assert 'Hit = myGenome1\n' in text
    assert 'Node' not in text
    assert 'Description' not in text


def test_alignment_blastn(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, MULTI_DB_RESULT))

    text = parser.alignments(indexes=[0]).iloc[0]

    assert '>query4' in text
    assert 'Hit = genomeC_NODE_1' in text
    assert 'Strand = Plus/Plus' in text
    # Perfect match: the whole midline is made of '|'
    assert '|||||||||||||||||||||||||' in text
    assert 'Query' in text and 'Sbjct' in text


def test_alignment_blastp_midline():
    row = pd.Series({
        'query_title': 'prot1',
        'query_len': 4,
        'strain': 'genomeP',
        'node': 2,
        'align_len': 4,
        'identity': 3,
        'gaps': 0,
        'gap_open': 0,
        'mismatch': 1,
        'perc_identity': 75.0,
        'perc_alignment': 100.0,
        'query_start': 1,
        'query_end': 4,
        'seq_start': 1,
        'seq_end': 4,
        'evalue': 1e-5,
        'bit_score': 30.0,
        'score': 25,
        'positive': 4,
        'qseq': 'ACDE',
        'sseq': 'ACDD',
        'query_frame': 0,
        'seq_frame': 0,
    })

    text = Alignment(row, 'blastp').align()

    assert 'Hit = genomeP_NODE_2' in text
    # Same residues are echoed, E->D is a positive substitution in BLOSUM62
    assert 'ACD+' in text


def test_alignment_invalid_program():
    row = pd.Series({'query_title': 'x'})
    with pytest.raises(ValueError):
        Alignment(row, 'not-a-blast-program')


def test_plot_alignments(tmp_path):
    parser = BlastParser(make_result_file(tmp_path, NO_NODE_RESULT))

    chart = parser.plot_alignments(indexes=pd.Series([0, 1]), max_hits=10)

    # The chart is a layered altair chart: the hits, then the query bar
    assert isinstance(chart, alt.LayerChart)
    hits, query = chart.layer

    # Sorted by evalue (ascending): myGenome1 first
    assert hits.data['hit_id'].tolist() == ['myGenome1', 'myGenome2']
    # Each bar spans the query coordinates of the alignment
    assert hits.data['start'].tolist() == [1, 8]
    assert hits.data['end'].tolist() == [25, 25]
    # The best hit (myGenome1) is just below the query (one row above it is left empty)
    assert hits.data['y_order'].tolist() == [1, 0]
    assert query.data['y_order'].tolist() == [3]
    assert query.data['query_title'].tolist() == ['query4']
    assert query.data['start'].tolist() == [0]
    assert query.data['end'].tolist() == [25]

    # The full vega-lite spec builds without error
    chart.to_dict()
