import pytest

from scripts.makeblastdb import MakeBlastDB
from scripts.utils import GenomeData


def test_remove_small_contigs():
    genome = GenomeData('g.fasta',
                        '>c1\n' + 'A' * 100 + '\n'
                        '>c2\n' + 'C' * 10 + '\n')

    result = MakeBlastDB._worker_rem_contigs(genome, min_length=50)

    assert result.name == 'g.fasta'
    assert result.genome.count('>') == 1
    assert 'A' * 100 in result.genome
    assert 'C' * 10 not in result.genome


def test_remove_small_contigs_all_removed():
    genome = GenomeData('g.fasta', '>c1\n' + 'A' * 10 + '\n')

    with pytest.raises(ValueError):
        MakeBlastDB._worker_rem_contigs(genome, min_length=50)


def test_validate_headers_ok():
    genome = GenomeData('g.fasta',
                        '>id1 species=Escherichia|phylum=Proteobacteria|source_seq_id=S1\nACGT\n'
                        '>id2 species=|phylum=|source_seq_id=\nTTTT\n')

    assert MakeBlastDB._worker_validate_headers(genome) == []


def test_validate_headers_any_order():
    genome = GenomeData('g.fasta',
                        '>id1 source_seq_id=S1|phylum=Proteobacteria;species=Escherichia\nACGT\n')

    assert MakeBlastDB._worker_validate_headers(genome) == []


def test_validate_headers_missing_field():
    genome = GenomeData('g.fasta', '>id1 species=Escherichia|phylum=Proteobacteria\nACGT\n')

    errors = MakeBlastDB._worker_validate_headers(genome)

    assert len(errors) == 1
    assert 'g.fasta' in errors[0]
    assert 'contig 1' in errors[0]
    assert 'source_seq_id' in errors[0]


def test_validate_headers_lists_all_offenders():
    genome = GenomeData('g.fasta',
                        '>id1 species=E|phylum=P|source_seq_id=S\nACGT\n'
                        '>id2 species=E\nTTTT\n'
                        '>id3 phylum=P|source_seq_id=S\nGGGG\n')

    errors = MakeBlastDB._worker_validate_headers(genome)

    assert len(errors) == 2
    assert 'contig 2' in errors[0] and 'phylum' in errors[0] and 'source_seq_id' in errors[0]
    assert 'contig 3' in errors[1] and 'species' in errors[1]


def test_generate_multifasta_keeps_headers_when_valid(tmp_path):
    genome = GenomeData('g.fasta', '>id1 species=E|phylum=P|source_seq_id=S\nACGT\n')
    db = MakeBlastDB(genomes=[genome], db_name='db', multifasta=tmp_path / 'm.fasta', validate_headers=True)

    db.generate_multifasta()

    # The headers are validated but NOT modified
    assert db.multifasta.read_text() == genome.genome


def test_generate_multifasta_raises_on_bad_header(tmp_path):
    genome = GenomeData('g.fasta', '>id1\nACGT\n')
    db = MakeBlastDB(genomes=[genome], db_name='db', multifasta=tmp_path / 'm.fasta', validate_headers=True)

    with pytest.raises(ValueError, match='species'):
        db.generate_multifasta()


def test_generate_multifasta_skip_validation(tmp_path):
    genome = GenomeData('g.fasta', '>id1\nACGT\n')
    db = MakeBlastDB(genomes=[genome], db_name='db', multifasta=tmp_path / 'm.fasta', validate_headers=False)

    db.generate_multifasta()

    assert db.multifasta.read_text() == genome.genome
