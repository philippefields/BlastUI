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


def test_rename_fasta_headers():
    genome = GenomeData('my_file.fasta', '>old1\nACGT\n>old2\nTTTT\n')

    result = MakeBlastDB._rename_fasta_headers(genome)

    assert result == '>my_file_NODE_1\nACGT\n>my_file_NODE_2\nTTTT\n'
