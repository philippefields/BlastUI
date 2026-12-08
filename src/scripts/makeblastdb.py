import re
import shlex
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from scripts import utils
from scripts.utils import GenomeData

# Required annotation fields of the database FASTA headers:
#   >unique_id species=...|phylum=...|source_seq_id=...
# The fields can appear in any order and their values can be empty, but all the keys must be present.
REQUIRED_HEADER_FIELDS = ('species', 'phylum', 'source_seq_id')


class MakeBlastDB:
    def __init__(self,
                 genomes: list[GenomeData],
                 db_name: Path,
                 makeblastdb_exec: Path = 'makeblastdb',
                 threads: int = 1,
                 pbar=None,
                 multifasta: Path = None,
                 dbtype: str = 'nucl',
                 validate_headers: bool = True):

        self.genomes = genomes
        self.threads = threads

        self.validate_headers = validate_headers
        self.pbar = pbar

        self.multifasta = Path(multifasta) if multifasta else Path('./BlastDatabases/multifasta.fasta')
        self.multifasta.parent.mkdir(parents=True, exist_ok=True)
        if self.multifasta.exists():
            self.multifasta.unlink()

        self.db = Path('./BlastDatabases', db_name, 'blastdb')

        self.exec = makeblastdb_exec
        self.dbtype = dbtype

    @staticmethod
    def _worker_rem_contigs(genome: GenomeData, min_length: int) -> GenomeData:
        """
        Remove all small contigs from a file and rewrites it.
        """

        # Split into contigs, Don't keep the first empty sequence
        contigs = genome.genome.split('>')[1:]

        indexes_to_remove = list()
        for index, contig in enumerate(contigs):

            header, seq = contig.split('\n', maxsplit=1)
            n_lines = seq.count('\n')

            if (len(seq) - n_lines) < min_length:
                indexes_to_remove.append(index)

        for index in reversed(indexes_to_remove):
            contigs.pop(index)

        if not contigs:
            raise ValueError(f'No contigs left after filtering for {genome.name}')

        return GenomeData(name=genome.name, genome='>' + '>'.join(contigs))

    def remove_small_contigs(self, min_length):
        """
        :param min_length: threshold length of the contigs
        :return:
        """

        filtered_genomes = list()

        self.pbar.progress(0, text=f"Removing small contigs... (0/{len(self.genomes)})")

        with ProcessPoolExecutor(max_workers=self.threads) as executor:
            futures = [executor.submit(self._worker_rem_contigs, genome, min_length) for genome in self.genomes]

            for i, future in enumerate(as_completed(futures)):
                if self.pbar:
                    percentage = round((i + 1) / len(futures) * 100)
                    self.pbar.progress(percentage, text=f"Removing small contigs... ({i + 1}/{len(futures)})")
                filtered_genomes.append(future.result())

        self.genomes = filtered_genomes

    @staticmethod
    def _worker_validate_headers(genome: GenomeData) -> list[str]:
        """
        Check that every contig header of the genome carries the required annotation fields
        (see REQUIRED_HEADER_FIELDS): ">unique_id species=...|phylum=...|source_seq_id=...".
        The fields can appear in any order and their values can be empty, but all the keys must be present.
        The headers are NOT modified.

        :param genome: GenomeData object containing the genome name and the genome as string
        :return: a list of error messages, one per non conforming header
        """

        errors = list()

        # Split into contigs, Don't keep the first empty sequence
        contigs = genome.genome.split('>')[1:]

        for index, contig in enumerate(contigs):
            header, _ = contig.split('\n', maxsplit=1)
            missing = [field for field in REQUIRED_HEADER_FIELDS
                       if re.search(rf'\b{field}=', header) is None]

            if missing:
                errors.append(f'{genome.name}, contig {index + 1}: "{header.strip()}" '
                              f'(missing: {", ".join(missing)})')

        return errors

    def generate_multifasta(self):

        if self.validate_headers:
            if self.pbar:
                self.pbar.progress(0, text=f"Validating the headers... (0/{len(self.genomes)})")

            errors = list()
            with ProcessPoolExecutor(max_workers=self.threads) as executor:
                futures = [executor.submit(self._worker_validate_headers, genome) for genome in self.genomes]

                for i, future in enumerate(as_completed(futures)):
                    if self.pbar:
                        percentage = round((i + 1) / len(futures) * 100)
                        self.pbar.progress(percentage,
                                           text=f"Validating the headers... ({i + 1}/{len(futures)})")
                    errors.extend(future.result())

            if errors:
                raise ValueError('The following headers do not match the required format '
                                 '"unique_id species=...|phylum=...|source_seq_id=...":\n' + '\n'.join(errors))

        self.multifasta.write_text(''.join([genome.genome for genome in self.genomes]))

    def run(self):
        """
        Make blast database
        """

        command = f'"{self.exec}" -in "{self.multifasta}" -input_type fasta -parse_seqids -dbtype {self.dbtype} ' \
                  f'-out "{self.db}" -title "{self.db.parent.name}" -hash_index -max_file_sz 2GB'

        command = shlex.split(command)
        try:
            utils.run_command(command)
        finally:
            self.multifasta.unlink()
