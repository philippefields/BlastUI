import re
from itertools import repeat
from pathlib import Path

import altair as alt
import numpy as np
import pandas as pd
import regex_spm
import streamlit as st

from scripts.substitution_matrix import get_matrix, get_substitution_score


class EmptyCSVError(Exception):
    pass


class Alignment:
    def __init__(self, row, program, subtitution_matrix='BLOSUM62'):
        self.program = program.lower()

        if self.program not in ['blastn', 'blastp', 'blastx', 'tblastn', 'tblastx']:
            raise ValueError(f"Invalid program: {self.program}")

        self.query_title: str = row['query_title']
        self.query_len: int = row['query_len']
        self.strain: str = row['strain']
        # The node is empty when the database was created without auto-renaming the headers
        self.node: int | str = int(row['node']) if str(row['node']) not in ('', 'nan') else ''
        # hit_id and stitle are computed by BlastParser._parse_csv. When an Alignment is built from a
        # hand-made row (e.g. in the tests) they are missing: fall back to strain/node
        if 'hit_id' in row.index:
            self.hit_id: str = row['hit_id']
        else:
            self.hit_id = f"{self.strain}_NODE_{self.node}" if self.node != '' else self.strain
        stitle = row['stitle'] if 'stitle' in row.index else ''
        self.stitle: str = stitle if isinstance(stitle, str) else ''
        self.hit_line = f"Hit = {self.hit_id}\n" + (f"Description = {self.stitle}\n" if self.stitle else '')

        self.align_len: int = row['align_len']
        self.identity: int = row['identity']

        self.gaps: int = row['gaps']
        self.gap_opens: int = row['gap_open']
        self.mismatch: int = row['mismatch']

        self.perc_identity: float = row['perc_identity']
        self.perc_alignment: float = row['perc_alignment']
        self.perc_gaps: float = np.round(self.gaps / self.align_len * 100)
        self.perc_mismatch = np.round(self.mismatch / (self.align_len - self.gaps) * 100)

        self.q_start: int = row['query_start']
        self.q_end: int = row['query_end']
        self.s_start: int = row['seq_start']
        self.s_end: int = row['seq_end']

        self.evalue: float = row['evalue']
        self.bit_score: float = row['bit_score']
        self.score: int = row['score']

        if self.program in ('tblastn', 'blastx', 'blastp', 'tblastx'):
            self.matrix = get_matrix(subtitution_matrix)
            self.positive: int = row['positive']
            self.perc_positives: float = round(self.positive / self.align_len * 100)

        self.qseq: str = row['qseq']
        self.sseq: str = row['sseq']
        self.midline: str = self._get_midline()

        # Find orientation of the strands
        self.q_frame = row['query_frame']
        self.s_frame = row['seq_frame']
        self.q_orient: str = "forward" if int(self.q_frame) >= 0 else "reverse"
        self.s_orient: str = "forward" if int(self.s_frame) >= 0 else "reverse"

        # If the query or the sequence are translated, their positions in the alignment are multiplied by 3
        if self.program == 'tblastn':
            self.q_multiplier = 1
            self.s_multiplier = 3
        elif self.program == 'blastx':
            self.q_multiplier = 3
            self.s_multiplier = 1
        elif self.program == 'tblastx':
            self.s_multiplier = 3
            self.q_multiplier = 3
        elif self.program in ('blastp', 'blastn'):
            self.s_multiplier = 1
            self.q_multiplier = 1

        # The number of padding spaces for the indexes in the alignment depends on the number of digits
        self.pad = max(len(str(self.s_start)),
                       len(str(self.q_start)),
                       len(str(self.s_end)),
                       len(str(self.q_end)))

    def align(self):
        match self.program:
            case 'blastn':
                return self._blastn_header() + self._alignment()

            case 'blastp':
                return self._blastp_header() + self._alignment()

            case 'blastx':
                return self._blastx_header() + self._alignment()

            case 'tblastn':
                return self._tblastn_header() + self._alignment()

            case 'tblastx':
                return self._tblastx_header() + self._alignment()

    def _tblastn_header(self):
        alignment_text = f">{self.query_title} \n" \
                         f"{self.hit_line}" \
                         f"\tScore = {round(self.bit_score)} bits ({self.score}), " \
                         f"E-value = {self.evalue :.3g} \n" \
                         f"\tIdentities = {self.identity}/{self.align_len} ({self.perc_identity}%), " \
                         f"Query coverage = {self.align_len}/{self.query_len} ({self.perc_alignment}%), " \
                         f"Gap opens = {self.gap_opens}\n" \
                         f"\tPositives = {self.positive}/{self.align_len} ({self.perc_positives}%), " \
                         f"Mismatches = {self.mismatch}/{self.align_len} ({self.perc_mismatch}%), " \
                         f"Gaps = {self.gaps}/{self.align_len} ({self.perc_gaps}%)\n" \
                         f"\tFrame = {self.s_frame}\n\n"

        return alignment_text

    def _blastn_header(self):
        q_strand = "Plus" if self.q_orient == 'forward' else "Minus"
        s_strand = "Plus" if self.s_orient == 'forward' else "Minus"

        alignment_text = f">{self.query_title} \n" \
                         f"{self.hit_line}" \
                         f"\tScore = {round(self.bit_score)} bits ({self.score}), " \
                         f"E-value = {self.evalue :.3g} \n" \
                         f"\tIdentities = {self.identity}/{self.align_len} ({self.perc_identity}%), " \
                         f"Query coverage = {self.align_len}/{self.query_len} ({self.perc_alignment}%), " \
                         f"Gap opens = {self.gap_opens}\n" \
                         f"Mismatches = {self.mismatch}/{self.align_len} ({self.perc_mismatch}%), " \
                         f"Gaps = {self.gaps}/{self.align_len} ({self.perc_gaps}%)\n" \
                         f"\tStrand = {q_strand}/{s_strand}\n\n"

        return alignment_text

    def _blastx_header(self):
        alignment_text = f">{self.query_title} \n" \
                         f"{self.hit_line}" \
                         f"\tScore = {round(self.bit_score)} bits ({self.score}), " \
                         f"E-value = {self.evalue :.3g} \n" \
                         f"\tIdentities = {self.identity}/{self.align_len} ({self.perc_identity}%), " \
                         f"Query coverage = {self.align_len}/{self.query_len} ({self.perc_alignment}%), " \
                         f"Gap opens = {self.gap_opens}\n" \
                         f"\tPositives = {self.positive}/{self.align_len} ({self.perc_positives}%), " \
                         f"Mismatches = {self.mismatch}/{self.align_len} ({self.perc_mismatch}%), " \
                         f"Gaps = {self.gaps}/{self.align_len} ({self.perc_gaps}%)\n" \
                         f"\tQuery frame = {self.q_frame}\n\n"

        return alignment_text

    def _blastp_header(self):
        alignment_text = f">{self.query_title} \n" \
                         f"{self.hit_line}" \
                         f"\tScore = {round(self.bit_score)} bits ({self.score}), " \
                         f"E-value = {self.evalue :.3g} \n" \
                         f"\tIdentities = {self.identity}/{self.align_len} ({self.perc_identity}%), " \
                         f"Query coverage = {self.align_len}/{self.query_len} ({self.perc_alignment}%), " \
                         f"Gap opens = {self.gap_opens}\n" \
                         f"\tPositives = {self.positive}/{self.align_len} ({self.perc_positives}%), " \
                         f"Mismatches = {self.mismatch}/{self.align_len} ({self.perc_mismatch}%), " \
                         f"Gaps = {self.gaps}/{self.align_len} ({self.perc_gaps}%)\n\n"

        return alignment_text

    def _tblastx_header(self):
        alignment_text = f">{self.query_title} \n" \
                         f"{self.hit_line}" \
                         f"\tScore = {round(self.bit_score)} bits ({self.score}), " \
                         f"E-value = {self.evalue :.3g} \n" \
                         f"\tIdentities = {self.identity}/{self.align_len} ({self.perc_identity}%), " \
                         f"Query coverage = {self.align_len}/{self.query_len} ({self.perc_alignment}%), " \
                         f"Gap opens = {self.gap_opens}\n" \
                         f"\tPositives = {self.positive}/{self.align_len} ({self.perc_positives}%), " \
                         f"Mismatches = {self.mismatch}/{self.align_len} ({self.perc_mismatch}%), " \
                         f"Gaps = {self.gaps}/{self.align_len} ({self.perc_gaps}%)\n" \
                         f"\tFrame = {self.q_frame}/{self.s_frame}\n\n"

        return alignment_text

    def _alignment(self, alignment_text: str = ''):
        # position in the sequences relative to the start of the alignment
        index = 0

        # Gaps in the current portion of the alignment
        query_gaps = 0
        seq_gaps = 0

        # Gaps from the start of the alignment
        prev_query_gaps = 0
        prev_seq_gaps = 0

        while index < len(self.sseq):
            query_gaps += self.qseq[index:index + 60].count('-')
            seq_gaps += self.sseq[index:index + 60].count('-')

            # Query
            if self.q_orient == 'forward':
                # Forward strand or positive frame
                q_start = self.q_start + (index - prev_query_gaps) * self.q_multiplier
                q_end = self.q_start + (index + 60 - query_gaps) * self.q_multiplier - 1
                q_end = min(q_end, self.q_end)

            else:
                # Reverse strand or negative frame
                q_start = self.q_start - (index - prev_query_gaps) * self.q_multiplier
                q_end = self.q_start - (index + 60 - query_gaps) * self.q_multiplier + 1
                q_end = max(q_end, self.q_end)

            # Subject
            if self.s_orient == 'forward':
                # Forward strand or positive frame
                s_start = self.s_start + (index - prev_seq_gaps) * self.s_multiplier
                s_end = self.s_start + (index + 60 - seq_gaps) * self.s_multiplier - 1
                s_end = min(s_end, self.s_end)

            else:
                # Reverse strand or negative frame
                s_start = self.s_start - (index - prev_seq_gaps) * self.s_multiplier
                s_end = self.s_start - (index + 60 - seq_gaps) * self.s_multiplier + 1
                s_end = max(s_end, self.s_end)

            prev_query_gaps = query_gaps
            prev_seq_gaps = seq_gaps

            alignment_text += f"Query  {q_start :{self.pad}}  {self.qseq[index:index + 60]}  {q_end :{self.pad}}\n" \
                              f"       {' ' * self.pad}  {self.midline[index:index + 60]} \n" \
                              f"Sbjct  {s_start :{self.pad}}  {self.sseq[index:index + 60]}  {s_end :{self.pad}}\n\n"
            index += 60

        return alignment_text

    def _get_midline(self):
        """
        Get midline between query and alignment to know which residues are the same and which are different.
        """

        midline = []

        if self.program == 'blastn':
            for q, s in zip(self.qseq.upper(), self.sseq.upper()):
                if q == s:
                    midline.append('|')
                else:
                    # Gap in either sequences or mismatch
                    midline.append(' ')
        else:
            for q, s in zip(self.qseq.upper(), self.sseq.upper()):
                if q == s:
                    midline.append(q)
                elif q == '-' or s == '-':
                    # Gap in either sequences
                    midline.append(' ')
                else:
                    score = get_substitution_score(q, s, self.matrix)
                    midline.append('+' if score > 0 else ' ')

        return ''.join(midline)


class BlastParser:
    headers = {
        'tblastn': ['query_title', 'hit_id', 'species', 'phylum', 'source_seq_id', 'perc_identity',
                    'perc_alignment', 'query_len', 'align_len',
                    'identity', 'positive', 'mismatch', 'gap_open', 'query_start', 'query_end', 'seq_start',
                    'seq_end', 'evalue', 'bit_score', 'query_frame', 'seq_frame', 'id'],
        'blastn': ['query_title', 'hit_id', 'species', 'phylum', 'source_seq_id', 'perc_identity',
                   'perc_alignment', 'query_len', 'align_len',
                   'identity', 'mismatch', 'gap_open', 'query_start', 'query_end', 'seq_start',
                   'seq_end', 'evalue', 'bit_score', 'query_frame', 'seq_frame', 'id'],
        'blastp': ['query_title', 'hit_id', 'species', 'phylum', 'source_seq_id', 'perc_identity',
                   'perc_alignment', 'query_len', 'align_len',
                   'identity', 'positive', 'mismatch', 'gap_open', 'query_start', 'query_end', 'seq_start',
                   'seq_end', 'evalue', 'bit_score', 'query_frame', 'seq_frame', 'id'],
        'blastx': ['query_title', 'hit_id', 'species', 'phylum', 'source_seq_id', 'perc_identity',
                   'perc_alignment', 'query_len', 'align_len',
                   'identity', 'mismatch', 'gap_open', 'query_start', 'query_end', 'seq_start',
                   'seq_end', 'evalue', 'bit_score', 'query_frame', 'seq_frame', 'id'],
        'tblastx': ['query_title', 'hit_id', 'species', 'phylum', 'source_seq_id', 'perc_identity',
                    'perc_alignment', 'query_len', 'align_len',
                    'identity', 'mismatch', 'gap_open', 'query_start', 'query_end', 'seq_start',
                    'seq_end', 'evalue', 'bit_score', 'query_frame', 'seq_frame', 'id']
    }
    pd_columns_dtypes = {
        'query_title': 'string',
        'strain': 'string',
        'identity': 'UInt64',
        'perc_identity': 'Float64',
        'query_len': 'UInt64',
        'align_len': 'UInt64',
        'perc_alignment': 'Float64',
        'gaps': 'UInt64',
        'gap_open': 'UInt64',
        'mismatch': 'UInt64',
        'positive': 'UInt64',
        'perc_positive': 'Float64',
        'query_start': 'UInt64',
        'query_end': 'UInt64',
        'seq_start': 'UInt64',
        'seq_end': 'UInt64',
        'query_frame': 'Int8',
        'seq_frame': 'Int8',
        'score': 'UInt64',
        'evalue': 'Float64',
        'bit_score': 'Float64',
        'qseq': 'string',
        'sseq': 'string',
        'stitle': 'string',
    }

    def __init__(self, file: Path | str, params: dict = None):
        """
        :param file: Path to the blast result file
        :param params: Additional parameters of the blast analysis. They overwrite the ones found in the file, if any
        """

        if file.suffix != '.tsv':
            raise ValueError(f'File {file} is not a tsv file')

        self.file: Path = Path(file)
        self.query_file: Path = Path(str(self.file.with_suffix('.fasta')).replace('_result', '_query'))

        if self.file.stat().st_size == 0:
            raise EmptyCSVError(f"CSV is empty: {self.file}")
        elif self.file.suffix.lower() not in ('.tsv', '.csv'):
            raise ValueError(f"File {self.file} is not a CSV file")

        self.metadata = self._read_metadata()
        self.program: str = self.metadata['program']
        self.queries: list = self.metadata['queries']

        if params:
            self.metadata['params'].update(params)

        self.whole_df: pd.DataFrame = self._parse_csv()

    @property
    def df(self):
        """
        Subset of the main columns depending on the blast program used (blastn, blastp, etc.)
        """

        if self.whole_df.empty:
            df = pd.DataFrame()
            return df

        columns = self.headers[self.program]
        return self.whole_df[columns]

    def _read_metadata(self):
        blast_program = 'blastn'
        version = ''
        database = ''
        # fields = ''
        params = dict()
        query_titles = list()
        hits_found = list()

        with open(self.file, 'r', encoding='utf8') as f:
            params_block = False
            for line in f:
                if line.startswith('# [PARAMS]'):
                    params_block = True

                elif line.startswith('# [END PARAMS]'):
                    params_block = False

                elif params_block and line[0] == '#':
                    re_matches = re.search(r'# ([\w ]+): *([\w ,]*)$', line)
                    if re_matches is None:
                        continue
                    key = re_matches.group(1).strip()
                    value = re_matches.group(2).strip()
                    params[key] = value

                elif line[0] == '#':

                    match regex_spm.search_in(line):
                        case r'# (BLASTN|BLASTP|BLASTX|TBLASTN|TBLASTX) (\d+\.\d+.\d+\++)\n' as m:
                            blast_program, version = m[1], m[2]
                        case r'# Query: (.+)\n' as m:
                            query_titles.append(m[1])
                        case r'# Database: (.+)\n' as m:
                            database = m[1]
                        # case r'# Fields: (.+)\n' as m:
                        #     fields = m[1]
                        case r'# (\d+) hits found' as m:
                            hits_found.append(m[1])
                        case '_':
                            pass

        if len(query_titles) != len(hits_found):
            raise ValueError(f'Number of queries ({len(query_titles)}) is not equal to number of '
                             f'hits found ({len(hits_found)}). There is an error in the blast result file.')

        queries = list()
        for query_title, hits in zip(query_titles, hits_found):
            queries.append({
                'query_title': query_title,
                'hits': int(hits),
            })

        metadata = {
            'program': blast_program.lower(),
            'version': version,
            'blast_db': database,
            'queries': queries,
            'params': params,
        }

        return metadata

    def _parse_csv(self) -> (pd.DataFrame, dict):
        whole_df = pd.read_csv(self.file, sep='\t', engine='c', encoding='utf8',
                               skip_blank_lines=True, comment='#', header=None, index_col=False,
                               dtype=self.pd_columns_dtypes, names=list(self.pd_columns_dtypes.keys()))

        if whole_df.empty:
            return whole_df

        # Databases created with auto-renaming off have no _NODE_ in the headers (a multi-database
        # search can even mix both). The node column must always exist, empty when there is no node.
        strain_node_df = whole_df['strain'].str.split('_NODE_', n=1, expand=True, regex=False)
        whole_df['strain'] = strain_node_df[0]
        if strain_node_df.shape[1] > 1:
            whole_df.insert(2, 'node', value=strain_node_df[1].fillna(''))
        else:
            whole_df.insert(2, 'node', value='')

        # stitle is the description of the subject header (everything after the ID, e.g.
        # "species=...|phylum=...|source_seq_id=..."). Legacy result files have no stitle column:
        # it is read as NaN
        whole_df['stitle'] = whole_df['stitle'].fillna('')

        # Parse the annotation fields from the stitle. They can be in any order and their values can
        # be empty. Databases created with the validation skipped (or legacy databases) have no fields:
        # the columns stay empty
        whole_df['species'] = whole_df['stitle'].str.extract(r'\bspecies=([^|]*)', expand=False).fillna('')
        whole_df['phylum'] = whole_df['stitle'].str.extract(r'\bphylum=([^|]*)', expand=False).fillna('')
        whole_df['source_seq_id'] = whole_df['stitle'].str.extract(r'\bsource_seq_id=([^|]*)', expand=False).fillna('')

        # hit_id: the subject ID shown to the user. For legacy databases built with auto-renaming it is
        # strain + node, otherwise the strain itself
        whole_df['hit_id'] = np.where(whole_df['node'] != '',
                                      whole_df['strain'] + '_NODE_' + whole_df['node'],
                                      whole_df['strain'])

        query_titles = list()
        for query in self.metadata['queries']:
            query_titles.extend(repeat(query['query_title'], times=query['hits']))

        if query_titles:
            whole_df['query_title'] = pd.Series(query_titles)

        whole_df['id'] = whole_df.index.copy()

        return whole_df

    def filtered_df(self, identity: float = 60.0, query_cov: float = 50.0) -> pd.DataFrame:
        """
        Filter the results of the blast analysis to keep only the results with query_cov and identity higher
        than the ones provided.
        """

        if not 0 <= identity <= 100:
            raise ValueError(f"Identity must be between 0 and 100, not {identity}")

        if not 0 <= query_cov <= 100:
            raise ValueError(f"Query coverage must be between 0 and 100, not {query_cov}")

        if self.df.empty:
            return self.df

        return self.df[(self.df['perc_identity'] >= identity) & (self.df['perc_alignment'] >= query_cov)]

    def alignments(self, indexes=None) -> pd.Series:
        if indexes is None:
            indexes = self.df['id']

        substitution_matrix = self.metadata['params'].get('matrix', 'BLOSUM62')

        return self.whole_df.iloc[indexes].apply(
            lambda row: Alignment(row, self.program, substitution_matrix).align(), axis=1)

    def plot_alignments(self, indexes: pd.Series, height: int = None, max_hits: int = 100, sort_by=None):
        """
        Plot the alignments against the query as horizontal bars, one per hit, colored by
        percentage identity, with the query itself drawn on top.

        :param indexes:
        :param height:
        :param max_hits:
        :param sort_by:
        :return: an altair chart
        """

        if sort_by is None:
            sort_by = ['evalue', 'perc_alignment']

        bands = ['>= 90', '70 - 90', '50 - 70', '20 - 50', '<20']
        colors = ['#054A29', '#37A5BE', '#F8E430', '#FF9C1A', '#FF0A0A']  # dark green, cyan, yellow, orange, red

        def get_band(perc_identity: float) -> str:
            if perc_identity >= 90:
                return bands[0]
            elif perc_identity >= 70:
                return bands[1]
            elif perc_identity >= 50:
                return bands[2]
            elif perc_identity >= 20:
                return bands[3]
            return bands[4]

        # All the indexes have the same query, thus the same query len
        query_title = self.df.iloc[indexes.iloc[0]].query_title
        query_len = self.df.iloc[indexes.iloc[0]].query_len

        rows = self.df.iloc[indexes]
        rows.insert(0, 'table_row_index', value=indexes.index + 1)

        rows = rows.sort_values(by=sort_by, ascending=[True, False])
        rows = rows[:max_hits]

        # The y position of each hit: the best hit is just below the query (one row above it is left empty),
        # the others below it
        rows.insert(0, 'y_order', value=[len(rows) - i for i in range(1, len(rows) + 1)])
        # The width of the bar is +1 because query_start starts at 1 and not at 0, meaning that if
        # query_start = 1 and query_end = 10 the width is 10 but 10-1=9
        rows.insert(0, 'width', value=rows['query_end'] - rows['query_start'] + 1)
        rows.insert(0, 'start', value=rows['query_start'])
        rows.insert(0, 'end', value=rows['query_end'])
        rows.insert(0, 'band', value=rows['perc_identity'].apply(get_band))

        query_df = pd.DataFrame({
            'y_order': [len(rows) + 1],
            'start': [0],
            'end': [query_len],
            'query_title': [query_title],
            'query_len': [query_len],
        })

        height = len(rows) * 10 if height is None else height
        height = max(height, 200)

        # The y positions are explicit so that the best hit is on top, just below the query
        y_order = sorted(list(rows['y_order']) + [len(rows) + 1])
        y_axis = alt.Y('y_order:O',
                       sort=y_order,
                       axis=alt.Axis(labels=False, ticks=False, grid=False))
        x_axis = alt.X('start:Q',
                       title='Nucleotides/Aminoacids',
                       axis=alt.Axis(grid=True, gridDash=[6, 4], gridOpacity=0.2))

        hits = (alt.Chart(rows)
                .mark_rect(height=8)
                .encode(
                    x=x_axis,
                    x2='end:Q',
                    y=y_axis,
                    color=alt.Color('band:N',
                                    scale=alt.Scale(domain=bands, range=colors),
                                    legend=alt.Legend(title='Percentage identity', orient='right')),
                    tooltip=[
                        alt.Tooltip('hit_id:N', title='Hit'),
                        alt.Tooltip('species:N', title='Species'),
                        alt.Tooltip('table_row_index:Q', title='Row Index'),
                        alt.Tooltip('perc_identity:Q', title='Perc Identity'),
                        alt.Tooltip('perc_alignment:Q', title='Perc Alignment'),
                        alt.Tooltip('evalue:Q', title='Evalue'),
                        alt.Tooltip('width:Q', title='Alignment length'),
                    ]))

        query = (alt.Chart(query_df)
                 .mark_rect(height=8)
                 .encode(
                    x=x_axis,
                    x2='end:Q',
                    y=y_axis,
                    color=alt.value('#58C7C7'),
                    tooltip=[
                        alt.Tooltip('query_title:N', title='Query'),
                        alt.Tooltip('query_len:Q', title='Query length'),
                    ]))

        return (hits + query).properties(width=1000, height=height)


@st.cache_data(show_spinner=False)
def load_analysis(file: Path, params=None) -> BlastParser:
    """
    Load analysis from file
    :param file: analysis to load
    :param params: Additional parameters of the blast analysis. They overwrite the ones found in the file, if any
    :return:
    """

    return BlastParser(file=file, params=params)
