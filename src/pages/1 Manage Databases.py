import sys
from pathlib import Path

# Needed to search for scripts in the parent folder when using PyInstaller
sys.path.append(str(Path(__file__).parent))

import streamlit as st
import shutil
from string import whitespace
from io import StringIO, BytesIO
from scripts.makeblastdb import MakeBlastDB
from scripts import utils
from scripts.utils import GenomeData, fragile
from multiprocessing import cpu_count
from subprocess import CalledProcessError

from streamlit_extras.stoggle import stoggle
from st_keyup import st_keyup


@st.cache_data(show_spinner=False)
def read_genomes(uploaded_files) -> list[GenomeData]:
    genomes = []
    for uploaded_file in uploaded_files:
        # To convert to a string based IO
        genome_io = StringIO(uploaded_file.getvalue().decode("utf-8"))
        genome_str = genome_io.read()
        genome = GenomeData(name=uploaded_file.name, genome=genome_str)
        genomes.append(genome)

    return genomes


def sidebar_options():
    st.sidebar.title('Options')
    st.sidebar.subheader('Blast database options')

    st.session_state['threads'] = st.sidebar.number_input('Threads to use: ',
                                                          min_value=1, max_value=cpu_count(),
                                                          value=round(cpu_count() / 2), step=1)


def db_type_label(db_path: Path) -> str:
    """
    Returns a human readable label for the type of a blast database, read from its metadata.json file.
    """

    metadata = utils.read_db_metadata(db_path)
    if metadata and metadata.get('dbtype') == 'nucl':
        return 'nucleotide'
    elif metadata and metadata.get('dbtype') == 'prot':
        return 'protein'
    return 'type unknown'


def check_db_name_validity(db_name: str):
    """
    Check if the name of the blast database is valid. The user could insert a path or a forbidden character
    which may lead to security issues. If the name is not valid it uses streamlit to inform the user.

    """
    blast_db_dir = Path.cwd() / 'BlastDatabases'
    test_path = Path(blast_db_dir / db_name).resolve()

    # symbols and whitespaces like tabs are not allowed, but spaces are
    unallowed_chars = ['\\', '/', ':', '*', '?', '"', '<', '>'] + [*whitespace.replace(' ', '')]
    if test_path.parent != Path(blast_db_dir).resolve() or \
            any([char in db_name for char in unallowed_chars]):
        st.error(f'Filename {db_name!r} is not valid. You cannot use the characters: \\\\/:*?"<>|')
        st.stop()

    if test_path.exists():
        st.warning(f'The database name "{db_name}" is already in use. Please choose another one.')


def main():
    st.set_page_config(page_title='BlastUI',
                       layout='wide',
                       initial_sidebar_state='auto',
                       page_icon=BytesIO(utils.resource_path('./icon.png').read_bytes()))

    sidebar_options()
    st.title("Manage Databases")

    # Check that BLAST is installed
    if 'blast_exec' not in st.session_state:
        print('Checking blast...')
        blast_exec = utils.get_programs_path()
        st.session_state['blast_exec'] = blast_exec

    if st.session_state['blast_exec'] is None:
        st.error('Could not find BLAST. Please download it in the home section.')
        if st.button('Go to home'):
            st.switch_page('Home')
        st.stop()

    stoggle('❓ What is a BLAST database? ',
            """
    To blast a query against some genomes, you need to first create a blast database with them. 
    This process will take a few minutes, depending on the number of genomes and their size, 
    and it will only be done once. <br> <br>
    The database will be saved locally and no file will be shared online. As a matter of fact, 
    the application works entirely offline, apart from the first download of BLAST.
    """)

    st.write('')

    manage_tab, create_tab = st.tabs(['📄 Manage Databases', '➕ Create New Database'])

    with fragile(manage_tab):
        st.subheader('Here you can view the databases you have created:')

        Path(Path().cwd(), 'BlastDatabases').mkdir(exist_ok=True, parents=True)
        databases = list([path for path in Path(Path().cwd(), 'BlastDatabases').iterdir() if path.is_dir()])

        if databases:
            st.markdown(''.join([f'🔹 {db.name} ({db_type_label(db)})<br>' for db in databases]),
                        unsafe_allow_html=True)
        else:
            st.info('No database found. Create one in the "Create New Database" tab.')
            raise fragile.Break()  # exit with statement

        ### RENAME DATABASE
        st.markdown("""
                    <br>

                    ##### Rename database
                    """, unsafe_allow_html=True)

        db = st.selectbox('Select database', [db.name for db in databases], key='choose_rename_db', index=None)

        if db:
            new_name = st_keyup('New name', value=f'{db}')
            check_db_name_validity(new_name)

        btn_disabled = False if db else True
        if st.button('Rename', disabled=btn_disabled):
            with st.empty():
                old_db_path = Path(Path().cwd(), 'BlastDatabases', db)
                new_db_path = Path(Path().cwd(), 'BlastDatabases', new_name.strip(whitespace))
                old_db_path.rename(new_db_path)

            st.session_state['database_renamed'] = True
            st.rerun()

        if 'database_renamed' in st.session_state:
            st.success('Database renamed!')
            del st.session_state['database_renamed']

        ### DELETE DATABASE
        st.markdown("""
                    <br>

                    ##### Delete database
                    """, unsafe_allow_html=True)

        db = st.selectbox('Select database', [db.name for db in databases], key='delete_rename_db', index=None)

        btn_disabled = False if db else True
        if st.button('Delete', disabled=btn_disabled):
            def delete_database():
                db_path = Path(Path().cwd(), 'BlastDatabases', db)
                shutil.rmtree(db_path)

                st.session_state['database_deleted'] = True

            st.warning(f"The database ***{db}*** will be deleted!")
            st.button('Confirm', on_click=delete_database)

        if 'database_deleted' in st.session_state:
            st.success('Database deleted!')
            del st.session_state['database_deleted']

    with create_tab:
        st.write('Upload the genomes you want to use. To clear the list refresh the page.')

        uploaded_files = st.file_uploader("Upload genomes", type=["fasta", "faa", 'fa'], accept_multiple_files=True)
        if uploaded_files:
            st.write(f'You have uploaded {len(uploaded_files)} genomes.')

        if uploaded_files:

            ##### OPTIONS #####
            with st.expander('DATABASE OPTIONS', expanded=True):

                new_db_name = st_keyup('Database name', value='my_database')

                if not new_db_name:
                    st.error('You must enter a database name')
                    st.stop()

                new_db_name = new_db_name.strip(whitespace)
                check_db_name_validity(new_db_name)
                st.session_state['new_db_name'] = new_db_name

                dbtype = st.radio('Database type:', ('Nucleotides', 'Proteins'))
                if dbtype == 'Nucleotides':
                    st.session_state['dbtype'] = 'nucl'
                else:
                    st.session_state['dbtype'] = 'prot'

                stoggle('❓ Why validating the headers?',
                        """
                        The headers of the fasta files must follow the format
                        "<unique_id> species=<...>|phylum=<...>|source_seq_id=<...>". The fields can be in any
                        order and their values can be empty, but all the keys must be present. <br> <br>
                        The application uses these fields to enrich the results table (hit id, species, phylum
                        and source sequence id columns) and some of the analyses. If one or more headers are
                        missing a field, the database creation is aborted and the offending headers are listed. <br> <br>
                        You can skip the validation, but the species, phylum and source sequence id columns of
                        the results table will be empty and some analyses will not be available.
                        """)

                st.checkbox('Skip header validation', key='skip_header_validation_checkbox', value=False)

                stoggle('❓ Why removing small contigs?',
                        """
                        You can choose to remove contigs under a specified length from your genomes before 
                        creating the blast database. This will remove many partial and broken contigs formed during 
                        the assembly which may introduce noise in the blast results. <br> <br>
                        If you have uploaded multifasta files of annotated proteins you should avoid 
                        removing small contigs, as you may remove actual proteins. 
                        Furthermore, you should have removed them before annotating the genome.
                        """)
                st.checkbox('Remove small contigs', key='remove_contigs_checkbox', value=True)

                st.number_input('Minimum contig length', key='min_length',
                                disabled=not st.session_state['remove_contigs_checkbox'],
                                value=1000, min_value=1, max_value=10000001, step=100)

            if st.button(label='Create database'):

                pbar = st.progress(0)
                with st.spinner('Reading files...'):
                    genomes = read_genomes(uploaded_files)
                blast_exec = st.session_state['blast_exec']
                makeblastdb = MakeBlastDB(genomes=genomes,
                                          db_name=st.session_state['new_db_name'],
                                          dbtype=st.session_state['dbtype'],
                                          threads=st.session_state['threads'],
                                          pbar=pbar,
                                          makeblastdb_exec=blast_exec['makeblastdb'],
                                          validate_headers=not st.session_state['skip_header_validation_checkbox'])

                # Filter genomes
                if st.session_state['remove_contigs_checkbox']:
                    try:
                        makeblastdb.remove_small_contigs(st.session_state['min_length'])
                    except ValueError as e:
                        st.error(e)
                        st.stop()

                # Generating multifasta file to make blast db (validates the headers if enabled)
                try:
                    makeblastdb.generate_multifasta()
                except ValueError as e:
                    st.error(e)
                    st.stop()

                # Creating blast database
                try:
                    with st.spinner('Creating blast database...'):
                        makeblastdb.run()
                except CalledProcessError as e:
                    st.error(e.stderr)
                    raise e

                # Persist the type of the database so the blast query page can validate the selection
                utils.write_db_metadata(Path(Path().cwd(), 'BlastDatabases', st.session_state['new_db_name']),
                                        st.session_state['dbtype'])

                st.success('Done!')


if __name__ == "__main__":
    main()
