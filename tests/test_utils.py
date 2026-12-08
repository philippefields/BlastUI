from scripts import utils


def test_required_dbtype():
    assert utils.required_dbtype('blastn') == 'nucl'
    assert utils.required_dbtype('blastx') == 'nucl'
    assert utils.required_dbtype('tblastn') == 'nucl'
    assert utils.required_dbtype('blastp') == 'prot'
    assert utils.required_dbtype('tblastx') == 'prot'


def test_write_and_read_db_metadata(tmp_path):
    db_dir = tmp_path / 'my_db'

    utils.write_db_metadata(db_dir, 'nucl')

    assert (db_dir / 'metadata.json').exists()
    assert utils.read_db_metadata(db_dir) == {'dbtype': 'nucl'}

    # Rewriting over an existing metadata file replaces it
    utils.write_db_metadata(db_dir, 'prot')
    assert utils.read_db_metadata(db_dir) == {'dbtype': 'prot'}


def test_read_db_metadata_missing(tmp_path):
    assert utils.read_db_metadata(tmp_path / 'no_such_db') is None


def test_read_db_metadata_corrupt(tmp_path):
    (tmp_path / 'metadata.json').write_text('this is not json')
    assert utils.read_db_metadata(tmp_path) is None
