import sys
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent.parent / 'src'

# The application code lives in src/ and imports its modules as `scripts.*`,
# so src/ needs to be on the path for the tests to import them.
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))
