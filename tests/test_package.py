"""Check the complete source stream before extracting any files."""
import gzip
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import package


class SourceArchive(unittest.TestCase):
    def test_end_markers_and_checksum(self):
        files = {'main.tex': b'hello'}
        original = package.source(files)
        tar = gzip.decompress(original)
        with tempfile.TemporaryDirectory() as tmp:
            archive = Path(tmp) / 'test.tar.gz'
            dest = Path(tmp) / 'out'
            for blob in (original[:-8], original[:-8] + bytes(8), original + gzip.compress(b'extra'),
                         gzip.compress(tar[:1024]), gzip.compress(tar[:-1]), gzip.compress(tar + bytes(511) + b'x')):
                archive.write_bytes(blob)
                with patch.object(package, 'ARCHIVE', archive), self.assertRaises(ValueError):
                    package.unpack(files, dest)
                self.assertFalse(dest.exists())


if __name__ == '__main__':
    unittest.main()
