"""Safety and reproducibility contracts for the artifact environment runner."""
import argparse
import io
from pathlib import Path
import sys
import tarfile

import pytest
from validation.check_environment_matrix import outside_source, parse_environment, safe_extract, sha256


def test_environment_argument_preserves_venv_executable_path():
    name, python = parse_environment('py312-minimal=' + sys.executable)
    assert name == 'py312-minimal'
    assert python == Path(sys.executable).absolute()
    for value in ('../escape=' + sys.executable, 'bad', 'x=/does/not/exist'):
        with pytest.raises(argparse.ArgumentTypeError):
            parse_environment(value)


def test_output_must_be_outside_source(tmp_path):
    source = tmp_path / 'source'
    source.mkdir()
    with pytest.raises(ValueError, match='outside source'):
        outside_source(source / 'work' / 'runtime', source)
    outside_source(tmp_path / 'runtime', source)


@pytest.mark.parametrize('kind', ['traversal', 'absolute', 'symlink'])
def test_sdist_rejects_unsafe_archive_before_extracting(tmp_path, kind):
    archive = tmp_path / 'bad.tar.gz'
    with tarfile.open(archive, 'w:gz') as out:
        good = tarfile.TarInfo('package/good')
        good.size = 2
        out.addfile(good, io.BytesIO(b'ok'))
        bad = tarfile.TarInfo('../escape' if kind == 'traversal' else '/absolute' if kind == 'absolute' else 'package/link')
        if kind == 'symlink':
            bad.type = tarfile.SYMTYPE
            bad.linkname = '../../escape'
        out.addfile(bad)
    destination = tmp_path / 'unpacked'
    destination.mkdir()
    with pytest.raises(ValueError, match='Unsafe sdist'):
        safe_extract(archive, destination)
    assert not list(destination.iterdir())


def test_artifact_digest_changes_when_bytes_change(tmp_path):
    artifact = tmp_path / 'release.whl'
    artifact.write_bytes(b'first release')
    first = sha256(artifact)
    artifact.write_bytes(b'changed release')
    assert len(first) == 64
    assert sha256(artifact) != first
