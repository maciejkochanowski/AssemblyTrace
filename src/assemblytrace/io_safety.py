"""Input alias checks and atomic publication of individual text outputs.

Checks are point-in-time protection against accidental overwrites. They do not
sandbox external programs or exclude concurrent hostile filesystem changes.
"""
import os
from pathlib import Path
import tempfile
from typing import Sequence


def _identity(path: Path):
    try:
        resolved = path.resolve()
    except (OSError, RuntimeError) as exc:
        raise ValueError(f'Cannot resolve output/input path {path}: {exc}') from exc
    try:
        info = path.stat()
    except OSError:              # absent, or a name the platform cannot hold (Windows: <, >, ...)
        inode = None
    else:
        inode = (info.st_dev, info.st_ino)
    return resolved, inode


def validate_output_paths(inputs: Sequence[Path], outputs: Sequence[Path]) -> None:
    """Reject outputs aliasing inputs or one another, including existing links.

    Inputs need not be distinct. Paths that do not exist are compared after
    resolving their existing parent symlinks and relative path components.
    """
    input_paths = [(Path(p), _identity(Path(p))) for p in inputs]
    checked_outputs = []
    for value in outputs:
        path = Path(value)
        identity = _identity(path)
        for other, other_identity in input_paths + checked_outputs:
            if (identity[0] == other_identity[0] or
                    (identity[1] is not None and identity[1] == other_identity[1])):
                raise ValueError(f'Output path aliases an input or another output: {path} overlaps {other}')
        checked_outputs.append((path, identity))


def atomic_write_text(path: Path, text: str) -> None:
    """Publish UTF-8 text with a sibling temporary file and atomic replacement.

    A failed write, fsync, or replacement leaves any previous output intact and
    removes the temporary file. Existing destination symlinks are replaced,
    rather than followed. This provides single-file atomicity, not a transaction
    across multiple outputs or protection from arbitrary external commands.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', newline='',
                                         dir=path.parent, prefix=f'.{path.name}.',
                                         suffix='.tmp', delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            try:
                temporary.unlink()
            except FileNotFoundError:
                pass
