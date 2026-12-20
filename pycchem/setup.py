"""Build the CFFI extension from a repository checkout or a standalone sdist."""
from os.path import abspath
from pathlib import Path
from shutil import copy2

from setuptools import setup
from setuptools.command.sdist import sdist


class NativeSdist(sdist):
    """Include the C sources outside pycchem/ in the release tree only."""

    def make_release_tree(self, base_dir, files):
        # Extension sources from a checkout live in ../src. Do not let
        # setuptools write those paths outside the release directory.
        super().make_release_tree(base_dir, [f for f in files if ".." not in Path(f).parts])
        root = Path(__file__).resolve().parent
        native = root / "native" if (root / "native").is_dir() else root.parent
        target = Path(base_dir) / "native"
        paths = list((native / "include").rglob("*.h"))
        for ext in self.distribution.ext_modules:
            for source in ext.sources:
                path = root / source
                if path.suffix == ".c" and path.is_file():
                    paths.append(path)
                    # Bundle the private headers referenced by this extension.
                    # Public cchem/... includes are already covered above.
                    for line in path.read_text(encoding="utf-8").splitlines():
                        if line.startswith('#include "'):
                            header = line.split('"')[1]
                            if not header.startswith("cchem/"):
                                paths.append(path.parent / header)
        for path in sorted(set(paths)):
            destination = target / Path(abspath(path)).relative_to(native)
            destination.parent.mkdir(exist_ok=True, parents=True)
            copy2(path, destination)


if __name__ == "__main__":
    setup(cffi_modules=["src/pycchem/_ffi_build.py:ffi"], cmdclass={"sdist": NativeSdist})
