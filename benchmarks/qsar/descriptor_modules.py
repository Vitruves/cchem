#!/usr/bin/env python3
"""Write descriptor_modules.tsv: which source module registers each descriptor.

The benchmark protocol in readme_benchmark.py removes whole descriptor modules
on the panels they were developed against, so it needs an exact module for every
registered name. The registry does not record one, so this script compiles a
copy of src/descriptors/registry.c in which every descriptors_register_<module>()
call reports the names it adds, links it against the release library and runs it.

Usage (after a release build in ./build):
    python benchmarks/qsar/descriptor_modules.py
"""
from __future__ import annotations

import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = ROOT / "src" / "descriptors" / "registry.c"
LIBRARY = ROOT / "build" / "libcchem_lib.a"
OUT = Path(__file__).with_name("descriptor_modules.tsv")

PRELUDE = r"""
#include <stdio.h>
#define PROV_REG(f) do { \
    int before_ = g_descriptor_registry.num_descriptors; \
    descriptors_register_##f(); \
    for (int i_ = before_; i_ < g_descriptor_registry.num_descriptors; i_++) \
        printf("%s\t%s\n", #f, g_descriptor_registry.descriptors[i_].name); \
} while (0)
"""

MAIN = r"""
#include "cchem/cchem.h"
#include "cchem/utils/descriptors.h"
int main(void) { descriptors_init(); return 0; }
"""


def main() -> int:
    if not LIBRARY.exists():
        print(f"missing {LIBRARY}: build the project first", file=sys.stderr)
        return 1
    source, calls = re.subn(
        r"^(\s*)descriptors_register_([a-z0-9_]+)\(\);",
        r"\1PROV_REG(\2);",
        REGISTRY.read_text(),
        flags=re.M,
    )
    if calls == 0:
        print("no descriptors_register_*() calls found in registry.c", file=sys.stderr)
        return 1
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        (tmp_path / "prelude.h").write_text(PRELUDE)
        (tmp_path / "registry.c").write_text(source)
        (tmp_path / "main.c").write_text(MAIN)
        include = ["-I", str(ROOT / "include"), "-I", str(ROOT / "src"), "-I", str(ROOT / "src" / "descriptors")]
        subprocess.run(
            ["cc", "-O1", "-std=c11", *include, "-include", str(tmp_path / "prelude.h"),
             "-c", str(tmp_path / "registry.c"), "-o", str(tmp_path / "registry.o")],
            check=True,
        )
        subprocess.run(
            ["cc", "-O1", "-std=c11", *include, str(tmp_path / "main.c"), str(tmp_path / "registry.o"),
             str(LIBRARY), "-lm", "-lpthread", "-o", str(tmp_path / "list")],
            check=True,
        )
        rows = subprocess.run([str(tmp_path / "list")], check=True, capture_output=True, text=True).stdout
    OUT.write_text("module\tdescriptor\n" + rows)
    print(f"{OUT.relative_to(ROOT)}: {rows.count(chr(10))} descriptors from {calls} modules")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
