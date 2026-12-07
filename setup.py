"""Optionally compiles hgvs_extractor.extractor with mypyc, for about twice the speed.

The module is plain Python and always stays usable: if mypyc (part of mypy) or a C compiler is
missing, or the build fails, the extension is skipped (optional=True) and the pure Python module
is used, with the same results.  Set HGVS_EXTRACTOR_PURE=1 to skip it, for example to build the
universal wheel."""

import os
import platform

from setuptools import setup

extensions = []
if not os.environ.get("HGVS_EXTRACTOR_PURE") and platform.python_implementation() == "CPython":
    try:
        from mypyc.build import mypycify
    except ImportError:  # pragma: no cover
        pass
    else:
        extensions = mypycify(["src/hgvs_extractor/extractor.py"])
        for extension in extensions:
            extension.optional = True

setup(ext_modules=extensions)
