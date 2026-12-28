from __future__ import annotations

import sys
from setuptools import Extension, setup

if sys.platform == "win32":
    ext_modules: list[Extension] = []
else:
    ext_modules = [
        Extension(
            name="snvler._native._core",
            sources=["src/snvler/_native/native_ext.cpp"],
            language="c++",
            extra_compile_args=["-O3", "-std=c++17"],
            libraries=["z"],
            optional=True,
        )
    ]

setup(ext_modules=ext_modules)
