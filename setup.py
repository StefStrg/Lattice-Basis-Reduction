#Setup python file for cython program.

from setuptools import setup, Extension
from Cython.Build import cythonize
import numpy as np

extensions = Extension(
    name = "LLL_wrapper",
    sources = ["LLL_wrapper.pyx","LLL.c"],
    include_dirs = [np.get_include(),"."],
    libraries = ["m"],
    extra_compile_args = ["-O3"],
)
setup(
    ext_modules = cythonize(extensions, compiler_directives={"language_level": "3"}),
)
