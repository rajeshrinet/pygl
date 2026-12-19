import numpy
import os, sys, re
from setuptools import setup, Extension
from Cython.Build import cythonize
import Cython.Compiler.Options
Cython.Compiler.Options.annotate=True


if 'darwin'==(sys.platform).lower():
    extension1 = Extension('pygl/*', ['pygl/*.pyx'],
        include_dirs=[numpy.get_include()],
        extra_compile_args=['-mmacosx-version-min=10.9'],
        extra_link_args=['-mmacosx-version-min=10.9'],
    )
else:
    extension1 = Extension('pygl/*', ['pygl/*.pyx'],
        include_dirs=[numpy.get_include()],
    )




with open("README.md", "r") as fh:
    long_description = fh.read()


cwd = os.path.abspath(os.path.dirname(__file__))
with open(os.path.join(cwd, 'pygl', '__init__.py')) as fp:
    for line in fp:
        m = re.search(r'^\s*__version__\s*=\s*([\'"])([^\'"]+)\1\s*$', line)
        if m:
            version = m.group(2)
            break
    else:
        raise RuntimeError('Unable to find own __version__ string')


setup(
    name='pygl',
    version=version,
    url='https://github.com/rajeshrinet/pygl',
	project_urls={
            "Documentation": "https://pygl.readthedocs.io",
            "Source": "https://github.com/rajeshrinet/pygl",
			},
    author='The pygl team',
    author_email = 'pygl@googlegroups.com',
    license='MIT',
    description='PyGL: numerical library for statistical field theories, active and passive, in Python',
    long_description=long_description,
    long_description_content_type='text/markdown',
    platforms='tested on Linux, macOS, and windows',
    ext_modules=cythonize([extension1],
        compiler_directives={'language_level': 3},
        ),
    libraries=[],
    install_requires=['cython','numpy','scipy','sympy'],
    extras_require={'progress': ['tqdm'], 'test': ['pytest']},
    python_requires='>=3.8',
    packages=['pygl'],
    include_package_data=True,
    setup_requires=['wheel'],
    classifiers=[
        'License :: OSI Approved :: MIT License',
        'Programming Language :: Python :: 3',
        'Programming Language :: Python :: 3.7',
        'Topic :: Scientific/Engineering',
        'Topic :: Scientific/Engineering :: Mathematics',
        'Intended Audience :: Science/Research',
        'Intended Audience :: Education',
        ],
)
