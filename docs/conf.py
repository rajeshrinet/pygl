# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
import os
import sys

# -- Project information -----------------------------------------------------

project = 'PyGL'
copyright = '2020, Rajesh Singh'


# The full version, including alpha/beta/rc tags
# Import pygl here so that a missing dependency stops the build with an error;
# otherwise autodoc only warns, and the API pages come out empty.
import pygl
release = pygl.__version__


# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.coverage',
    'sphinx.ext.napoleon',
    'myst_nb',                 # Markdown pages and Jupyter notebooks
    # 'numpydoc'
]

# The example notebooks are shown with the outputs saved in them; they are not run during the build.
nb_execution_mode = "off"
myst_enable_extensions = ["dollarmath", "amsmath"]
myst_heading_anchors = 3
suppress_warnings = ["myst.header"]    # some notebooks start at a level-2 heading

# Copy the example notebooks (and their README, used as the index page) from ../examples
# into docs/examples, because Sphinx only reads files inside the docs folder.
import pathlib, shutil
_docs = pathlib.Path(__file__).resolve().parent
_src, _dst = _docs.parent / "examples", _docs / "examples"
_dst.mkdir(exist_ok=True)
for _f in sorted(_src.glob("*.ipynb")) + [_src / "README.md", _src / "banner.jpeg"]:
    shutil.copy2(_f, _dst / _f.name)

autodoc_member_order = 'bysource'
autodoc_inherit_docstrings = False
napoleon_numpy_docstring = True
pygments_style = 'sphinx'

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']


# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = "sphinx_rtd_theme"

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
master_doc = 'index'
