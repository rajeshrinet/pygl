from .grid import Grid
from .model import Model
from . import symbolic
from . import analysis

try:                                   # Cython modules: finite differences, Stokes, utilities
    from . import dms, solvers, utils
except ImportError:                    # not compiled yet
    pass
from . import models

## latest version of PyGL
__version__ = "3.0.0.dev0"
