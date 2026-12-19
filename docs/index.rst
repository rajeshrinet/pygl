PyGL API
==================================
.. image:: ../examples/banner.jpeg 
  :width: 800
  :alt: PyGL banner



`PyGL <https://github.com/rajeshrinet/pygl>`_ is a numerical library for statistical field theory in Python. The name GL corresponds to the Ginzburg–Landau theory. The library has been specifically designed to study field theories without time-reversal symmetry. The library can be used to study models of statistical physics of various symmetries and conservation laws. In particular, we allow models with mass and momentum conservations. The library constructs differentiation matrices using finite-difference and spectral methods. To study the role of momentum conservation, the library also allows computing fluid flow from the solution of the Stokes equation.

Please see installation instructions and more details in the `README.md <https://github.com/rajeshrinet/pygl/blob/master/README.md>`_ on GitHub. 




Examples
========

Notebooks with worked examples, from Fourier methods to Models A, B and H, active models and Gray–Scott
patterns. They are shown with their saved outputs; to run them, see the `README <https://github.com/rajeshrinet/pygl/blob/master/README.md>`_.

.. toctree::
   :maxdepth: 1

   examples/README

.. toctree::
   :hidden:
   :glob:

   examples/[0-9]*


API Reference
=============

.. toctree::
   :maxdepth: 1

   
   model
   dms
   solvers
   utils


Changelog
=========

.. toctree::
   :maxdepth: 1

   changelogs
