PyMieSim
========

.. image:: https://raw.githubusercontent.com/MartinPdeS/PyMieSim/HEAD/docs/images/logo-light.svg#gh-light-mode-only
   :alt: PyMieSim logo
   :width: 100%

.. image:: https://raw.githubusercontent.com/MartinPdeS/PyMieSim/HEAD/docs/images/logo-dark.svg#gh-dark-mode-only
   :alt: PyMieSim logo
   :width: 100%

Simulate Mie scattering, optical fields and detector coupling in Python for spheres, coated particles and cylinders.

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

`Open the free online Mie scattering calculator <https://pymiesim.onrender.com/>`__ to try a simulation without installing Python.

Calculate light scattering by spheres, concentric layers, and infinite cylinders.
Use ``SphereCluster`` for a few interacting spheres or ``ParticlePopulation``
to average independent particles. Explore the
`coupled and layered sphere examples <https://martinpdes.github.io/PyMieSim/docs/latest/workflows/spherical_waves.html>`__.

Upgrading from 6.x? The `migration guide <https://martinpdes.github.io/PyMieSim/docs/latest/migration-v7.html>`__
covers labeled results, paired sweeps, and sampled fields.

For a homogeneous or core-shell sphere illuminated by an unclipped Gaussian beam, use
``Gaussian(waist=..., optical_power=...)`` to compute complex far fields and
detector power with generalized Lorenz–Mie theory (GLMT). Use the particle's
``position`` to specify its center relative to the beam waist.
``GaussianPlaneWave`` instead uses a plane-wave scattering pattern.
See the `GLMT equations and examples <https://martinpdes.github.io/PyMieSim/docs/latest/theory.html#gaussian-glmt>`__.

|mps-docs| |mps-python|

.. figure:: https://raw.githubusercontent.com/MartinPdeS/PyMieSim/HEAD/docs/images/Qsca_diameter.png

   Scattering efficiency as a function of sphere diameter.

Installation
------------

Requires Python ``>=3.10``.

**PyPI**

.. code-block:: bash

   python -m pip install PyMieSim

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes pymiesim

Calculate the scattering efficiency of a sphere
-----------------------------------------------

A 500 nm sphere of index 1.4 in air at 650 nm has a scattering efficiency of about 1.629.

.. code-block:: python

   from PyMieSim import PlaneWave, Simulation, Sphere, ureg

   source = PlaneWave(
       wavelength=650 * ureg.nanometer,
       polarization=0 * ureg.degree,
       amplitude=1 * ureg.volt / ureg.meter,
   )
   sphere = Sphere(diameter=500 * ureg.nanometer, material=1.4, medium=1.0)
   simulation = Simulation(scatterer=sphere, source=source)
   print(simulation.run("Qsca").quantity)

`View the example source <https://github.com/MartinPdeS/PyMieSim/blob/HEAD/docs/snippets/sphere.py>`__.

Documentation
-------------

Use the `PyMieSim documentation <https://martinpdes.github.io/PyMieSim/>`__ to work through
examples and look up the inputs and return values of individual functions.

Next steps
----------

Explore the `scientific application gallery <https://martinpdes.github.io/PyMieSim/docs/latest/gallery/applications/index.html>`__.

`Sweep the sphere diameter <https://github.com/MartinPdeS/PyMieSim/blob/HEAD/docs/examples/experiment/sphere/Qsca_vs_diameter.py>`__
or explore `focused Gaussian beams with GLMT <https://martinpdes.github.io/PyMieSim/docs/latest/theory.html#gaussian-glmt>`__.
See the `usage guide <https://github.com/MartinPdeS/PyMieSim/blob/HEAD/USAGE.rst>`__
or `open the notebook in Colab <https://colab.research.google.com/github/MartinPdeS/PyMieSim/blob/master/notebook.ipynb>`__.

Citation
--------

Cite the `PyMieSim paper in Optics Continuum <https://doi.org/10.1364/OPTCON.473102>`__
and report the software version. The `Zenodo project DOI <https://doi.org/10.5281/zenodo.4556073>`__
covers all archived releases.

Contributing
------------

|mps-ci| |mps-coverage|

For an editable source installation:

.. code-block:: bash

   git clone https://github.com/MartinPdeS/PyMieSim.git
   cd PyMieSim
   python -m pip install -e .

For development setup, tests, and pull requests, see the `contributing guide <https://github.com/MartinPdeS/PyMieSim/blob/HEAD/CONTRIBUTING.md>`__.

Contact
-------

For questions, contact `Martin Poinsinet de Sivry-Houle <mailto:martin.poinsinet.de.sivry@gmail.com?subject=PyMieSim>`__.

License
-------

Read the `PyMieSim license <https://github.com/MartinPdeS/PyMieSim/blob/HEAD/LICENSE>`__.

.. |mps-python| image:: https://img.shields.io/pypi/pyversions/pymiesim.svg?style=flat&labelColor=282D35&logoColor=white&label=Python&logo=python&color=505E70
   :height: 22px
   :alt: Supported Python versions
   :target: https://pypi.org/project/pymiesim/

.. |mps-pypi| image:: https://img.shields.io/pypi/v/pymiesim.svg?style=flat&labelColor=282D35&logoColor=white&label=PyPI&logo=pypi&color=23679C
   :width: 110px
   :height: 22px
   :alt: PyPI version
   :target: https://pypi.org/project/pymiesim/

.. |mps-downloads| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpepy.tech%2Fbadge%2Fpymiesim&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=23679C
   :width: 165px
   :height: 22px
   :alt: Total PyPI downloads
   :target: https://pepy.tech/projects/pymiesim

.. |mps-pypi-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpypi.org%2Frss%2Fproject%2Fpymiesim%2Freleases.xml&query=substring%28%2Frss%2Fchannel%2Fitem%5B1%5D%2FpubDate%2C+6%2C+11%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=pypi&color=23679C
   :width: 167px
   :height: 22px
   :alt: Latest PyPI release date
   :target: https://pypi.org/project/pymiesim/#history

.. |mps-docs| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/PyMieSim/deploy_documentation.yml?style=flat&labelColor=282D35&logoColor=white&label=Docs&logo=readthedocs
   :height: 22px
   :alt: Documentation
   :target: https://martinpdes.github.io/PyMieSim/

.. |mps-ci| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/PyMieSim/tests.yml?style=flat&labelColor=282D35&logoColor=white&label=Tests&logo=githubactions
   :height: 22px
   :alt: Tests
   :target: https://github.com/MartinPdeS/PyMieSim/actions/workflows/tests.yml

.. |mps-coverage| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FPyMieSim%2Fpython-coverage-comment-action-data%2Fbadge.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Coverage&logo=codecov&color=505E70
   :height: 22px
   :alt: Test coverage
   :target: https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyMieSim/blob/python-coverage-comment-action-data/htmlcov/index.html

.. |mps-conda| image:: https://img.shields.io/conda/vn/martinpdes/pymiesim?style=flat&labelColor=282D35&logoColor=white&label=Conda&logo=anaconda&color=286A50
   :width: 110px
   :height: 22px
   :alt: Conda version
   :target: https://anaconda.org/martinpdes/pymiesim

.. |mps-conda-downloads| image:: https://img.shields.io/conda/dn/martinpdes/pymiesim?style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=286A50
   :width: 165px
   :height: 22px
   :alt: Total Conda downloads
   :target: https://anaconda.org/martinpdes/pymiesim

.. |mps-conda-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fanaconda.org%2Fmartinpdes%2Fpymiesim%2Fbadges%2Flatest_release_date.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=anaconda&color=286A50
   :width: 167px
   :height: 22px
   :alt: Latest Conda release date
   :target: https://anaconda.org/martinpdes/pymiesim
