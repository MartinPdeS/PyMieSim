"""Check particle-cluster geometry and Plotly rendering."""

import pytest
from PyMieSim import Sphere, SphereCluster, ureg


def test_geometry_plot():
    """Plot distinct spherical surfaces at the actual positions and sizes."""
    first = Sphere(diameter=200 * ureg.nm, material=1.5, medium=1., position=[-150, 0, 0] * ureg.nm)
    second = Sphere(diameter=100 * ureg.nm, material=1.8, medium=1., position=[150, 0, 0] * ureg.nm)
    figure = SphereCluster(particles=[first, second]).plot(show=False)
    assert len(figure.data) == 2
    assert figure.layout.scene.aspectmode == "data"
    assert figure.data[0].x.max() == pytest.approx(-50)
    assert figure.data[1].x.max() == pytest.approx(200)


def test_overlap_rejected():
    """Reject intersecting interiors instead of silently plotting invalid geometry."""
    first = Sphere(diameter=200 * ureg.nm, material=1.5, medium=1., position=[0, 0, 0] * ureg.nm)
    second = Sphere(diameter=200 * ureg.nm, material=1.5, medium=1., position=[100, 0, 0] * ureg.nm)
    with pytest.raises(ValueError, match="overlap"):
        SphereCluster(particles=[first, second])
