"""Check the Plotly output of standalone gallery examples."""

import runpy
from pathlib import Path
from unittest.mock import patch
import numpy as np
from plotly import graph_objects as go

EXAMPLES = Path(__file__).resolve().parents[2] / "docs" / "examples"


def test_array_scattering_figures():
    """Render two field components, two amplitudes and four Stokes parameters."""
    with patch.object(go.Figure, "show", autospec=True) as show:
        example = runpy.run_path(str(EXAMPLES / "extras" / "array_scattering.py"))
    figures = [call.args[0] for call in show.call_args_list]
    assert [len(figure.data) for figure in figures] == [2, 2, 4]
    for figure in figures:
        for trace in figure.data:
            np.testing.assert_array_equal(trace.x, example["phi"].m_as("radian"))
            assert len(trace.y) == len(trace.x)


def test_gaussian_phase_function_comparison():
    """Preserve the log scale and relative differences for both beam waists."""
    with patch.object(go.Figure, "show", autospec=True) as show:
        example = runpy.run_path(str(EXAMPLES / "interpretation" / "focused_gaussian_phase_function.py"))
    figure = example["figure"]
    show.assert_called_once_with(figure)
    assert figure.layout.yaxis.type == "log"
    reference, *curves = figure.data
    assert len(curves) == 4
    for focused, change in zip(curves[::2], curves[1::2]):
        assert focused.legendgroup == change.legendgroup
        assert change.yaxis == "y2"
        np.testing.assert_allclose(change.y, 100 * (focused.y / reference.y - 1))
