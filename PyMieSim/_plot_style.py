"""Shared Plotly presentation for parameter sweeps and 3D scenes."""

from plotly import graph_objects as go


TRANSPARENT = "rgba(0,0,0,0)"
LEGEND_STYLE = dict(bgcolor="rgba(255,255,255,0.97)", bordercolor="#CBD5E1", borderwidth=1, font_color="#243B53")
COLORBAR_STYLE = dict(
    bgcolor=LEGEND_STYLE["bgcolor"],
    bordercolor=LEGEND_STYLE["bordercolor"],
    borderwidth=1,
    tickfont_color=LEGEND_STYLE["font_color"],
    title_font_color=LEGEND_STYLE["font_color"],
    outlinewidth=0,
    # Leave space for the shadow even when long tick labels expand the margin.
    xref="container",
    xanchor="right",
    x=0.98,
    thickness=18,
    len=0.82,
)


# Plotly has no legend and colorbar shadow property. Scope the CSS to this graph so the
# shadow survives redraws without changing other figures on the same page.
_LEGEND_SCRIPT = """
(() => {
    const graph = document.getElementById('{plot_id}');
    const style = document.createElement('style');
    style.textContent = '#' + CSS.escape(graph.id) + ' :is(g.legend > rect.bg, rect.cbbg) {filter: drop-shadow(0 2px 3px rgba(20, 35, 55, 0.20));}';
    graph.appendChild(style);
})();
"""


def _legend_options(*, options):
    """Preserve caller-provided Plotly scripts after applying the legend style."""
    scripts = options.get("post_script") or []
    options["post_script"] = [_LEGEND_SCRIPT, *([scripts] if isinstance(scripts, str) else scripts)]
    return options


class StyledFigure(go.Figure):
    """Apply the legend and colorbar shadow in Plotly's HTML renderers and exports."""

    def show(self, *args, **kwargs):
        """Show the figure using the selected Plotly renderer."""
        return super().show(*args, **_legend_options(options=kwargs))

    def to_html(self, *args, **kwargs):
        """Return the figure as interactive HTML."""
        return super().to_html(*args, **_legend_options(options=kwargs))

    def write_html(self, *args, **kwargs):
        """Write the interactive figure to an HTML file."""
        return super().write_html(*args, **_legend_options(options=kwargs))
