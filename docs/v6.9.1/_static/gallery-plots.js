// The theme finishes laying out its navigation after Plotly creates the graphs.
document.addEventListener("DOMContentLoaded", () => {
    const resize = new ResizeObserver(entries => {
        for (const {target, contentRect} of entries) {
            if (contentRect.width > 0) Plotly.Plots.resize(target);
        }
    });
    for (const graph of document.querySelectorAll(".bd-article .js-plotly-plot")) {
        if (graph.layout.width) continue;
        if (graph.layout.xaxis2 || graph.layout.scene2) {
            graph.classList.add("plotly-multipanel");
        }
        resize.observe(graph);
    }
});
