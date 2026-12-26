"""Sphinx configuration for PyMieSim documentation."""

from html import escape
from textwrap import indent
import plotly.io as pio
from plotly.io.base_renderers import ExternalRenderer
from plotly.offline import get_plotlyjs
import json
import subprocess
import sys
from pathlib import Path
from textwrap import shorten
from docutils import nodes
from markupsafe import Markup
from PyOptik.directories import user_data_path
from martinpdes_docs import configure


# Gallery examples use named PyOptik materials. Initialize their local catalog
# on fresh documentation runners before Sphinx executes those examples.
if not (user_data_path / "rii" / "catalog-nk.yml").is_file():
    subprocess.run([sys.executable, "-m", "PyOptik", "setup", "--no-progress"], check=True)


class GalleryRenderer(ExternalRenderer):
    """Keep interactive figures until Sphinx Gallery finishes the current block."""

    post_script = None

    def render(self, fig_dict):
        """Collect one standalone plot without starting a browser."""
        fragments.append(pio.to_html(fig_dict, full_html=False, include_plotlyjs=False, post_script=self.post_script,
                                     config={"responsive": True, "displaylogo": False}))


def scrape_plotly(block, block_vars, gallery_conf, **kwargs):
    """Embed the current block's figures in the HTML documentation."""
    content = "\n".join(fragments)
    fragments.clear()
    if not content:
        return ""
    return "\n.. raw:: html\n\n" + indent(content, "    ") + "\n\n"


def install_plotly(app, exception):
    """Share one offline copy of Plotly.js across all gallery pages."""
    if exception is None and app.builder.format == "html":
        (Path(app.outdir) / "_static" / "plotly.min.js").write_text(get_plotlyjs(), encoding="utf-8")


fragments = []
pio.renderers["pymiesim_gallery"] = GalleryRenderer()
pio.renderers.default = "pymiesim_gallery"


def gallery_subsection_order(path):
    """Sort gallery subsections alphabetically, with GLMT last in validation."""
    return Path(path).parts[-2:] == ("validation", "glmt"), path


package_name = "PyMieSim"
docs_source = Path(__file__).resolve().parent
gallery_sections = [
    "applications",
    "single",
    "experiment",
    "inverse",
    "interpretation",
    "benchmarks",
    "validation",
    "extras",
]

featured = {
    "gallery/interpretation/phase_function_size_regimes": {"title": "See how size shapes scattering", "tags": ["phase function", "sphere"]},
    "gallery/single/spf": {"title": "Explore a core-shell scattering pattern"},
    "gallery/applications/coatings": {"title": "Separate coating and size effects"},
    "gallery/interpretation/inverse_spectrum_diagnostics": {"title": "Fit a sphere to a spectrum"},
}
# Share the catalog previews with the native section galleries. Plotly HTML
# and printed results otherwise leave Sphinx Gallery with stale or default PNGs.
gallery_previews = {}
examples = featured.copy()
preview_root = docs_source / "_static" / "examples"
for preview in sorted(preview_root.rglob("*.png")):
    document = "gallery/" + preview.relative_to(preview_root).with_suffix("").as_posix()
    image_path = preview.relative_to(docs_source).as_posix()
    examples.setdefault(document, {})["image"] = image_path
    section, name = document.rsplit("/", 1)
    gallery_previews[f"/{section}/images/thumb/sphx_glr_{name}_thumb.png"] = "/" + image_path

globals().update(
    configure(
        project=package_name,
        package=package_name,
        version="auto",
        author="Martin Poinsinet de Sivry-Houle",
        repository=f"MartinPdeS/{package_name}",
        logo="../images/logo-light.svg",
        favicon="_static/favicon.png",
        prefer_installed_package=True,
        docs_root=docs_source,
        profile="scientific-gallery",
        homepage={
            "eyebrow": "Python documentation",
            "description": "Simulate light scattering by layered spheres, interacting sphere clusters and infinite cylinders. Explore complex fields, resonances and parameter sweeps.",
            "links": {"Get started": "getting_started", "Explore examples": "examples"},
            "install": "pip install PyMieSim",
            "image": "_static/scattering-volume.svg",
            "image_alt": "A 1 µm sphere scatters 532 nm light mainly forward. Radius and color show unpolarized intensity relative to the peak, from −50 to 0 dB.",
            "featured": list(featured),
        },
        gallery={"index": "examples", "card_width": 238, "examples": examples},
        gallery_sections=gallery_sections,
        gallery_default_thumb=str(docs_source / "_static" / "code-output.png"),
        gallery_options={
            "capture_repr": (),
            "image_scrapers": (scrape_plotly,),
            "reset_modules": (),
            "subsection_order": gallery_subsection_order,
        },
        logo_text="",
        logo_alt_text=f"{package_name} light-scattering logo",
        html_theme_options={"logo": {"image_dark": "../images/logo-dark.svg"}},
        html_css_files=["layout.css"],
    )
)

html_sidebars = {"code/generated/*": ["api-sidebar.html"]}


def add_api_anchor_redirect(app, pagename, templatename, context, doctree):
    """Forward bookmarks from the former module pages to their class pages."""
    if pagename in {"code/single", "code/experiment", "code/material", "code/polarization"}:
        app.add_js_file("api-bookmarks.js", defer="defer")


html_baseurl = f"https://martinpdes.github.io/{project}/docs/latest/"
preview_url = html_baseurl + "_static/thumbnail.png"


def add_search_metadata(app, pagename, templatename, context, doctree):
    """Describe each document using its title and first explanatory paragraph."""
    if doctree is None or not context.get("pageurl"):
        return
    title = Markup(context["title"]).striptags()
    if pagename == "index":
        title = context["title"] = "Mie scattering simulations in Python"
        description = "Calculate Mie scattering by spheres, core-shell particles and infinite cylinders in Python. Explore detector coupling, parameter sweeps and inverse fitting."
        schema = {
            "@context": "https://schema.org",
            "@type": "SoftwareSourceCode",
            "name": project,
            "codeRepository": f"https://github.com/MartinPdeS/{project}",
            "url": context["pageurl"],
            "description": description,
            "programmingLanguage": ["Python", "C++"],
        }
        context["metatags"] += f'<script type="application/ld+json">{json.dumps(schema)}</script>'
    else:
        # Sphinx-Gallery wraps its download prompt and file links in containers.
        paragraphs = (
            node.astext() for node in doctree.findall(nodes.paragraph)
            if isinstance(node.parent, (nodes.section, nodes.document)) or not pagename.startswith("gallery/")
        )
        summary = next((text for text in paragraphs if len(text) >= 45), None)
        if not summary and pagename.startswith("gallery/") and not pagename.endswith("/index"):
            summary = "Run this PyMieSim light scattering example in Python and download the source code."
        summary = summary or f"Explore the {project} Python documentation."
        description = shorten(f"{title} — {summary}", width=165, placeholder="…")
    context["metatags"] += (
        f'<meta name="description" content="{escape(description)}">'
        f'<meta property="og:title" content="{escape(title)}">'
        f'<meta property="og:description" content="{escape(description)}">'
        f'<meta property="og:url" content="{escape(context["pageurl"])}">'
        f'<meta property="og:image" content="{preview_url}">'
        '<meta property="og:type" content="website">'
        '<meta name="twitter:card" content="summary_large_image">'
    )


def write_sitemap(app, exception):
    """List published documents under the stable latest release URL."""
    if exception or app.builder.name != "html":
        return
    entries = "".join(
        f"<url><loc>{escape(html_baseurl + app.builder.get_target_uri(name))}</loc></url>"
        for name in sorted(app.env.found_docs)
        if name != "sg_execution_times" and not name.endswith("/sg_execution_times")
    )
    sitemap = Path(app.outdir) / "sitemap.xml"
    sitemap.write_text(f'<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">{entries}</urlset>', encoding="utf-8")


def order_gaussian_examples(app, pagename, templatename, context, doctree):
    """Group the four cross-topic Gaussian examples at the end of the catalog."""
    if pagename != "examples":
        return

    documents = (
        "gallery/single/focused_gaussian_coupling",
        "gallery/interpretation/focused_gaussian_phase_function",
        "gallery/interpretation/displaced_gaussian_phase_function",
        "gallery/experiment/sphere/focused_gaussian_position_scans",
    )
    cards = {card["doc"]: card for card in context["mpd_cards"]}
    for group in context["mpd_groups"]:
        group["cards"] = [card for card in group["cards"] if card["doc"] not in documents]
    context["mpd_groups"].append({
        "title": "Focused Gaussian illumination",
        "cards": [cards[document] for document in documents],
    })


def use_gallery_previews(app, doctree):
    """Select the matching example preview before Sphinx collects image dependencies."""
    for image in doctree.findall(nodes.image):
        if image["uri"] in gallery_previews:
            image["uri"] = gallery_previews[image["uri"]]


def setup(app):
    """Register HTML documentation hooks."""
    app.connect("doctree-read", use_gallery_previews, priority=400)
    # MartinPdeS-docs builds the catalog at priority 850.
    app.connect("html-page-context", order_gaussian_examples, priority=900)
    app.connect("html-page-context", add_search_metadata)
    app.add_js_file("plotly.min.js")
    app.add_js_file("gallery-plots.js")
    app.connect("build-finished", install_plotly)
    app.connect("build-finished", write_sitemap)
    app.connect("html-page-context", add_api_anchor_redirect)
