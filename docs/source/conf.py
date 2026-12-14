"""Sphinx configuration for PyMieSim documentation."""

from html import escape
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
# Plotly figures are embedded as HTML and have no Matplotlib thumbnail.
examples = featured.copy()
preview_root = docs_source / "_static" / "examples"
for preview in sorted(preview_root.rglob("*.png")):
    document = "gallery/" + preview.relative_to(preview_root).with_suffix("").as_posix()
    examples.setdefault(document, {})["image"] = preview.relative_to(docs_source).as_posix()

globals().update(
    configure(
        project=package_name,
        package=package_name,
        version="auto",
        author="Martin Poinsinet de Sivry-Houle",
        repository=f"MartinPdeS/{package_name}",
        logo="_static/logo.png",
        favicon="_static/favicon.png",
        prefer_installed_package=True,
        docs_root=docs_source,
        profile="scientific-gallery",
        homepage={
            "eyebrow": "Python documentation",
            "description": "Simulate light scattering by spheres, core-shell particles and infinite cylinders. Predict detector signals or fit measurements.",
            "links": {"Get started": "getting_started", "Explore examples": "examples"},
            "install": "pip install PyMieSim",
            "image": "_static/scattering-volume.svg",
            "image_alt": "A 1 µm sphere scatters 532 nm light mainly forward. Radius and color show unpolarized intensity relative to the peak, from −50 to 0 dB.",
            "featured": list(featured),
        },
        gallery={"index": "examples", "card_width": 238, "examples": examples},
        gallery_sections=gallery_sections,
        gallery_default_thumb=str(docs_source / "_static" / "gallery-default.png"),
        gallery_options={"capture_repr": ()},
        logo_text="",
        logo_alt_text=f"{package_name} light-scattering logo",
        html_theme_options={"logo": {"image_dark": "_static/logo-dark.png"}},
        html_css_files=["layout.css"],
    )
)

html_sidebars = {"code/generated/*": ["api-sidebar.html"]}


def use_example_sections(app, pagename, templatename, context, doctree):
    """Keep the homepage gallery link but render the topic grid from examples.rst."""
    if pagename == "examples":
        context["mpd_gallery"] = {}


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


def setup(app):
    """Register HTML documentation hooks."""
    app.connect("html-page-context", use_example_sections)
    app.connect("html-page-context", add_search_metadata)
    app.connect("build-finished", write_sitemap)
    app.connect("html-page-context", add_api_anchor_redirect)
