:html_theme.sidebar_secondary.remove:

.. rst-class:: reference-page

{{ name | underline }}

.. currentmodule:: {{ module }}

{% if module == "PyMieSim.single.source" %}
.. include:: /code/sources/{{ name }}.inc
{% else %}
.. autoclass:: {{ objname }}
   :member-order: bysource
{%- if module.startswith("PyMieSim.single.representations") %}
   :inherited-members:
{%- elif module.startswith("PyMieSim.single.") or module == "PyMieSim.polarization" %}
   :special-members: __init__
{%- elif module == "PyMieSim.material" %}
   :undoc-members:
{%- endif %}
{% endif %}
