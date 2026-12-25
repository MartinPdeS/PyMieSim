# PyMieSim and PyMieSimX discovery baseline

Snapshot taken 13 December 2026 before deployment. Repeat the same queries monthly and record the time window returned by each provider.

| Measure | PyMieSim | PyMieSimX |
|---|---:|---:|
| GitHub stars | 40 | 0 |
| GitHub forks | 10 | 0 |
| Repository views / unique visitors | 48 / 30 | 12 / 10 |
| Clones / unique cloners | 1,633 / 277 | 1,019 / 253 |
| PyPI Stats last_month downloads | 14,471 | 1,026 |

GitHub traffic covers 28 November through 11 December 2026 UTC. Downloads and clones include automation. None of these counts estimates active researchers. No Search Console, documentation visitor or hosted simulation counts were collected. Missing data should stay blank. No tracking was added.

## Repeat the snapshot

Use a GitHub account with repository traffic access. Retain the dates in the traffic response. The rolling windows can overlap or leave gaps.

```sh
for project in PyMieSim PyMieSimX; do
    gh api "repos/MartinPdeS/$project" --jq '[.stargazers_count,.forks_count,.topics]'
    gh api "repos/MartinPdeS/$project/traffic/views"
    gh api "repos/MartinPdeS/$project/traffic/clones"
    package=$(printf '%s' "$project" | tr '[:upper:]' '[:lower:]')
    curl -fsSL "https://pypistats.org/api/packages/$package/recent"
done
```

## Public surfaces

- Both published documentation homepages had descriptive titles, descriptions, canonical links and Open Graph metadata. Both latest-release sitemaps were reachable. Neither homepage linked directly to the hosted calculator. The new homepages include that link and an indexed worked example.
- The [calculator](https://pymiesim.onrender.com/) serves metadata but initially shows a loading shell to clients without JavaScript. Its robots file permits crawling and names a sitemap. The parameter scan at /experiment responded with a route-specific title. The new static calculator tutorial gives readers the inputs and expected results without requiring Dash to load.
- Both READMEs had calculator graphics. Descriptive text links now survive image blocking. Edit readme.yml and regenerate README.rst with martinpdes-maintenance. Both use the same 500 nm sphere example.
- PyPI JSON for PyMieSim 6.6.1 and PyMieSimX 0.5.11 declared text/x-rst. Both published descriptions passed readme_renderer. The live project pages returned a browser challenge, so visual rendering remains unverified. Local source and wheel distributions passed strict Twine checks.
- After the snapshot, the GitHub topics were updated on both projects. PyMieSim now uses `python` and includes Gaussian beams and core-shell scattering. PyMieSimX includes physics education and interactive visualization.
- After deployment, check the latest sitemaps in Search Console, inspect the new canonical URLs and compare non-branded search clicks over equal windows. Search placement, mobile usability and page speed have not been measured.
