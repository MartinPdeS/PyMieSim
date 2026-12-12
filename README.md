# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyMieSim/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                          |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|---------------------------------------------- | -------: | -------: | -------: | -------: | ---------: | --------: |
| PyMieSim/\_native.py                          |       19 |        4 |        2 |        1 |     76.19% |37-38, 58-59 |
| PyMieSim/experiment/distributions.py          |       67 |        1 |       26 |        1 |     97.85% |        36 |
| PyMieSim/experiment/positions.py              |       50 |        4 |       16 |        4 |     87.88% |12, 74, 100, 102 |
| PyMieSim/experiment/setup.py                  |      125 |        3 |       44 |        3 |     96.45% |224, 231, 333 |
| PyMieSim/experiment/utils.py                  |       32 |       32 |       14 |        0 |      0.00% |     1-134 |
| PyMieSim/materials.py                         |       30 |        0 |       14 |        1 |     97.73% |   45-\>48 |
| PyMieSim/measures.py                          |       80 |        1 |       18 |        0 |     98.98% |        38 |
| PyMieSim/optics.py                            |       45 |        3 |       16 |        3 |     90.16% |84, 90, 96 |
| PyMieSim/results.py                           |       93 |        5 |       18 |        5 |     90.99% |32-\>37, 39, 139, 169, 173, 200 |
| PyMieSim/single/api.py                        |       53 |        1 |        4 |        0 |     98.25% |       102 |
| PyMieSim/single/representations/\_plotting.py |       78 |        2 |       32 |        3 |     95.45% |49, 51, 117-\>exit |
| PyMieSim/single/representations/farfields.py  |      152 |       77 |       28 |        6 |     46.11% |224-235, 302-334, 358-370, 404-416, 487-\>exit, 515-534, 559-576, 600-619, 648-687, 704-730, 810, 819, 823, 826-827, 848-854, 871-875 |
| PyMieSim/single/representations/mueller.py    |       95 |        7 |       30 |        5 |     90.40% |161, 167-169, 175, 192, 202 |
| PyMieSim/single/representations/nearfields.py |      261 |       68 |       94 |       19 |     67.04% |25-26, 47, 119-141, 217, 257-\>264, 259-\>261, 261-\>264, 280, 339-344, 375, 407, 424, 431-436, 445, 447, 451, 461, 513-\>483, 517, 560, 641-711 |
| PyMieSim/single/representations/s1s2.py       |       36 |        4 |       14 |        5 |     78.00% |109-110, 112-\>115, 116, 118-\>121, 160 |
| PyMieSim/single/representations/spf.py        |       47 |        2 |        4 |        2 |     92.16% |  201, 205 |
| PyMieSim/single/representations/stokes.py     |       53 |        1 |        4 |        2 |     94.74% |273-\>exit, 305 |
| PyMieSim/single/system\_plot.py               |      111 |        0 |       20 |        2 |     98.47% |144-\>146, 176-\>181 |
| **TOTAL**                                     | **1540** |  **215** |  **408** |   **62** | **82.70%** |           |

6 files skipped due to complete coverage.


## Setup coverage badge

Below are examples of the badges you can use in your main branch `README` file.

### Direct image

[![Coverage badge](https://raw.githubusercontent.com/MartinPdeS/PyMieSim/python-coverage-comment-action-data/badge.svg)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyMieSim/blob/python-coverage-comment-action-data/htmlcov/index.html)

This is the one to use if your repository is private or if you don't want to customize anything.

### [Shields.io](https://shields.io) Json Endpoint

[![Coverage badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/MartinPdeS/PyMieSim/python-coverage-comment-action-data/endpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyMieSim/blob/python-coverage-comment-action-data/htmlcov/index.html)

Using this one will allow you to [customize](https://shields.io/endpoint) the look of your badge.
It won't work with private repositories. It won't be refreshed more than once per five minutes.

### [Shields.io](https://shields.io) Dynamic Badge

[![Coverage badge](https://img.shields.io/badge/dynamic/json?color=brightgreen&label=coverage&query=%24.message&url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FPyMieSim%2Fpython-coverage-comment-action-data%2Fendpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyMieSim/blob/python-coverage-comment-action-data/htmlcov/index.html)

This one will always be the same color. It won't work for private repos. I'm not even sure why we included it.

## What is that?

This branch is part of the
[python-coverage-comment-action](https://github.com/marketplace/actions/python-coverage-comment)
GitHub Action. All the files in this branch are automatically generated and may be
overwritten at any moment.