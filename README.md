# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyMieSim/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                          |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|---------------------------------------------- | -------: | -------: | -------: | -------: | ---------: | --------: |
| PyMieSim/\_native.py                          |       19 |        4 |        2 |        1 |     76.19% |37-38, 58-59 |
| PyMieSim/experiment/convergence.py            |       30 |        5 |       14 |        5 |     77.27% |72, 75, 81, 83, 86 |
| PyMieSim/experiment/distributions.py          |      127 |       11 |       66 |        9 |     89.64% |39, 46, 48, 52, 67, 74-75, 78, 82, 93, 139 |
| PyMieSim/experiment/positions.py              |       50 |        4 |       16 |        4 |     87.88% |12, 74, 100, 102 |
| PyMieSim/experiment/setup.py                  |      142 |        5 |       52 |        5 |     94.85% |207, 278, 285, 291, 397 |
| PyMieSim/experiment/utils.py                  |       32 |       32 |       14 |        0 |      0.00% |     1-134 |
| PyMieSim/materials.py                         |       30 |        0 |       14 |        1 |     97.73% |   45-\>48 |
| PyMieSim/measures.py                          |       80 |        1 |       18 |        0 |     98.98% |        38 |
| PyMieSim/optics.py                            |       45 |        3 |       16 |        3 |     90.16% |84, 90, 96 |
| PyMieSim/population.py                        |       47 |        4 |       16 |        2 |     90.48% |47, 51, 58-59 |
| PyMieSim/result\_plot.py                      |      129 |       11 |       66 |       12 |     87.18% |75, 80-\>82, 119, 124, 128, 132, 144, 153-\>152, 183, 186, 226-\>239, 240-243 |
| PyMieSim/results.py                           |      111 |        6 |       28 |        7 |     90.65% |29-\>34, 36, 153, 192, 199-\>201, 212, 216, 246 |
| PyMieSim/single/api.py                        |       61 |        1 |        6 |        0 |     98.51% |       128 |
| PyMieSim/single/multipoles.py                 |       46 |        2 |        8 |        2 |     92.59% |    88, 91 |
| PyMieSim/single/representations/\_plotting.py |       95 |       10 |       44 |        5 |     86.33% |73-80, 94, 98-101, 143, 145 |
| PyMieSim/single/representations/farfields.py  |      138 |       30 |       24 |        5 |     75.93% |227-238, 342, 363-375, 403-415, 740, 746, 753-754, 774-780, 797-801 |
| PyMieSim/single/representations/mueller.py    |       90 |        5 |       26 |        3 |     93.10% |162, 168-170, 199 |
| PyMieSim/single/representations/nearfields.py |      249 |       58 |       84 |       19 |     70.87% |24-25, 46, 153, 193-\>200, 195-\>197, 197-\>200, 216, 275-280, 311, 343, 360, 367-372, 381, 383, 387, 397, 460-\>434, 464, 510, 589-658 |
| PyMieSim/single/representations/s1s2.py       |       21 |        1 |        4 |        1 |     92.00% |       117 |
| PyMieSim/single/representations/spf.py        |       41 |        2 |        4 |        2 |     91.11% |  199, 203 |
| PyMieSim/single/representations/stokes.py     |       41 |        1 |        2 |        1 |     95.35% |       273 |
| PyMieSim/single/system\_plot.py               |      123 |        2 |       32 |        3 |     96.77% |43, 48, 171-\>173 |
| **TOTAL**                                     | **1900** |  **198** |  **570** |   **90** | **86.56%** |           |

7 files skipped due to complete coverage.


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