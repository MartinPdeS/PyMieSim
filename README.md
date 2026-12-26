# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyMieSim/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                          |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|---------------------------------------------- | -------: | -------: | -------: | -------: | ---------: | --------: |
| PyMieSim/\_native.py                          |       19 |        4 |        2 |        1 |     76.19% |37-38, 58-59 |
| PyMieSim/beam\_shape.py                       |      116 |       11 |       54 |       11 |     87.06% |89, 93, 95, 97, 101, 106, 135, 137, 139, 142, 179 |
| PyMieSim/cluster.py                           |       32 |        3 |       14 |        3 |     86.96% |26, 30, 65 |
| PyMieSim/experiment/convergence.py            |       30 |        5 |       14 |        5 |     77.27% |72, 75, 81, 83, 86 |
| PyMieSim/experiment/distributions.py          |      127 |       11 |       66 |        9 |     89.64% |39, 46, 48, 52, 67, 74-75, 78, 82, 93, 139 |
| PyMieSim/experiment/positions.py              |       50 |        4 |       16 |        4 |     87.88% |12, 74, 100, 102 |
| PyMieSim/experiment/setup.py                  |      143 |        6 |       52 |        7 |     93.33% |94-\>99, 102, 195, 266, 273, 279, 385 |
| PyMieSim/experiment/utils.py                  |       32 |       32 |       14 |        0 |      0.00% |     1-134 |
| PyMieSim/fields.py                            |      124 |       33 |       58 |       18 |     66.48% |72, 74, 76, 79, 82, 91, 104, 115, 118-134, 155-\>151, 170, 179, 184, 190, 198, 214, 220, 241 |
| PyMieSim/illumination.py                      |      101 |       13 |       32 |       13 |     80.45% |60, 63, 66, 69, 71, 74, 118, 147, 149, 151, 192, 195, 198 |
| PyMieSim/materials.py                         |       30 |        0 |       14 |        1 |     97.73% |   45-\>48 |
| PyMieSim/measures.py                          |       86 |        1 |       18 |        0 |     99.04% |        41 |
| PyMieSim/optics.py                            |       45 |        3 |       16 |        3 |     90.16% |84, 90, 96 |
| PyMieSim/population.py                        |       73 |        8 |       28 |        6 |     86.14% |47, 51, 58-59, 111, 114, 118, 146 |
| PyMieSim/result\_plot.py                      |      137 |       11 |       72 |       13 |     87.56% |75, 80-\>82, 119, 124, 132-\>134, 136, 140, 152, 161-\>160, 191, 194, 234-\>247, 248-251 |
| PyMieSim/single/api.py                        |      415 |       52 |      228 |       47 |     83.98% |47, 59, 70, 78-82, 88-92, 94, 96, 99, 124, 127, 129, 135-\>137, 149, 242, 244, 247, 276, 280, 283, 290, 297, 309, 325, 329, 334, 346, 348, 375, 378, 422, 451, 461, 496, 506, 508, 511, 513, 520, 524, 527-\>533, 530, 534, 536, 542, 602, 605, 626, 682 |
| PyMieSim/single/multipoles.py                 |      123 |        7 |       34 |        7 |     91.08% |89, 92, 116, 139, 141, 160, 225 |
| PyMieSim/single/representations/\_plotting.py |       97 |       10 |       46 |        5 |     86.71% |73-80, 94, 98-101, 143, 145 |
| PyMieSim/single/representations/farfields.py  |      182 |       34 |       44 |       10 |     78.76% |79, 83, 231, 233-\>236, 277-288, 358, 394, 415-427, 455-467, 792, 798, 805-806, 826-832, 849-853 |
| PyMieSim/single/representations/mueller.py    |       90 |        5 |       26 |        3 |     93.10% |162, 168-170, 199 |
| PyMieSim/single/representations/nearfields.py |      249 |       58 |       84 |       19 |     70.87% |24-25, 46, 146, 186-\>193, 188-\>190, 190-\>193, 209, 268-273, 304, 336, 353, 360-365, 374, 376, 380, 390, 453-\>427, 457, 503, 582-651 |
| PyMieSim/single/representations/s1s2.py       |       32 |        3 |       10 |        3 |     85.71% |78, 81, 131 |
| PyMieSim/single/representations/spf.py        |       41 |        2 |        4 |        2 |     91.11% |  199, 203 |
| PyMieSim/single/representations/stokes.py     |       71 |        4 |       16 |        4 |     90.80% |83, 88, 92, 305 |
| PyMieSim/single/system\_plot.py               |      123 |        2 |       32 |        3 |     96.77% |43, 48, 171-\>173 |
| PyMieSim/spherical.py                         |      263 |       29 |      108 |       21 |     85.98% |49, 51, 54, 64, 74, 80, 86, 93-96, 100, 112, 133, 135, 171, 185, 201, 227, 250, 252, 255, 259-266, 348 |
| PyMieSim/sweep.py                             |      111 |        8 |       24 |        1 |     91.85% |29, 40-43, 46-47, 123 |
| **TOTAL**                                     | **3095** |  **359** | **1140** |  **219** | **84.89%** |           |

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