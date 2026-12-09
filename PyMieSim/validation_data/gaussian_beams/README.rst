Gaussian beam references
========================

``lock_laven.csv`` contains numerical GLMT intensities digitized from the
`authors' Part 1 manuscript <https://www.philiplaven.com/Publications/JQSRT_221%282018%29260-272b.pdf>`_,
Figures 2 and 4 (JQSRT 221, 260–272, 2018). For the embedded 1270 × 625
pixel panels, the plot spans columns 83–1248 and rows 27–554 (top to bottom).
Those rows span 6 to 0 in log10 intensity in Fig. 2 and 3 to −9 in Fig. 4.
For each interior multiple of 3 degrees, take the median log intensity of
trace pixels in the nearest column and its two neighbors, excluding the legend.
Keep windows spanning at most 0.12 decades. VH is analytically zero in Fig. 2.

``eismann_banzer_s2a.csv`` contains a digitized experimental reconstruction,
from `Supplemental Fig. S2(a) <https://doi.org/10.1021/acsphotonics.4c01831.s002>`_
and the `figure source archive <https://doi.org/10.1021/acsphotonics.4c01831.s001>`_.
Use page 8 of Illu_02_Focal_Fields_2D.pdf, measurement row, x and z electric
energy density maps. Sample row 55 (zero based) of each 111 × 111 map, convert
pixel colors with each panel's calibrated color bar, and divide both cuts by
the x component at column 55. Positions are spaced by 30 nm. Values are
rounded figure estimates, without experimental error bars. The fixed effective
waist used in the example and tests comes from unweighted least squares on
the x profile over ±600 nm; no longitudinal data enter the fit.
