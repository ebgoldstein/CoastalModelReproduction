"""Run configurations shared by all experiments."""

# Section-4 conditions of Coco et al. (2000): 10 degree beach, 2.5 m/s, swash excursion 1.8 m.
# FIG9: the long-term run (29.2 m periodic domain, swash/surf boundary at about 2.2 m).
FIG9 = dict(nx=62, ny=292, x_swash=2.2, slope_deg=10.0)
# FIG5: the profile run (boundary at 3 m).
FIG5 = dict(nx=70, ny=450, x_swash=3.0, slope_deg=10.0)
# FIG1: the showcase run (8 degrees, 45 m, boundary at about 3.3 m).
FIG1 = dict(nx=80, ny=450, x_swash=3.3, slope_deg=8.0)

G = 9.81
