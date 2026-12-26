"""Cantilever 1 x 0.2 (L/H = 5), square cells, 4 to 64 cells through the depth."""
import os, sys
sys.path.insert(0, os.path.join(os.environ["CASE"], "..", "common"))
from bar_mesh import bar
for i in range(1, 6):
    n = 2**(i - 1)
    bar("L%d" % i, 1.0, 0.2, 20*n, 4*n, 0.05)
