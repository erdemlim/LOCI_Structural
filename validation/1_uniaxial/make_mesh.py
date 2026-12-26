"""Bar 1 x 0.2: three regular levels (L*) and three with randomly moved interior nodes (D*)."""
import os, sys
sys.path.insert(0, os.path.join(os.environ["CASE"], "..", "common"))
from bar_mesh import bar
for i in (1, 2, 3):
    n = 2**(i - 1)
    bar("L%d" % i, 1.0, 0.2, 10*n, 2*n, 0.05)
    bar("D%d" % i, 1.0, 0.2, 20*n, 4*n, 0.05, distort=0.25)
