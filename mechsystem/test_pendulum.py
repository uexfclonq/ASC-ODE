import sys
import math
sys.path.append('../build/mechsystem')

from mass_spring import *


mss = MassSpringSystem3d()
mss.gravity = (0,0,-9.81)

mA = mss.add (Mass(1, (1,0,1)))
f1 = mss.add (Fix( (0,0,0)) )
mss.add (DistanceConstraint(math.sqrt(2), (f1, mA)) )


print ("state = ", mss.getState())

mss.simulate (0.5, 20)

print ("state = ", mss.getState())


# mss.simulate (0.1, 10)

# print ("state = ", mss.getState())

# for m in mss.masses:
#     print (m.mass, m.pos)

# mss.masses[0].mass = 5

# for m in mss.masses:
#     print (m.mass, m.pos)
