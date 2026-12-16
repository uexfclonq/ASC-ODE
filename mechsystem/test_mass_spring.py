import math
import sys
import matplotlib.pyplot as plt
sys.path.append('../build/mechsystem')

from mass_spring import *

def setup_double_pendulum():
    mss = MassSpringSystem3d()
    mss.gravity = (0,0,-9.81)

    mA = mss.add (Mass(1, (1,0,0)))
    mB = mss.add (Mass(2, (2,0,0)))
    f1 = mss.add (Fix( (0,0,0)) )
    mss.add (Spring(1, 10, (f1, mA)))
    mss.add (Spring(1, 20, (mA, mB)))

    return mss

def setup_double_pendulum_with_constraints():
    mss = MassSpringSystem3d()
    mss.gravity = (0,0,-9.81)

    mA = mss.add (Mass(1, (1,0,0)))
    mB = mss.add (Mass(2, (2,0,0)))
    f1 = mss.add (Fix( (0,0,0)) )
    mss.add (DistanceConstraint(1, (f1, mA)) )
    mss.add (DistanceConstraint(1, (mA, mB)) )

    return mss

def setup_chain():
    mss = MassSpringSystem3d()
    mss.gravity = (0,0,-9.81)

    mA = mss.add (Mass(1, (1,0,0)))
    mB = mss.add (Mass(2, (2,0,0)))
    mC = mss.add (Mass(3, (3,0,0)))
    f1 = mss.add (Fix( (0,0,0)) )
    mss.add (Spring(1, 10, (f1, mA)))
    mss.add (Spring(1, 20, (mA, mB)))
    mss.add (Spring(1, 30, (mB, mC)))

    return mss

def setup_pendulum():
    mss = MassSpringSystem3d()
    mss.gravity = (0,0,-9.81)

    mA = mss.add (Mass(1, (1,0,0)))
    f1 = mss.add (Fix( (0,0,0)) )
    mss.add (DistanceConstraint(1, (f1, mA)) )


    return mss

def setup_spinning_top():
    mss = MassSpringSystem3d()
    mss.gravity = (0,0,0)

    mA = mss.add (Mass(1, (1,0,0), (0,0,1)))
    mB = mss.add (Mass(1, (0,0,0), (0,0,0)))
    mC = mss.add (Mass(1, (-1,0,0), (0,0,-1)))
    mss.add (DistanceConstraint(1, (mA, mB)) )
    mss.add (DistanceConstraint(1, (mB, mC)) )


    return mss

def simulate(setup, time, steps):
    mss = setup()
    print ("state = ", mss.getState())
    trajectories = [[(mass.pos[0], mass.pos[2])] for mass in mss.masses]
    for step in range(steps):
        mss.simulate (time/steps, 1)
        for trajectory, mass in zip(trajectories, mss.masses):
            trajectory.append((mass.pos[0], mass.pos[2]))
    print ("state = ", mss.getState())

    fig, ax = plt.subplots()
    for mass_index, trajectory in enumerate(trajectories):
        x_positions, z_positions = zip(*trajectory)
        ax.plot(x_positions, z_positions, label=f"Mass {mass_index + 1}")
    ax.set_xlabel("x position")
    ax.set_ylabel("z position")
    ax.set_title("Mass trajectories in the xz plane")
    ax.set_aspect("equal", adjustable="datalim")
    ax.legend()
    ax.grid(True)
    plt.show()


simulate(setup_crane, 5, 500)