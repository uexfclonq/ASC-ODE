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

    mA = mss.add (Mass(1, (1,0,0), (0,1,0)))
    mB = mss.add (Mass(1, (-0.5,math.sqrt(3)/2,0), (-math.sqrt(3)/2,-0.5,0)))
    mC = mss.add (Mass(1, (-0.5,-math.sqrt(3)/2,0), (math.sqrt(3)/2,-0.5,0)))
    mss.add (DistanceConstraint(math.sqrt(3), (mA, mB)) )
    mss.add (DistanceConstraint(math.sqrt(3), (mB, mC)) )
    mss.add (DistanceConstraint(math.sqrt(3), (mC, mA)) )

    return mss

def setup_crane():
    mss = MassSpringSystem3d()
    mss.gravity = (0,0,-9.81)

    upper_root = mss.add(Fix((0,0,2)))
    lower_root = mss.add(Fix((0,0,0)))
    upper_nodes = [mss.add(Mass(1, (i,0,2))) for i in range(1,4)]
    lower_nodes = [mss.add(Mass(1, (i,0,2 - 2*i/3))) for i in range(1,4)]

    def add_beam(connector_a, connector_b):
        point_a = mss[connector_a].pos
        point_b = mss[connector_b].pos
        length = math.sqrt(sum((point_a[i] - point_b[i])**2 for i in range(3)))
        mss.add(Spring(length, 10_000, (connector_a, connector_b)))

    add_beam(upper_root, upper_nodes[0])
    add_beam(lower_root, lower_nodes[0])
    for i in range(2):
        add_beam(upper_nodes[i], upper_nodes[i + 1])
        add_beam(lower_nodes[i], lower_nodes[i + 1])
    for i in range(3):
        upper_left = upper_root if i == 0 else upper_nodes[i - 1]
        lower_left = lower_root if i == 0 else lower_nodes[i - 1]
        add_beam(upper_left, lower_nodes[i])
        add_beam(lower_left, upper_nodes[i])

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


if __name__ == "__main__":
    simulate(setup_crane, 5, 500)
