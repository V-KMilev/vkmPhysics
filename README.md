# vkmPhysics

vkmPhysics moves the solid bodies of a game: they fall, hit each other, bounce, slide, rest, and hang on joints. The game hands the library its bodies, and the library moves them on by one short, fixed step of time. The same source gives the same result on every machine and on any number of threads, to the last bit, so a server and its players can step the same world.

It has five parts, which are headers under `vkm_physics/`:

| Part                                       | What it gives a program                                                                           |
|--------------------------------------------|---------------------------------------------------------------------------------------------------|
| [`stepper.h`](#the-step)                   | The step itself, the check of what it is handed, and where a body is between steps                |
| [`body.h` and `part.h`](#bodies-and-parts) | What moves, its mass, and the boxes and capsules it is made of                                    |
| [`collision/`](#the-ground)                | Ground made of triangles or of a grid of heights, and the [contacts](#contacts) that a step found |
| [`joint.h`](#joints)                       | Two bodies held together at a point or at a distance                                              |
| [`sweep.h`](#casts)                        | A ray or a moving sphere, cast at one part                                                        |

The library has no threads of its own. The bodies belong to the game, which hands them in at every step and gets them back moved:

```
the game's bodies, parts, joints --> Stepper::step --> the same bodies, moved --> the game draws them
                                        |     ^
                                        |     +--- what it kept from the last step: the pushes that held each pair and joint
                                        +--------> manifolds() and touching(): where bodies touched
```

## A first program

A ball falls onto a floor and comes to rest on it:

```cpp
#include "vkm_physics/stepper.h"

using namespace Vkm::Physics;

int main() {
    std::vector<Part> parts(2);
    parts[0].halfExtents = {10.0f, 0.5f, 10.0f};  // a box, 20 m wide and 1 m thick
    parts[1].shape       = Shape::Capsule;        // a capsule with no length is a ball
    parts[1].radius      = 0.5f;
    parts[1].halfHeight  = 0.0f;

    std::vector<Body> bodies(2);
    bodies[0].id        = 0;  // every body needs an id of its own
    bodies[0].motion    = Motion::Static;
    bodies[0].position  = {0.0f, -0.5f, 0.0f};  // its top is at height 0
    bodies[0].firstPart = 0;
    bodies[0].partCount = 1;
    bodies[1].id        = 1;
    bodies[1].position  = {0.0f, 5.0f, 0.0f};
    bodies[1].firstPart = 1;
    bodies[1].partCount = 1;

    std::vector<Joint> joints;
    StepParams params;
    params.dt = 1.0f / 60.0f;  // seconds; it has no default

    for (const Body& body : bodies) {
        if (unfit(body, parts, params) != Unfit::None) return 1;
    }

    Stepper stepper;
    Workers workers;  // as it is, it runs everything on this thread
    // After each step a game also asks unfit of the bodies that moved, and takes out one that fell off the world.
    for (int i = 0; i < 300; ++i) stepper.step(bodies, parts, joints, params, workers);
    // The ball now sleeps on the floor, and bodies[1].position.y is about its radius, 0.5
}
```

## The parts

The headers document every field and call, and [how it works](docs/how-it-works.md) explains what a step does with them.

### The step

`Stepper::step` finds where bodies touch, works out the pushes that keep them apart and the joints together, and moves every body by `dt` seconds. Inside, it cuts that time into shorter **sub-steps**, at least `MIN_SUB_STEPS`.

- **A step changes the bodies in place.** A body's pose, its velocities and its sleep go in and come out. The game keeps them from step to step and may change them in between.
- **The `Stepper` keeps only what the next step starts from:** the pushes that held each pair and each joint, and what stood still beside each body and how gravity pulled, to see when that changes. Call `forget` when the world is replaced by another.
- **What the step found is read after it,** from `manifolds()` and `touching()` ([contacts](#contacts)).
- **A body has two names.** Within a step it is its index in `bodies`, which joints, contacts and touches use. From one step to the next it is its `id`.

More: [a step](docs/how-it-works.md#a-step), [the solver](docs/how-it-works.md#the-solver).

### Bodies and parts

A `Body` is one solid thing: a pose, velocities, a mass and a surface. Its shape is made of `Part`s, boxes and capsules placed in the body's own frame. All parts are in one array, and each body names its run of them.

`Motion` says what moves a body:

- **`Dynamic`**: forces, contacts and joints move it, by its mass.
- **`Static`**: nothing moves it. Floors and walls are static.
- **`Kinematic`**: the game moves it, as a lift or a door, and nothing pushes it back. Hand each step the pose where the body ends that step, and velocities equal to its move over `dt`. For the spin, divide `rotationBetween` its last and its next rotation by `dt`. The step then pushes what stands in the way, however fast the body moves.

Two numbers describe a surface. **Restitution** is how much a body bounces, from 0 for not at all to 1 for a full bounce. **Friction** is how strongly it resists sliding. `surfaceVelocity` makes a surface run along itself, as a belt's does, and `acceleration` pulls one body besides gravity, as a thruster or a magnet does.

**A push:** `pushed` gives a body the velocities that an impulse at a point of the world leaves it with, as a shot, a kick or a blast does. Off the body's center of mass it spins the body too.

A **trigger** is a body that only senses: what overlaps it as a step begins, and what crosses it within the step, however fast either of the two moves. One made of triangles is hollow: it senses what touches its surface, not what is wholly inside. A body's layers decide which others it collides with (`layersCollide`).

**Sleep:** a body that has been at rest for half a second falls asleep, once everything it touches or is jointed to rests as well. It wakes when something that moves touches it, when what it lies on or hangs from is taken away, moved or changed, when a surface against it starts to run, when gravity changes, or when the game gives it a velocity.

**Fast bodies:** a step follows a fast body along its whole move, so a small one does not pass through a thin floor or wall that stands still or that the game moves. A `Dynamic` body cannot stop it once it moves further in a step than the two are thick, but `touching()` names each one that it flies through, and each trigger. For a bullet, [cast](#casts) along its way instead: that costs less, and it can stop at the hit.

More: [sleeping](docs/how-it-works.md#sleeping), [fast bodies](docs/how-it-works.md#fast-bodies).

### The ground

Level geometry is a part of a static or kinematic body. No `Dynamic` body is made of triangles.

- **`TriangleMesh`** is a set of triangles that never changes. To change the ground, build another mesh. Triangles that meet must hold the corners they share to the bit, as copied positions do: an edge whose corners differ acts as a free edge.
- **`HeightGrid`** is a square grid of heights. `write` changes rectangles of it, as a brush or a dig does.

A part points to its mesh or grid. Keep the object at its address, and unchanged, while a step or a cast reads it. Contacts push a body out of a triangle's front only. Make a floor one mesh or one grid where you can: where two boxes lie side by side, a ball or a capsule rolls over the seam, but a fast crate can bump on it.

More: [ground made of triangles](docs/how-it-works.md#ground-made-of-triangles).

### Contacts

After a step, `manifolds()` says where bodies touched. A **manifold** is where one part of a body touches one part of another. It has at most four points, and each point has:

- its place in the world and its depth, which is how far the two bodies overlapped there as the step began, and below zero how far apart they lay before the step closed the gap,
- its **normal**, the direction straight out of the surface, from body A to body B,
- its **impulse**, which is how hard the step pushed there: a force times the time it acts.

`touching()` is the short form for events such as sounds and damage. It names each pair once, with the point where the two struck hardest and the speed at which they came together there. What a trigger senses and what a fast body flies through have no manifold, so they are found only here: with the first point the step finds, or the one where the two met on the way.

More: [the narrowphase](docs/how-it-works.md#the-narrowphase).

### Joints

A `Joint` holds an anchor on one body to an anchor on another, or to a fixed frame in the world when `bodyB` is `NO_BODY`.

- **`Point`** keeps the two anchors at one place, as a ball and socket does.
- **`Distance`** keeps them a set length apart, as a rod does.
- **A hinge** is two `Point` joints between the same two bodies, at two points of the hinge's axis and each with an id of its own.
- **`holdTorque`** makes a joint hold the angle between its bodies with at most that torque, as a muscle holds a limb. `holdHertz` says how stiffly. On a hinge, set it on one of the two joints, because the torques of both add up.

More: [joints](docs/how-it-works.md#joints).

### Between steps

A game often draws more frames than it takes steps. `coasted` gives the pose a body has some steps, or a share of one, after the last step, as if nothing touched it on the way. A frame that draws it there shows smooth motion.

More: [between steps](docs/how-it-works.md#between-steps).

### Networked games

Two settings are for a world that several programs share. A `Dynamic` body with `simulated` set to false is moved by another program, and this one treats it as a wall. `StepParams::replaying` marks a step that is taken again from an earlier state, after a server corrected it. Such a step reports no touching pair and puts nothing to sleep.

More: [a replay](docs/how-it-works.md#a-replay), [determinism](docs/how-it-works.md#determinism).

### Casts

`sweepPart` casts a ray or a sphere at one part of a body and gives the distance and the normal where it first meets it. The game chooses which bodies to ask, for example with `rayMeetsBox` on their bounds.

## Rules that hold everywhere

- **Y is up.** Lengths are in meters, time in seconds, mass in kilograms, angles in radians.
- **A step works inside limits, which the docs call [the domain](docs/how-it-works.md#the-domain).** A part is at least 2 cm thick. The world reaches 1 km from its origin along each axis. No point of a body moves faster than 1 km/s. A step is at most 1/60 s, and a body's pull, which is gravity and its own acceleration together, at most 30 m/s^2. A faster spin than an eighth of a turn a step is slowed to that, where it moves the body's surface.
- **Inside the domain, a few rare scenes break a promise.** A link that its joints turn faster than the spin limit can gain energy, and a body near the limits of speed, mass or size can pass into a surface, lie too deep or gain energy. [What the domain does not cover](docs/how-it-works.md#what-the-domain-does-not-cover) lists each.
- **`unfit` says whether a step can take something, and why not.** Ask it where the parameters are set and where bodies and joints come in, and again after a step of each body that moved and of its joints, because a step can carry them past `MAX_EXTENT` or `MAX_SPEED`. Leave out what fails. Two rules are about all of them together, and `unfit` cannot see those: no two bodies may have the same `id`, nor two joints from the same `bodyA` to the same `bodyB`.
- **A call that breaks these rules is the caller's error.** It is asserted, with the reason. Where asserts are off, what the step does is undefined.
- **The same bodies give the same result, to the bit:** on any number of threads, with GCC or Clang, on Linux or Windows, in whatever order the bodies and joints are handed in. Two programs agree when they are built from the same source and take the same steps from the same start. [How it works](docs/how-it-works.md#determinism) says what this rests on.

## Adding it to a project

Add the repository as a submodule:

```
git submodule add https://github.com/V-KMilev/vkmPhysics.git modules/vkmPhysics
```

Then `add_subdirectory` it, after the two targets it needs and does not bring: `glm`, whose types are in its API, and `vkm_log` of [vkmLog](https://github.com/V-KMilev/vkmLog), which it asserts and logs through. The build stops and says so when one of them is missing. Link `vkm_physics`, a static library that can also be linked into a shared library of your own. Include headers by the library's folder, and find everything in `Vkm::Physics`:

```cpp
#include "vkm_physics/stepper.h"
```

**Requirements:** C++17 and CMake 3.28, with GCC 15.2 or Clang 21.1.8, the versions that CI builds with (`ci/toolchain.json`), on Linux or Windows. The compiler must run as `g++` or `clang++`; clang-cl is refused.

| Option                    | Default | What                                                                                       |
|---------------------------|---------|--------------------------------------------------------------------------------------------|
| `VKM_PHYSICS_PROFILER`    | `OFF`   | Shows the phases of a step as Tracy zones. Needs your project's target `TracyClient` first |
| `VKM_PHYSICS_BUILD_TESTS` | `OFF`   | Builds `vkm_physics_tests`: each test a CTest of its own, labeled `vkm_physics`            |

Asserts follow vkmLog's switch, `VKM_LOG_ASSERTS`, or the build type when that is not set.

## Headers

Each header is under `vkm_physics/`. The library's own headers are under `vkm_physics/detail/`, and no program includes them.

| Header                      | What                                                                                                                                                                                                                                 |
|-----------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `stepper.h`                 | `Stepper`, `StepParams`, `unfit` with its `Unfit` and `said`, `coasted`, `pushed`, and the limits `MAX_DT`, `MIN_SUB_STEPS` and `MAX_ACCELERATION`                                                                                   |
| `body.h`                    | `Body`, `Motion`, `NO_BODY`, `layersCollide`, and the limits on mass, speed, turn and load: `MIN_MASS`, `MAX_MASS`, `MAX_INERTIA_SPREAD`, `MAX_SPEED`, `MAX_TURN`, `MAX_CONTACT_LOAD`, `RESTITUTION_THRESHOLD`, `MAX_RECOVERY_SPEED` |
| `part.h`                    | `Part`, `Shape`, `partBounds`, `bodyBounds`, the limits `MIN_SIZE` and `MAX_EXTENT`, and `CORE_SIZE`                                                                                                                                 |
| `joint.h`                   | `Joint`, `JointType`, and the limits `MAX_ANCHOR_SPREAD` and `MAX_JOINT_LOAD`                                                                                                                                                        |
| `workers.h`                 | `Workers` and `Job`, through which a step uses your threads                                                                                                                                                                          |
| `sweep.h`                   | `sweepPart`, `Pose`, `Cast` and `Hit`                                                                                                                                                                                                |
| `tolerance.h`               | `COINCIDENT_SHARE`, `UNIT_SLACK` and `CONTACT_TOLERANCE`: how near two numbers must be to count as the same; `MAX_SINK`: how deep a resting body sinks                                                                               |
| `collision/contact.h`       | `Contact`, `ContactManifold`, `MAX_CONTACTS_PER_MANIFOLD` and `Touch`                                                                                                                                                                |
| `collision/triangle_mesh.h` | `TriangleMesh`                                                                                                                                                                                                                       |
| `collision/height_grid.h`   | `HeightGrid`                                                                                                                                                                                                                         |
| `geometry/bounds.h`         | `AABB`, `transform` and `rayMeetsBox`                                                                                                                                                                                                |
| `geometry/rotation.h`       | `rotationBetween` and `turned`                                                                                                                                                                                                       |
| `geometry/triangle.h`       | `rayTriangle`                                                                                                                                                                                                                        |

## Tests

`VKM_PHYSICS_BUILD_TESTS` builds the library's suite, in `tests/`. It uses [vkmTest](https://github.com/V-KMilev/vkmTest), so add its target `vkm_test` before the library. Each test is a `TEST("what works")` in `tests/<topic>.cpp`. It becomes a CTest named `vkm_physics: <what works>` and runs in a process of its own. In a project that calls `enable_testing()`, run them with `ctest -L vkm_physics`, and add `-C <config>` under a multi-config generator.

Most tests build a small scene, step it with a `Stepper` of their own and check where the bodies end. `tests/domain.cpp` draws whole scenes at random, at and near every limit, and checks each of their steps ([the domain](docs/how-it-works.md#how-the-domain-is-tested)). Beside them, CTests check the library as a consumer builds it: its includes, its CMake, and that it calls Tracy only when its profiler is on.

## License

vkmPhysics is source-available under the [vkmEngine License](LICENSE), the engine's own, which holds for each vkm library used alone. [CONTRIBUTING.md](CONTRIBUTING.md) says how a change is shared.
