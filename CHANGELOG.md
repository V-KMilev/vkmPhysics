# Changelog

Notable changes to vkmPhysics, newest first. Each release is tagged `vX.Y.Z`.

## 1.1.0

- **A trigger senses every body that crosses it,** however fast. A small fast body could cross a thin one within a step without a touch.
- **A trigger made of triangles senses every body that touches it.** It missed many of the slow ones too, and told some of them several times. It also costs less: a walker right beside a model of 7,000 triangles takes half the time.
- **A push at a point.** `pushed` gives a body the velocities that a shot, a kick or a blast leaves it with. Off its center of mass, a push spins it too.
- **A pull of up to 30 m/s2,** for a game with a snappy jump. It was 20.
- **Triggers hear what you move yourself.** A `Kinematic` body is followed through the step, along the line and the turn that its velocities give. So a trigger of boxes or capsules that you swing names each body that it passes, and a trigger names each body that you move through it. One made of triangles that you move can still pass a slow body unseen (`docs/how-it-works.md`, "What a fast body crosses").
- **A fast body names what it flies through.** `touching()` names each `Dynamic` body that a small fast `Dynamic` one crosses within a step, with the point and the speed at which the two met. Nothing is pushed, and no body moves in another way, so your program may hear of more touches than before.
- **A thread that has cast a ray ends without harm** in a program built with GCC for Windows. It broke the memory of a program that uses the library without vkmEngine.
- A body whose turn a wall holds can fall asleep a little sooner.
- `docs/how-it-works.md` says how fast a body that is kept awake can creep on uneven ground: less than a millimeter in a second.

A box at rest may lie some bits elsewhere than in 1.0.0, so record hashes of your own again.

## 1.0.0

The first release: the physics of a game's solid bodies. They fall, hit each other, bounce, slide, rest and hang on joints. The game keeps its bodies and hands them to the library, which moves them on by one fixed step of time. The library knows no engine, has no scene and no entities, and starts no threads. `vkm_physics` is a static library that uses your project's `glm` and `vkm_log`. The [README](README.md) has a first program, and [how it works](docs/how-it-works.md) follows a step from start to end.

- **The step.** `Stepper::step` takes your bodies, parts and joints and moves the bodies in place. Between steps it keeps only the contacts, the pushes that held each pair and joint, and what it takes to see that the ground, a joint or the gravity changed. `manifolds()` and `touching()` say what touched.
- **The same result everywhere.** A step gives the same result to the last bit on any number of threads, in whatever order you hand in the bodies and joints, with GCC or Clang, on Linux or Windows. A server and its players can so step the same world. `StepParams::replaying` takes a step again after a correction, without reporting touches or putting a body to sleep.
- **Threads.** A step finds contacts and solves its islands on the caller's `Workers`. Each island works in copies of its own and writes back only its own bodies, contacts and joints, so islands that share a floor or a kinematic body never meet.
- **Bodies and parts.** A body is `Dynamic`, `Kinematic` or `Static`, and is made of boxes and capsules. The library works out how its mass is spread. Layers decide which bodies collide, and a trigger only senses the bodies that overlap it, but no static one.
- **Ground.** A `TriangleMesh` never changes. A `HeightGrid` can: `write` changes rectangles of its heights for far less than a new grid costs, and bodies that rest elsewhere on it are left alone, as `serialUnder` tells the changed ground to the square. A body slides and rests on ground made of triangles as it does on a box. A point of it over the edge between two faces touches the ground once. A part that touches a triangle only past its edge is pushed from where the two overlap, and not from a seam that the triangle beyond covers. A part that lies across a sharp ridge rests on it. A wall or a floor of triangles holds a body from both sides, however thin it is.
- **Contacts.** A stack stands up to a height that grows with the size of its crates, 16 crates of 20 cm or 36 of 1 m set down touching and left to sleep, and a crate that lies over an edge stays where it is. A pair keeps a contact across a gap that its bodies' own pull closes within the step, so a stack set down with gaps settles without falling past where it comes to rest. `manifolds()`, `touching()` and `Body::held` count only the contacts that touched, and `touching()` names a pair by the one that struck hardest. A body carries up to 30 times its own weight (`MAX_CONTACT_LOAD`), and rests still under a load that stands off its middle. Only what comes in faster than 1 m/s bounces (`RESTITUTION_THRESHOLD`), and a body that sits too deep in another is lifted out at no more than 3 m/s (`MAX_RECOVERY_SPEED`), at the same rate with any length of step. A body at rest under its own weight sinks into what holds it by at most `MAX_SINK`, or up to 7 times a ball's sink where it stands on one corner.
- **Surfaces that run.** `Body::surfaceVelocity` makes a body's surface run along itself, as a conveyor belt's does, and friction carries what touches it. A character that sets it to minus its walk pushes nothing back with its feet. A contact between two surfaces that run unlike keeps its bodies awake.
- **A pull of its own.** `Body::acceleration` speeds a body up besides gravity. A character that takes away gravity's part along its ground stands on a slope that friction alone would let it slide down.
- **Bounces.** A bounce takes two phases: passes over the island find what stops the approach, and then restitution's share of that is given back. The pushes are first cut to where the energy is least, so a bounce makes no energy, however few passes it gets. `StepParams::bouncePasses` sets the most passes, 45 by default.
- **Sleep.** A body that has been at rest for half a second falls asleep, together with what it touches or is jointed to, and then costs almost nothing. At rest means that no point of it moves faster than 5 cm/s, so a rod that rolls slowly about its length rests too. It wakes when something that moves touches it, when what it lies on or hangs from is taken away, moved or changed, when a surface against it starts to run, when the gravity changes, or when you give it a velocity. A spin does not wake a body with `freezeRotation`, because the step drops that spin.
- **Fast bodies.** A body that moves far in one step does not pass through a thin floor or wall, whether that stands still or the game moves it. One held back pays for the height it is put back up by out of its speed. A body that rests on one end is held by the other as it swings down, on a box as on triangles. A step turns a body whose spin moves its surface by at most an eighth of a turn (`MAX_TURN`), and cuts a faster spin to that.
- **Joints.** A joint holds two bodies together at a point or at a set distance, or holds one body to the world. Two point joints on one axis make a hinge, and `holdTorque` makes a joint hold its angle as a muscle does, as stiffly as `holdHertz` says. A joint's mass is worked out in double precision, so an anchor far off its body makes no energy. A joint carries up to three times a body's own weight (`MAX_JOINT_LOAD`).
- **Between steps.** `coasted` says where a body is some steps, or a share of one, after the last step, so that a game which draws more often than it steps shows smooth motion. A body's pull acts there only where the step found nothing that holds it (`Body::held`), so a body at rest is never drawn sinking into its floor.
- **Casts.** `sweepPart` casts a ray or a moving sphere at one part of a body.
- **Rounding.** Two lengths nearer than `CONTACT_TOLERANCE`, a float's epsilon at the edge of the world, count as the same, and two points nearer than `COINCIDENT_SHARE` of the radius around them, the square root of a float's epsilon, count as one.
- **Profiling.** The CMake option `VKM_PHYSICS_PROFILER` shows the phases of a step as Tracy zones.

What your code must do:

- **Set `StepParams::dt`.** It has no default. A step is at most 1/60 s (`MAX_DT`), and is cut into at least four sub-steps (`MIN_SUB_STEPS`).
- **Ask `unfit` before you hand something in.** A step works inside limits on size, speed, mass and gravity, and asserts them. `unfit` says which limit a body, a joint or the step's settings break, and `said` puts the reason into words. Ask it again after a step of each body that moved and of its joints, because a step can carry them out of the world.
- **Give every body an `id` of its own,** and keep it from step to step. Do the same for two joints between the same two bodies.
- **Hand the step a `Workers`.** As it is, it runs everything on the calling thread. Override its `forEach` to use your threads.
- **Build with GCC 15.2 or Clang 21.1.8,** C++17 and CMake 3.28, on Linux or Windows.
