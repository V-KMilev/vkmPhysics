# vkmPhysics

Deterministic rigid-body physics on a fixed step: box, capsule, triangle-mesh and height-grid parts, sort-and-sweep pairs collided in parallel, a soft-constraint Gauss-Seidel solver for contacts and joints, islands that sleep, and a hold for bodies fast enough to cross a thin floor. It knows no engine - no entities, no scene, no thread pool - and keeps no body between steps: only what touching pairs and joints carry to the next (`docs/how-it-works.md`).

## Conventions

- Y is up; lengths are meters, time seconds, mass kilograms. A step holds what lies in its domain - a part two centimeters thick or more, in a world a kilometer each way from its origin, no point of it faster than a kilometer a second, a step of 1/60 s or less under a pull of two g's or less - which `unfit` and a step's asserts hold it to, and a step cuts a spin that moves a `Dynamic` body's surface to a turn of 1.1 rad a step ([how it works](docs/how-it-works.md#the-domain)).
- A step lands in the same place on any thread count and in every build of one source, GCC or Clang, Linux or Windows, from the same bodies and what its `Stepper` carries from the steps before: every order it depends on is keyed on `Body::id` and `Joint::id`, never on the order bodies or joints are handed in (a body's parts go in the order it gives them), and it does nothing but IEEE 754 arithmetic and square roots, with fused multiply-add and fast-math off, whatever the consumer's flags ([how it works](docs/how-it-works.md#determinism)).
- A `TriangleMesh` or a `HeightGrid` is built by its constructor, and its triangles never change: to change them, a caller builds another, which a body at rest on the old meets as new, even where the old one was. A part names it by pointer, so it stays where it is while a step or a cast reads it.

## A step

```cpp
Vkm::Physics::Stepper stepper;  // keeps only what pairs and joints carry from step to step
stepper.step(bodies, parts, joints, {gravity, subSteps, dt, replaying}, workers);
// bodies: std::vector<Body>, each with an id of its own and naming its span of parts; poses, velocities and sleep go in and out
// joints: std::vector<Joint>, naming their bodies by index in bodies; a measured length and a held angle go in and out
// workers: the caller's threads, a Workers that runs a Job for every index
```

`StepParams{}` has no `dt`: a caller sets it. With no threads of its own, a caller's `Workers` runs each index in turn:

```cpp
struct Serial : Vkm::Physics::Workers {
    void forEach(size_t count, const Vkm::Physics::Job& job) override {
        for (size_t i = 0; i < count; ++i) job.run(job.state, i);
    }
};
```

A hinge is two `Point` joints on the same two bodies, under ids of their own, at two points of its axis, with its hold, if any, on one of them, as two holds' torques add; a joint to the world names `NO_BODY` and places its fixed frame. A `Kinematic` body is moved by its caller: handed to each step where the step ends with it, its velocities its move from its last pose over `dt` (its spin is `rotationBetween` its last rotation and its next, over `dt`), which is what a body riding it feels, and from where the step sweeps what it reaches, so a fast one pushes a small body rather than passing it. `sweepPart` casts a ray or a sphere at one part. `coasted` carries a body part way through a step by its velocities, as the step carries one nothing touches but with no gravity, which only its contacts would answer: where a frame drawn between steps draws it.

Within a step a body is named by its index in `bodies` - a joint's, a manifold's and a touch's bodies are indices - and its `id` is what names it from one step to the next. What goes in and out is the caller's to keep from step to step, as a body's pose is; what the step found, its contacts and the pairs that touched, is read after it from `manifolds()` and `touching()`. `docs/how-it-works.md` says what a step does with them, and why.

A step requires of its `StepParams`, of each body under them and of each joint what `unfit` checks (`stepper.h`), and of the bodies and joints together what no one of them shows (every body an `id` no other has, every joint an `id` no other joint from the same `bodyA` to the same `bodyB` has). A build with asserts on (vkmLog's `VKM_LOG_ASSERTS`, or no `NDEBUG`) stops on each, naming what broke it; without them, a step handed any of it is undefined, so a caller asks `unfit` where it sets its parameters and where its bodies come in, and leaves out, and reports, what fails.

## Requirements

C++17, GCC 15.2 or Clang 21.1.8, CMake 3.28: the versions CI builds with, from `ci/toolchain.json`; through `g++` or `clang++` (clang-cl is refused), on Linux or on Windows.

## Use

Add it as a submodule and `add_subdirectory` it after the two targets it requires and does not vendor: `glm`, which crosses its API, and `vkm_log`, whose `VKM_ASSERT` it uses. The build stops with the reason when either is missing.

```
git submodule add https://github.com/V-KMilev/vkmPhysics.git modules/vkmPhysics
```

The library is `vkm_physics`, static and position-independent, for linking into a library of the consumer's own. Headers are included by the library's folder: `#include "vkm_physics/stepper.h"`; everything is in `Vkm::Physics`.

| Option                    | Default | What                                                                            |
|---------------------------|---------|---------------------------------------------------------------------------------|
| `VKM_PHYSICS_PROFILER`    | `OFF`   | A step's phases as Tracy zones; needs the consumer's `TracyClient` target       |
| `VKM_PHYSICS_BUILD_TESTS` | `OFF`   | Builds `vkm_physics_tests`: each test a CTest of its own, labeled `vkm_physics` |

## What it holds

| Where       | What                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               |
|-------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| (top level) | `Stepper` and its `StepParams`, `unfit` and its `Unfit`, `said`, `coasted`; `Body`, its `Motion`, `NO_BODY` and `layersCollide`; `Joint`, its `JointType`, `MAX_ANCHOR_SPREAD` and `MAX_JOINT_LOAD`; `Workers` and its `Job`; `Part` and its `Shape`, `partBounds`, `bodyBounds`; `MIN_SIZE`, `MAX_EXTENT`, `MIN_MASS`, `MAX_MASS`, `MAX_INERTIA_SPREAD`, `MAX_SPEED`, `MAX_TURN`, `MAX_CONTACT_LOAD`, `MAX_DT`, `MAX_ACCELERATION`; `sweepPart` with its `Pose`, `Cast` and `Hit`; the tolerances |
| `collision` | `Contact`, `ContactManifold` (`MAX_CONTACTS_PER_MANIFOLD`) and `Touch`, what a step reports; `TriangleMesh` and `HeightGrid`, what a part of triangles is made of                                                                                                                                                                                                                                                                                                                                  |
| `geometry`  | `AABB`, `transform`, `rayMeetsBox`; `rayTriangle`, `rotationBetween`, `turned`                                                                                                                                                                                                                                                                                                                                                                                                                     |

`vkm_physics/detail/` holds what a step works in, which only the library's sources and its suite include.

## Tests

`tests/` holds the library's own suite, built with `VKM_PHYSICS_BUILD_TESTS` on [vkmTest](https://github.com/V-KMilev/vkmTest), whose target `vkm_test` the consumer adds first: each test is `TEST("what works")` in `tests/<topic>.cpp`, a CTest named `vkm_physics: <what works>` and run in a process of its own, so `ctest -L vkm_physics` runs them in the consumer's tree, with `-C <config>` under a multi-config generator. Each builds what it tests: bodies, parts and joints stepped by a `Stepper` of its own, or what one routine is handed. They link the library and vkmTest alone. Beside them, CTests of the library as a consumer builds it: its includes, its CMake, and what its profiler calls.

## License

vkmPhysics is source-available under the [vkmEngine License](LICENSE), the engine's own, which holds for each vkm library used alone. [CONTRIBUTING.md](CONTRIBUTING.md) says how a change is shared.
