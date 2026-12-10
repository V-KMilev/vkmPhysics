# Changelog

Notable changes to vkmPhysics, newest first. Each release is tagged `vX.Y.Z`.

## 1.0.0

The first release: deterministic rigid-body physics on a fixed step, for a game. It knows no engine, no entities, no scene and no thread pool, and keeps no body between steps, only what touching pairs and joints carry to the next. `vkm_physics` is a static library on the consumer's `glm` and `vkm_log`.

- **`Stepper`**: one fixed step of the caller's bodies, parts and joints, in sub-steps, landing on the same bits on any thread count and in every build of one source, GCC or Clang, Linux or Windows; a replay reports no touch and puts nothing to sleep.
- **Bodies and parts**: `Dynamic`, `Kinematic` and `Static` bodies of box, capsule, triangle-mesh and height-grid parts, their mass found from their parts; triggers, and layers each body collides with.
- **Contacts**: sort-and-sweep pairs collided on the caller's threads (`Workers`), each pair at most four points with a normal and a depth. A body bears up to `MAX_CONTACT_LOAD`, thirty times its own weight, on what holds it.
- **The solver**: Catto's soft step, friction a cone, a bounce by Poisson's law over the island it strikes, and islands that sleep whole.
- **Fast bodies**: a body fast enough to cross a thin floor in one step is held where its core first meets it.
- **Joints**: point and distance joints, to another body or to the world, with a soft hold on their angle; two point joints on one axis make a hinge. A link holds up to `MAX_JOINT_LOAD`, three times its own weight.
- **`sweepPart`**: a ray or a sphere cast at one part.
- **`coasted`**: a body carried part way through a step by its velocities, as the step carries one nothing touches, turning about its mass's center, with no gravity, which only its contacts would answer: where a frame drawn between steps draws it.
- **The domain** (`docs/how-it-works.md`): the limits a step holds, which `unfit` names and a step asserts; a spin that moves a `Dynamic` body's surface is cut to `MAX_TURN` a step.
