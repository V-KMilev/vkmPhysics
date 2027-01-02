# How vkmPhysics works

This page explains what a step does with the bodies it is handed, and why it does it that way. The [README](../README.md) says what the library is and how to use it, and the headers document every field and call. Read this page to learn what happens inside, or before you change the library.

It follows a step from start to end: [a step](#a-step), [the narrowphase](#the-narrowphase), [the solver](#the-solver), [fast bodies](#fast-bodies) and [sleeping](#sleeping). Then come [what happens between steps](#between-steps), [a replay](#a-replay) and [determinism](#determinism). The last part is about numbers: [the domain](#the-domain), [why at least four sub-steps](#why-at-least-four-sub-steps) and [where the constants come from](#where-the-constants-come-from).

## The words this page uses

- **A contact** is a point where two bodies touch, or may touch within the step ([gaps](#gaps)). Its **normal** is the direction straight out of the surface there, from body A to body B. Its **depth** is how far the two overlap, and below zero how far apart they lie.
- **A manifold** is a set of contacts between one part and another, at most four. A crate on a floor has one manifold, with a contact at each corner of its lower face.
- **An impulse** is a push times the time it lasts. It changes a body's velocity at once, by the impulse over the mass. The solver works with impulses only.
- **A lever arm** is the way from a body's center of mass to the point where something pushes it. The longer it is, the more the push turns the body.
- **Inertia** is for turning what mass is for moving. A thin rod has little of it about its length and much across it.
- **Restitution** is how much of its speed a body keeps in a bounce, from 0 for nothing to 1 for all of it.
- **Friction** is how hard two surfaces resist sliding on each other. Its push is at most the friction coefficient times the push along the normal. In every direction along the surface that limit is the same, which makes a cone around the normal, the **friction cone**.
- **A body's pull** is gravity times the body's `gravityScale`, plus its own `acceleration`.
- **A body's sink** is how deep it lies in its floor when it is at rest. A contact acts as a stiff spring, so a body at rest always sinks a little ([how deep](#how-deep-a-body-sinks)).
- **An island** is a group of `Dynamic` bodies that contacts and joints connect to each other.

## A step

`Stepper::step` takes the caller's bodies, their parts and the joints, and moves them on by one fixed step of `dt` seconds. The bodies stay the caller's. A step reads their poses, their velocities and their sleep, and writes the new ones back.

Between steps the `Stepper` keeps only what belongs to no single body. For each pair of bodies it keeps where they touched and the impulses that held them (`StepContacts`). For each joint it keeps the impulses that held it (`JointCache`). Beside them it keeps a hash of the still ground of each pair and of the settings of each joint, to see what changed ([sleeping](#sleeping)). It finds all of it again by the ids of the bodies and joints. Of the step itself it keeps the gravity, to see when that changes. `forget` drops it all, for when the world is replaced by another.

A step does this, in order:

1. **It prepares each body.** It works out how the body's mass is spread over its parts (`MassModel`), places the parts in the world, and finds the velocity of the center of mass. A body that its caller moves is handed in where the step ends, so the step first takes it back by its velocities to where the step begins. Its contacts are then found there, and the solver sees it come nearer. A sleeping body that was handed a velocity wakes.
2. **It looks up the bodies of each joint.** A joint to `NO_BODY` holds to a fixed frame in the world.
3. **It finds the pairs that may touch** (the broadphase). It sorts the bodies' bounding boxes along one axis and sweeps over them from one end to the other, so a body is compared only with those near it. The axis is the one along which the moving bodies and the triggers are spread widest.
4. **It collides those pairs** (the narrowphase), on the caller's `Workers`: it finds the manifolds of each pair.
5. **It wakes every sleeping island that something disturbs** ([sleeping](#sleeping)).
6. **It solves** each island's contacts and joints together in sub-steps, and moves the poses in each of them. The islands run on the caller's `Workers` ([islands on threads](#islands-on-threads)).
7. **It holds fast bodies** at the surfaces they would have passed through.
8. **It marks the contacts that touched** ([what touches](#what-touches)), and names what a fast body crossed ([what a fast body crosses](#what-a-fast-body-crosses)).
9. **It writes the result back** and puts islands that have rested long enough to sleep.

A step writes an in-and-out field of a body only when it has a new value for it, and it always writes the out fields:

- **`moved`** says that the pose and the velocities are new. A body that the step did not move keeps its pose to the bit: one that is asleep, static, kinematic or simulated by another program. A caller that copies back only the poses of moved bodies therefore never rounds the pose of a resting one.
- **`held`** says that a contact of the body touched in the step, or that a joint names it. `coasted` reads it ([between steps](#between-steps)).

## The narrowphase

The pairs are cut into chunks of `NARROWPHASE_CHUNK_PAIRS`, which run on the caller's `Workers`. Each chunk writes only to its own pairs and to a `NarrowphaseChunk` of its own, and the chunks are then joined in the order of the pairs. The result is the same to the bit on any number of threads.

### Pairs at rest

A pair that nothing moved is not collided again. It takes the contacts of the last step, and the impulses that held them, as they were. That covers bodies that are asleep, static, or kinematic and still. A world that is asleep gives the `Workers` nothing to do.

The step tells such a pair by a hash of where its parts stand in the world, so it takes old contacts only where colliding would find the same ones. Ground made of triangles counts by a number: each mesh gets one that no other mesh or grid has had, and the ground under a pair on a `HeightGrid` gets a new one when a height under it changes (`HeightGrid::serialUnder`). A mesh that was built again is therefore collided again. After a `write`, only the pairs over the squares it changed, and some beside them, are collided again.

What held a body when it fell asleep is also what it wakes with, however long it slept.

### Two shapes

Each routine finds the contacts of two shapes and returns them in the same form: normals from A to B, depths of zero or more, or down to a margin below zero ([gaps](#gaps)), and at most `MAX_CONTACTS_PER_MANIFOLD` points. The solver therefore works on every manifold alike, whatever shapes gave it. Each point lies halfway between the two surfaces, and the solver takes each body's lever arm to its own surface, half the depth to either side. Without that, friction would spin a thin body faster than its surface rolls.

- **Two boxes** (`contactBoxes`) are tested along the axes of their faces and along those between their edges (the separating axis test). A face is preferred to an edge unless the edge wins by more than a box that lies flat sinks into a face, at most `DEEPEST_SINK`, or the face keeps no point. A resting box therefore keeps its four points. Two boxes that reach into each other by no more than `DEEPEST_SINK` along two ways nearer to square than to parallel only graze each other at an edge, and neither pushes: which way is out would be a guess. So a ledge narrower than that does not hold a box.
- **A capsule and a box** (`contactCapsuleBox`) touch at both ends of where the capsule runs over the face. Where the capsule meets an edge or a corner and not the face, each corner of the face that reaches into it is a point too.
- **Two capsules** (`contactCapsuleCapsule`), or a capsule and the edge of a box, touch at both ends of where they run beside each other, and where they come nearest between those ends. They count as running beside each other when the angle between them is less than 45 degrees.

A lying capsule, and a box that lies on a log, need two points. On a single one the capsule would roll forever, and either would rock from end to end and sink in.

The nearest points of two lines are worked out in double precision. When two lines are almost parallel, a float can place those points anywhere along them, and a long log could miss the one it lies on.

### Four points from many

When more than four points touch, `reduceToManifold` keeps the deepest, the one furthest from it, and the furthest to each side of the line between those two. Points that are within `CONTACT_TOLERANCE` of the best count as equal, and the first of them is kept. Otherwise rounding would pick another point in each step, and a crate over the edge of a platform would walk off it.

### Ground made of triangles

A `TriangleMesh` finds the triangles near a part with its tree, and a `HeightGrid` with its blocks of squares, each square giving two triangles. `meetTriangle` then asks for each triangle whether the part touches it. The faces of a box settle that for most triangles. For the rest, GJK (Gilbert, Johnson and Keerthi's search) finds the nearest points of the triangle and of the box, or of the segment inside a capsule.

**A triangle pushes out of its front only.** It must also tell a part that came through its face from one that met it from the side. A part that brushes past a ledge would otherwise be lifted onto it. A triangle pushes a part when one of these is true:

- The part is no deeper below the face than it reaches in past each of the triangle's edges.
- The center of the part stands over the face, in front of it.
- The part's core touches the face from in front ([fast bodies](#fast-bodies) explains the core), as the fast-body hold leaves it.

Otherwise only the triangle's edges and corners can push the part, as below. A crate lying across a sharp ridge meets both faces of the ridge from the side, and the ridge holds it.

**Of the two sides of a thin wall, only one pushes a part.** A part that runs at a wall can reach out of its far side within a step. The triangles there face away from the part, so on their own they would draw it on into the wall. Such a triangle therefore does not push (`dropFarSides`). It is one that the center of the part lies behind, and that itself lies behind another triangle the part touches, which faces the other way and which the part is no deeper in. Once the part is pushed out of that other one, it has left both. A part whose center starts inside the wall leaves through the nearer side, as it leaves a box.

One case falls through: a body that is placed with its center behind the face, and deeper than it reaches past a seam between two triangles. A box floor pushes such a body out from any depth.

**Triangles in one plane give one manifold** (`contactFace`). A crate on flat ground then costs the solver the same on ten triangles as on one box. Each triangle first says by itself whether the part touches it. The first one that does gives a plane. The others belong to it when they face the same way and no corner of them is further than `CONTACT_TOLERANCE` off it. The side of the part that faces the plane is cut by each of these triangles, and the corners of all that remains are the points of the manifold, four at most as above. Ground that bends keeps one manifold for each plane.

**A point of the part touches the ground once.** A point over the edge between two planes lies in both, as deep along normals a few degrees apart. Two rows there would leave the split of its load open, each pass would move it a little across the faces, and a crate on ground that bends at every triangle would creep. So a point that an earlier plane of the same part already touches is kept for a later one only where it still lies deeper than `DEEPEST_SINK` once the first has pushed it out, the depth by which a box's edge must win against a face. Where a floor meets a wall of the same mesh, a box keeps its point at the foot of the wall for both once it presses the wall deeper than that.

**A triangle that the part reaches only past its edges gives contacts of its own.** The side of the part that faces the plane can lie over a triangle without reaching below it while another side dips under the triangle's edge: a box on its corner beside the edge, or a capsule that leans across it. A part that met the triangle from the side gets such a contact too. They lie where the two overlap least, as deep as they overlap that way. For a box that way comes from the separating axis test of the box and that triangle alone, over the box's faces, the triangle's normal and the squares to an edge of each, a face preferred to an edge as for two boxes. Through a face of the box, the corners of the triangle inside that face are the points, four at most as above: a box that lies across a ridge needs a point at each end of it, or it rocks. Between an edge of the box and one of the triangle there is one point. For a capsule it comes from the edge its segment passes nearest, at one point. The way counts only when it leads out of the ground: not out of the triangle's back, and no corner of a triangle that shares the edge or corner it pushes from lies beyond the plane through that feature, square to it. Otherwise the triangle beyond stands in front and holds the part, and this one adds nothing; it does not fall back to another way. Its own normal adds nothing either, because the part does not reach below it, or met it from the side.

**Triangles share an edge only where their corners are the same to the bit.** The step finds the triangles beside one among those near the part, by their corners, so it keeps nothing about a mesh's seams. A grid keeps that true, and so does a mesh whose triangles copy the positions they share. An edge whose corners differ in a bit acts as a free edge, from which a part beside it can be pushed.

### An edge flush with a face

A ball sinks a little into the floor it rests on. On a floor of tiles, the sunken ball therefore reaches the edge of the next tile a little before it is over that tile, and there the edge pushes it up and back. The faster the ball rolled, the higher it would be thrown.

So a face that holds a round part, a ball or a capsule, holds it against every edge in the face's plane too. Once all pairs are joined, `dropFlushEdges` leaves out each contact of that part on an edge or a corner when its points lie within `DEEPEST_SINK` of the plane. Such an edge has nothing to push: the face already keeps the whole part on its own side of the plane. The two may belong to boxes or to triangles, and to one body or to two.

These keep their contact:

- An edge that stands out of the plane, such as a curb.
- Both edges of a gap, when no face holds the part.
- An edge that another part of the same body meets, such as the far ball of a dumbbell.
- The edge under a lying capsule that lies square to it and only tilts over the end of a face. Without it, a log across two tiles of almost the same height would lose one of its two supports and rock. A log at a slant does lose it, and may rock by about a millimeter.

`touching()` therefore names the next tile once the part is over it, and not before.

A box needs no such face. As it slides onto the next tile, it reaches past that tile's side by less than it sinks for a moment, and the side could stop it. The two only graze each other then, so neither pushes ([two shapes](#two-shapes)), and a triangle's edge is met by the same test.

### What never collides

- Two parts made of triangles never collide. They are level geometry, and no `Dynamic` body may have one.
- A trigger does not sense a `Static` body, or it would report the floor under it in every step. It senses what overlaps it as a step begins, and a fast body that crosses it within the step ([what a fast body crosses](#what-a-fast-body-crosses)). One made of triangles is hollow: it senses what touches its surface, not what lies wholly inside.
- Two bodies that are static or kinematic make no pair, unless one is a trigger. `touching()` never names such a pair.

Tiles side by side make a floor ([an edge flush with a face](#an-edge-flush-with-a-face)). One mesh or one height grid costs a step less, because a part on it meets one body and not several.

### Gaps

Contacts are found where the bodies are as the step begins. Found only where two parts overlap, a crate let go just over another would get none in that step, fall into the crate below, and be pushed out in the next. Each crate of a stack placed with gaps would drop by a step's fall, and the top of a tall stack would fall far past where it comes to rest.

So a pair also keeps a point where its parts lie apart, while their own pulls close the gap along its normal within the step: each body's pull times `dt` squared. The solver lets such a point close its gap in each sub-step and pushes only to keep it from passing. Where it carries a load, the relax pass holds it still, or a body resting on it would report a fall that its pose never makes. The speeds do not count, so a fast body gets no more points than a resting one, and the [fast-body hold](#fast-bodies) stops one that would pass through a surface. A body the solve does not move has no pull, so two sleeping bodies get no such point.

A part on triangles gets such points only where it touches none of them. One that lies on them needs none, and a margin would change which triangles it meets by their face and which past their edges.

A point that bounces came in faster than `RESTITUTION_THRESHOLD`, a speed that closes the widest gap a pair keeps within the step (a check at compile time holds that), so its bounce comes at most that gap early.

### What touches

A contact touches when its bodies overlapped there as the step began, or when the solve pushed them apart there. Only contacts that touch hold a body (`held`), make the pair one that `touching()` names, and are handed out by `manifolds()`, so a caller that reads them never meets a gap the bodies did not close. `touching()` names a pair by the contact that struck hardest: of those that touched, the one where the two bodies approached fastest as the step began, the first of equals. So a board that stood on one end and slams down flat is told by the end that fell. A pair with a trigger is named by the first contact found, because the narrowphase looks for no other. Two of which one crossed the other within the step are named by the point where they first met.

## The solver

The solver finds the impulses that keep bodies from passing into each other and joints from coming apart. It looks at one joint or manifold at a time, corrects the two bodies it connects, and goes on to the next (projected Gauss-Seidel). Each correction disturbs the neighbors a little, so it goes over all of them several times.

### Islands on threads

No contact or joint joins two islands, so each island is solved alone, on the caller's `Workers`, the largest first. The bodies the solve does not move, static, kinematic or asleep, are in none that is solved, and several islands may touch one. So each island works in arrays of its own (`IslandWork`): copies of its bodies, of the bodies it touches that the solve does not move, and of its manifolds and joints. It writes back only its own bodies, manifolds and joints, never what it shares. A kinematic body is moved through the sub-steps in each copy, so every island sees it come nearer as the others do.

An island's result does not depend on the others, so the step's result is the same to the bit in any order and on any number of threads. A body in none of them is left as the step prepared it: nothing after the solve reads the pose of a body the solve does not move.

The cost of an island grows with its bodies, contact points and joints. An island with no contact and no joint only moves its bodies, each alone, so all such islands are solved as one: a world of lone bodies costs one job. The others are handed to the `Workers` one index each, the largest first, so the last to finish is a small one. Pieces sized by measured time would not help: the caller solves the first, largest island alone before it knows how long one takes.

### Sub-steps and springs

The step is cut into `StepParams::subSteps` shorter sub-steps. The method is Catto's "soft step", which Box2D uses. Each sub-step does this:

1. It adds the sub-step's share of gravity and damping to the velocities.
2. It applies the impulses that the last sub-step ended with. This is the **warm start**: the answer changes little from one sub-step to the next, so the solver begins close to it.
3. It runs the **biased pass**. Each contact and joint acts as a stiff spring here: it also pushes bodies out of an overlap, and pulls a drifted joint together.
4. It moves the poses.
5. It runs the **relax pass**, without the springs. This pass takes the speed that the springs added back out of the velocities, so lifting a body out of a floor does not throw it.

Each pass solves every joint and then every contact, so where a joint and a surface disagree, the surface wins. `solveStep` does all of this in one call, so that no caller can change the order: if the relax pass ran before the poses moved, an overlap would never close.

**The spring keeps its speed.** The relax pass takes the lifting speed out of the bodies, and the contact remembers it as its `lift`. The next biased pass starts the spring from there. The speed it remembers is limited to what the spring itself asks for, so that pushes from elsewhere are not added again in every sub-step. As a result a body rises out of an overlap at nearly the same rate whatever the length of the sub-step: 9.45 per second, which is w (zeta - sqrt(zeta^2 - 1)) for a spring with angular frequency w and damping ratio zeta, and 1.9 % less at the longest sub-step. The sink of a body at rest is its pull over w^2 at any number of sub-steps.

**Contacts are found once a step and then follow their bodies.** In each sub-step the depth changes as the bodies move, the lever arms turn with them, and how hard each body is to move at each contact is worked out again at the new pose. On a capsule, only the arm to the segment inside it turns, so the contact stays below a ball or a capsule that rolls. Travel and turn are summed from the start of the step and added to the pose once at its end, because adding them in every sub-step would round the pose each time.

The stiffness of a contact's spring and the thresholds are constants in the code and not settings. Two programs that step the same bodies must use the same ones, and a wrong stiffness looks like a bug in the physics.

### What keeps a stack standing

A stack of crates needs three things, and starts to lean when one is missing:

- **The warm start.** The first sub-step of a step starts from the impulses of the last step, each sub-step taking its share. A new contact takes those of the nearest old contact of its pair within `MATCH_RADIUS_SQ`, on whichever body it moved less. The old contacts are sorted along x on each body, so a new one looks only at those near it, and a pair with many contacts costs no more than sorting them. What a step reports as `Contact::normalImpulse` is the sum over its sub-steps, and what it carries on is that sum without the push of a bounce. A manifold that came in fast enough to bounce starts from its bounce alone, because the push of a landing would throw it apart again.
- **The order of a sub-step**, which is solve, move, relax.
- **Friction along two fixed axes of the surface**, limited together to the friction cone. With a single impulse along the sliding direction, that direction would flip in every pass and shake the stack.

**Even so, a tall stack buckles.** Each contact is a spring, so a stack sinks as a column of springs does ([how deep a body sinks](#how-deep-a-body-sinks)), and when it leans, the springs on the low side give and let it lean further. In steps of 1/60 s at `MIN_SUB_STEPS`, a stack set down touching or 0.5 mm apart and left to sleep stands 6 crates high of 4 cm, 16 of 20 cm, 36 of 1 m and 53 of 5 m, and a taller one may fall. One that is kept awake keeps leaning: 9 crates of 20 cm or 15 of 1 m fall within a minute. A stack stands higher the larger its crates are, but its height grows much more slowly than their size. Most of what fells it is the settling, as each crate sinks into the one below: set down already sunk as deep as it rests, a stack stands 18 high of 20 cm, 37 of 1 m and 56 of 5 m. More sub-steps help that stack most: at 8, 25 of 20 cm and 50 of 1 m stand, and set down touching, 17 and 36.

### Contacts and friction

**The points of a manifold are solved together.** When they are solved one after another, one pass pushes a face unevenly and turns the body. A face has four points, but three pushes are enough to hold it, so there are many equal answers. `BLOCK_COMPLIANCE` picks the one that shares the push over all of them. Each point asks for its own share of its speed, a spring for what its pass closes and a gap for all of it: a gap beside springs would otherwise keep the push they give up, and a body that rests half on a gap would rock.

**Friction and push take turns.** In the biased pass friction comes first and the push last. The friction of the manifold is then cut to what the new push allows, as a whole and not at each point, because a face shares its push among its corners differently in each pass, and a box on a slope would creep. In the relax pass the push comes first, and friction may use what remains of it. The push that lifts a body out of an overlap is no load, so it gives no friction.

The two friction axes are solved together where the contact holds. Where it slides, one push acts against the direction of the slip. Two separate pushes would both turn a thin rod about its length, and turn it too far.

**Friction holds a velocity, not a place.** It stops what slips in a step, but nothing pulls back what has slipped, so on uneven ground a body kept awake, with `canSleep` false, can creep, by less than a millimeter in a second. One that may sleep falls asleep and stays where it lies.

**A surface can run.** `Body::surfaceVelocity` says how fast a body's surface runs along itself, as a belt's does. Friction then holds the two surfaces still on each other, not the two bodies: a belt carries what lies on it up to its own speed, as fast as their friction allows, and a walker whose surface runs back as fast as it walks pushes nothing along with its feet. Each contact takes the part of the vector across its normal, so every face of a body runs the same way. A belt's bottom carries what lies under it the same way as its top, because one vector cannot run round a loop. The push along the normal and the bounce do not change. A contact between two surfaces that run unlike wakes the bodies it joins and keeps them awake, so a box that a stop holds on a running belt does not sleep. A body's own surface does not count when it is asked whether that body rests.

**Two bodies make one surface.** Their friction is the geometric mean of the two, so ice is still slippery under rubber. Their restitution is the larger of the two, so a ball bounces on a dead floor.

### A bounce

A contact bounces only when its bodies came in faster than `RESTITUTION_THRESHOLD`, measured before the step adds its pull. A body at rest falls onto its floor by the pull of one step in every step, and that is no bounce. The fastest point of a manifold decides for all its points.

A bounce follows **Poisson's law**: the impulses that stop the approach are found first, and then restitution's share of them is given again. The usual simple rule, Newton's law, gives each point a speed to leave with. It can return more energy than came in, as when one end of a rod lands while the other rises.

1. **The approach** is taken from the velocities after the first sub-step's damping, and without gravity's pull. Taken before the damping, a bounce would give back the speed that damping took.
2. **What stops it** is found in passes over every contact and joint of the island. They end when one changes no speed by enough to move anything by `CONTACT_TOLERANCE` in a step of `MAX_DT`, whatever the step's own length, or after `StepParams::bouncePasses` of them. A ball that lands on a crate therefore meets the crate as the floor below holds it, and one that strikes a hanging weight meets the joint it hangs from. A joint's hold on an angle takes no part: its torque is limited, and gives nothing in the instant of a bounce. These passes move the velocities in double precision, because in a float a small change is rounded away while its impulse is kept, and the next pass pushes again for it. The joints of the island are still solved in float.
3. **Restitution's share** is added to that impulse, and the sum is the least push of each bouncing contact. The passes then find what holds the other bodies against it, from the same start: every push of the island raised by its largest restitution.
4. **The least push is applied whole,** with the warm start of the first sub-step, and no pass of that sub-step may go below it. Left to the passes, it would reach only a part of the way through a stack in one sub-step. What the joints held with while it was found is applied with it, or the bodies behind would move on with more energy than came in. The later sub-steps start without either, and without the friction that came with the push.

**A bounce makes no energy, however few passes it gets.** A pass is one round of coordinate descent on a convex function (Cottle, Pang and Stone, "The Linear Complementarity Problem"), so it can only take energy out. What could make some is the raise: a contact that the first passes pushed too far is pushed further by it. So all pushes are first cut by one factor, a / (a + b). Here a is the sum of the pushes times the speeds they met, and b is the same sum for the speeds they left, where that is above zero. This is the point along the pushes at which the energy is least, and a raise from there by 1 + e, with e at most 1, returns at most e^2 of what the pushes took.

Too few passes only let less of a bounce through a tall stack (`StepParams::bouncePasses`, [where the constants come from](#where-the-constants-come-from)).

**A body of restitution 0 can still leave the floor, as a rigid body does.** A sliding box whose corner catches turns over that corner, and once its spin pulls its center up harder than gravity pulls it down, it leaves the floor: it trips, it does not bounce. A ball, and a capsule lying on its side, have no corner to trip over, and stay on the floor at any friction.

Because the least push is found without friction and applied before friction acts, it does the work of a frictionless bounce, which returns no more than came in. For a single pair that is e^2 of the energy that the approach lost, with e the restitution, which is Stronge's bound ("Impact Mechanics"). [What the domain does not cover](#what-the-domain-does-not-cover) names the case that can still make energy.

### How a body turns

A `Dynamic` body turns by the whole angle of its spin in each sub-step. A single capsule turns as a spinning top that nothing pushes: its angular momentum stays the same, and its axis circles around it. When it is turned about its whole spin at once, a thin capsule circles where it should tip over, and gains energy. A body of any other shape, and one that its caller moves, turns about its spin.

**A step turns a body by at most `MAX_TURN`,** if the spin moves its surface. A faster spin is cut at each move. That takes energy out of the body, but a body on joints drifts off them by what was cut ([Joints](#joints)). A single ball may spin at any speed, and a single capsule about its own axis. The limit is a quarter of pi, as in Box2D: a box looks the same after every quarter turn, so past half of one a step could not tell which way it went. That is 47 rad/s in a step of `MAX_DT`, and a step half as long allows twice as much.

The limit exists because a contact is found once a step. A corner that has just bounced off a floor leaves it slowly and moves with the spin of the body. If the body turns far enough in the same step, the corner comes back down, and the solver stops it like a contact at rest, so the bounce is lost.

### Joints

**An anchor may not lie too far off its body.** The further off it is, the more a push there turns the body instead of moving it. The load pulls along the arm, where the joint's mass is up to `MAX_ANCHOR_SPREAD` times the mass across it, so it is worked out in double: rounded to a float, a pendulum gains energy. For a cube the limit is about 180 half-sizes from its center.

**A light body on a loaded joint turns fast.** The lighter and smaller it is compared with what hangs below it, the faster it turns about its anchor. The sub-steps follow such turns, because each joint is aimed again at the new pose in every sub-step. A step promises this for a link that carries up to three times its own weight (`MAX_JOINT_LOAD`). Past that a thin link can turn faster than the sub-steps follow, and its chain gains energy. A heavier link or more sub-steps help.

**A link whose joints would turn it faster than `MAX_TURN` can gain energy.** Its spin is cut after the joints are solved, so in each sub-step its anchors drift apart by the cut spin times the arm. The joints' springs then close that gap, and give energy as they do. Cutting the spin before the joints are solved does not mend it: they turn the link past the limit again.

**A `Distance` joint is fastened on its body,** inside the body's bound. When the anchor lies outside, the body swings it on a wide arc as it turns. The rod holds its anchors only along its own line, and the arc leaves that line by the arm times the square of the turn in a sub-step, so the body can gain energy.

**A joint's hold on an angle** (`holdTorque`) works as a muscle. It is a spring as stiff as the inertia of the two bodies and the joint's `holdHertz` make it, at the default much softer than the joint itself, and it pulls with at most its torque. An arm that carries more than itself therefore sags before the torque reaches its limit.

### How a body's mass is spread

`MassModel` treats a body as a solid box over the bound of its parts. A body that is one single capsule is treated as that capsule, because an upright capsule turns much more easily about its axis than its box would.

## Fast bodies

Contacts are found where the bodies are when the step begins. A small body that is fast enough to cross a thin floor in one step would be past it without ever touching it. After the solve, the step therefore follows the fast bodies along their move and stops those that would pass through a surface. This is the **fast-body hold**.

It stops a body only at **barriers**, the things no contact pushes: static and kinematic bodies, and those simulated by another program. It does not stop a body at a `Dynamic` one, but it says that the two met ([what a fast body crosses](#what-a-fast-body-crosses)).

### The skeleton and the core

Each box and capsule has two smaller shapes inside it:

- **The skeleton** is the part shrunk by its smallest half-size on every side. A ball and a cube shrink to a point, a capsule to its segment, and a longer box to a line or a flat box.
- **The core** is the skeleton grown back by three quarters of that half-size (`CORE_SIZE`). It reaches into every end of a long part, and leaves out the outer quarter.

A body at rest sinks much less than that outer quarter. Its core therefore stays clear of the floor, and a body that rests or slides is not stopped at a seam, a crest or the edge of a floor tile.

### Which parts are followed

A part is followed when one of these is true:

- A point of its skeleton moved further in the step than the core's radius, the turn and the barrier's own move included.
- A contact with a barrier already reached deeper than the outer quarter when the step began. A joint or a load can press such a body in by less than its core's radius a step, and it would creep through.

### Where it meets a surface

The body is moved from where the step began to where the solve left it: its center of mass along a straight line, and its turn about one axis. The search for the first touch works as in Box2D (Catto's time of impact). It takes the nearest points of skeleton and surface and the plane between them, follows the corner of the skeleton that goes furthest past that plane until it is one core's radius away, and then takes the nearest points again. Each round brings the corner nearer by at least a fixed amount, so the search always ends.

A barrier that its caller moved in the step is taken as standing still, and the part's start is carried along with it. A slab therefore pushes a small ball ahead however fast it moves, and a rising platform lifts the box on it. A sleeping body in the way wakes.

A touch counts only when the move would take the skeleton through the surface, out of its front. For a triangle the front is given by the order of its corners, and a body that comes from behind passes. A fast ball that meets a rising slope touches it with its core, but its skeleton stays in front, so its contacts take it. A curb higher than a quarter of its radius stops it. A body that carries more than the domain allows may sink so far that a seam stops it, but nothing ever throws it.

### What the hold does

- **The body is put where its core first touched the surface.** When its core already touched as the step began, it is put just before the point where its skeleton would pass in. The corner that goes in furthest may still come from clear, as the far end of a body that rests on the other. That corner is then also followed alone, and the body is put where its core first touches, if that comes sooner. Only the nearest touch counts. Each search goes no further than where the last one held the body, though, and that shows in the last digits. So the barriers are met in one order: along the broadphase's axis, and by id where two begin together.
- **Its velocity stays,** so the contacts of the next step bounce it or slide it like a slow body. Only gravity's share is corrected: the body fell only a part of the way, so it keeps only that part of what the pull gave it. Otherwise every landing would add energy. The share is read off the step's change of velocity, so where a floor took up the pull, as under a ball that slides into a wall, there is nothing to correct.
- **It pays for a rise.** A contact in the same step can hide the pull's share: a rod whose end bounces while its middle falls on shows no pull in its change of velocity, and is put back up all the same. So a body put back higher than the solve left it pays for the rise out of its speed, first out of its speed up or down and then out of the rest, and keeps its speed along the floor while the first is enough. A body too slow to pay stops, and keeps the rest ([energy](#energy)).
- **Its spin turns with its pose,** so that it stays the same spin in the body's own frame. A thin rod would otherwise spin about an axis that is much harder to turn, and gain energy.
- **A skeleton that already lies inside a surface**, or would pass into it right as the step begins, would stop its body in every step. The search then follows a core around the center of the part. If that center is also the body's center of mass, the hold stops only the center and lets the body turn on. If the center lies inside too, the hold does nothing and the contacts push the body out.

**A landing corner can lie deep, but the center never passes the surface.** The hold stops the skeleton, and the corner of a box lies up to 1.73 times its smallest half-size beyond it, for the contacts of the next steps to lift out. The spin a step begins with does not carry a corner in, the fall does: a margin for the spin finds nothing more, and only points kept by each point's own speed could find the fall in time, which [gaps](#gaps) leave out.

One case is open. When a kinematic body turns far in a step, as a fast paddle does, the step finds everything that its arc sweeps over. But it carries what the paddle meets along the straight line between the start and the end of that arc, so a body slightly beyond the paddle's reach can be met too.

### What a fast body crosses

After the hold, the step follows each fast body once more, to where the hold left it, and looks for what the hold let it through: triggers, and `Dynamic` bodies such as a crate or a character. One that its caller moves is followed as well, along the straight line and the turn that its velocities give, but only past triggers. A trigger that is fast itself is followed past every body that is not `Static`, so a swung blade senses each body that it goes through.

What is found only adds a pair to `touching()`, with the point, the normal and the speed of the moment when the two first touched. It pushes nothing, wakes nothing and changes nothing in the steps that come. A body that goes through several in one step names each of them, in the order of their ids and not of its way.

**A pair is named here only when the two touch neither as the step begins nor as it ends.** The narrowphase names the first in this step and the second in the next one, so a body that comes to rest in a trigger is not sensed a step sooner than a slow one. The whole part is followed and not its core, so a pair is found as far out as the narrowphase would find it. A trigger made of triangles is met from either side, by what goes through its surface.

What stays open:

- **A body that moves less than its core's radius in the step** is not fast. It can cut the corner of another body unseen, but never cross one that stands still.
- **A body that ends the step inside a `Dynamic` one** is named in the next step, by a contact like any other. The point then lies where the two overlap, and the speed can be zero, because past the middle the way out leads ahead.
- **Two that both turn** are not both followed along their arcs. The one that turns further is, and the other is taken as standing still where it ends, as a barrier is. A body that brushes the edge of the two can therefore be missed, or named though it passed just beside. A ball that rolls does not count as turning, nor a capsule that rolls about its own axis.
- **A trigger that turns by more than some 45 degrees in the step,** over a small body and past it, can miss it.
- **A part made of triangles** has no core, so it is not followed. A trigger of triangles that its caller moves senses the fast bodies that it meets, and can pass a slow one unseen.

## Sleeping

A body that has been at rest for `SLEEP_DELAY` can sleep. It falls asleep together with its whole island, and only when every body of the island has rested that long and something outside the island holds it. A still crate on a stack that is settling waits for the rest.

**At rest** means that no point of the body moves faster than `SLEEP_SPEED`. Two separate limits on speed and spin would let a tall box pass that slowly tips over an edge. The limit counts for the velocity the body leaves the step with, and for its move during the step. A body that a contact is still lifting out of an overlap shows that only in its move, because the relax pass takes it out of the velocity.

**A sleeping body is a wall to the solver,** so an island wakes as a whole. It wakes when:

- an awake `Dynamic` body touches it, or a kinematic one that has a velocity,
- an awake `Dynamic` body lies above it within the reach of its pull ([gaps](#gaps)). A lamp that swings on a joint just over a crate keeps the crate awake,
- a body its caller moves reaches it anywhere along its move in the step,
- nothing outside the island holds it any more,
- a `Static` body that touches it, or a `Kinematic` one that stands still, is new, or has another pose, other shapes or another friction than before, or a `HeightGrid` was written to under it,
- a body that it touched is gone, was moved off awake, or no longer collides with it,
- a joint of it is gone, new or set anew, or holds it to a `Static` body, or a `Kinematic` one that stands still, that has another pose than before,
- a surface that touches it runs unlike its own (`Body::surfaceVelocity`),
- the gravity is not that of the last step (`StepParams::gravity`),
- its caller gives one of its bodies a velocity or sets `sleeping` to false.

A static body that stays as it was never wakes it, and neither does a trigger or a spin that `freezeRotation` drops. Sleeping bodies still have contacts, so a stack stays up. What its caller changes on a sleeping body itself, such as its mass or its `acceleration`, does not wake it, and neither does another angle for a joint to hold (`Joint::heldRotation`): set `sleeping` to false with the change.

**The step finds what changed by comparing** each pair, each joint and its gravity with those of the last step (`findStirred`). In a first step, and in the one after `forget`, there is nothing to compare with, so bodies that are handed in asleep sleep on. The pose of a `Dynamic` body does not count: one that its caller puts elsewhere asleep, as a network correction may, sleeps on, and so does what lay on it. Either wakes only when nothing holds it any more, or when a still body touches it that was not beside it before. After `HeightGrid::write`, a body beside the changed squares sleeps on where one call wrote every region changed since the last step. A second call may wake it too. Ground, a joint or gravity that changes also starts the rest of an awake body anew, so nothing falls asleep on ground that rises, on a rod that is shortened or under gravity that turns, too slowly to keep it awake.

A body with `canSleep` set to false never rests, and keeps its island awake.

## Between steps

A game often draws more frames than it takes steps. Drawn where the last step left them, the bodies would stutter. `coasted` gives the pose of a body some steps, or a share of one, later, as if nothing touched it on the way.

**It uses the step's own rule.** A whole step is taken as the step takes it, in the same sub-steps, with gravity, damping, the limit on the spin and then the move. After whole steps the answer is therefore the same to the bit as what the steps themselves give. Within a step, a body that turns about one axis is turned once by the sum, which is faster and differs only by rounding. A single capsule, whose axis circles, takes each sub-step.

**It turns a body about its center of mass,** as a step does. The body's origin then moves on an arc. For a part one meter off the origin that spins at 20 rad/s, the arc is 49 mm away from the straight line after a step at 64 Hz.

**The pull of gravity and of its own `acceleration` acts only on a body that nothing held in the last step** (`Body::held`). What holds a body are its contacts and joints, and a coast has neither. A ball on a floor would be drawn sinking into it during each step and jumping back at the next. So:

- A body in free fall is drawn exactly where the next steps carry it.
- A body that is held is drawn without its fall, at most what it would fall in one step. The next step takes it up.
- A body that leaves the ground counts as held in the step in which it leaves, because it still touched when that step began. It falls from the next one on.

A step that carries the body out of the domain, past `MAX_EXTENT` or `MAX_SPEED`, ends the coast there. A sleeping body comes back as it was handed, unless its caller gave it a velocity.

## A replay

A networked game sometimes takes steps again from an earlier state, when its server disagrees about what happened. `StepParams::replaying` marks such a step. The step then reports no touching pair, counts no rest and puts nothing to sleep, because all of that was decided when the step first ran. Where what holds a sleeping body changed, or the gravity, the next step that is no replay wakes it, by a comparison with the last one before the replay. A body that another program simulates makes no pair with another body that the step cannot push, which is a `Static` or `Kinematic` one or another of its kind, unless one of the two is a trigger.

What the `Stepper` carries from the last step is not taken back to the earlier state. To a replay it is only the solver's first guess, so it ends very near the steps it repeats but not on the same bits.

## Determinism

Two `Stepper`s that take the same steps from the same start give the same result to the bit, on any number of threads, and in every build of one source with GCC or Clang, on Linux or Windows. The result depends on two things: the bodies, parts, joints and parameters handed in, and what the `Stepper` carries from the steps before. Four rules make that work:

- **Order comes from places and ids.** Every order a step depends on is by where bodies begin along the broadphase's axis, and by `Body::id` where two begin together. Joints go by the ids of their bodies and then by `Joint::id`. The order in the arrays does not matter. The parts of a body are taken in the order its caller gives them. The triangles of a mesh are sorted by where they lie, and the given order decides only between equal ones.
- **Threads only share out work.** Each job writes its own data, and the results are joined in a fixed order.
- **The arithmetic is the same everywhere.** A step uses only basic arithmetic and `sqrt`, which IEEE 754 defines exactly, and functions that are exact by nature (`fabs`, `floor`, `ceil`, `copysign`, `ilogb`, `isfinite`, `isnan`). The math libraries of two systems give different `sin`, `cos` and `atan2`, so the angles of a step come from polynomials in `rotationBetween` and `turned`. The suite checks that the library calls no function of that kind.
- **The compiler may not change it.** The library is built with `-fno-fast-math -ffp-contract=off`. Fast-math reorders sums and assumes there is no NaN. A fused multiply-add is rounded once where the written one is rounded twice. The flags come after the consumer's own and also apply to code that includes the headers, which hold inline math. CI builds the suite with `-march=x86-64-v3 -ffast-math` to test this.

## The domain

**The domain** is the set of limits inside which a step keeps its promises: how small, large, fast and heavy things may be, and how hard gravity may pull them. `unfit` names what lies outside, and a step asserts it. A load depends on which body carries which, so only the scene knows it. Limits on loads are therefore stated here and checked by nothing.

A step can itself carry a body out of the domain, when it falls off the world or is flung. Taking it out is up to the caller: `unfit` refuses it, and the next step it is handed to asserts. The same goes for a joint whose anchor left the world with its body.

### What a step promises

- **Every number it hands back is finite.**
- **No part's center passes through a surface** that the fast-body hold guards. A part is therefore never deeper in a surface than the distance from its center to its own surface, plus its sink.
- **A body at rest lies no deeper than twice its sink, and under its own weight, outside a wedge, no deeper than `MAX_SINK`, unless it stands on one corner or two: then up to 7 times a ball's sink.** Far from the origin, what rounding leaves is added to each. A body that fell asleep while a contact was still lifting it keeps what the lift had left.
- **It makes no energy,** except for a few small amounts that are listed under [energy](#energy).
- **A bounce keeps its height.** Inside `MAX_TURN`, a bounce keeps at least 0.9 of the energy that comes back faster than `RESTITUTION_THRESHOLD`. That is 0.95 of the speed. A difference in speed of 5 % is about the smallest that a viewer notices (McKee, "A local mechanism for differential velocity detection", 1981).

### The limits

| What                                            | Limit                                                                                                                                                       | Checked by              | Tested in                                                                             |
|-------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------|-------------------------|---------------------------------------------------------------------------------------|
| A box's half-size, a capsule's radius           | At least `MIN_SIZE`, 1 cm                                                                                                                                   | `unfit`                 | step.cpp; solver.cpp and fast.cpp, with bodies as small as `unfit` takes              |
| Where a body lies                               | `MAX_EXTENT`, 1 km from the origin along each axis, for its origin and every point of its parts                                                             | `unfit`                 | step.cpp; domain.cpp, with scenes at the corners of the world                         |
| A `Dynamic` body's shape                        | Its largest inertia is at most `MAX_INERTIA_SPREAD`, 1e5, times its smallest                                                                                | `unfit`                 | step.cpp; domain.cpp, with a capsule as long and thin as that allows                  |
| A `Dynamic` body's mass                         | `MIN_MASS` to `MAX_MASS`, 1e-12 to 1e9 kg                                                                                                                   | `unfit`                 | step.cpp; domain.cpp                                                                  |
| A body's speed                                  | `MAX_SPEED`, 1 km/s at its fastest point, its spin included                                                                                                 | `unfit`                 | step.cpp; domain.cpp, with bodies that fast                                           |
| A surface's speed                               | `MAX_SPEED` for `surfaceVelocity`                                                                                                                           | `unfit`                 | step.cpp                                                                              |
| A `Dynamic` body's turn in a step               | `MAX_TURN`, a quarter of pi; a faster spin is cut to it                                                                                                     | The step                | solver.cpp                                                                            |
| A joint's anchor                                | `MAX_ANCHOR_SPREAD`, 1e5, off a `Dynamic` body, and within `MAX_EXTENT` in the world                                                                        | `unfit`                 | step.cpp; joints.cpp, with a point joint that far off; domain.cpp                     |
| A `Distance` joint's anchor on a `Dynamic` body | Inside the body's bound, unless the body has `freezeRotation`                                                                                               | `unfit`                 | step.cpp; domain.cpp                                                                  |
| A `Distance` joint's length                     | The diagonal of the world, 3,464 m                                                                                                                          | `unfit`                 | step.cpp                                                                              |
| A step's length                                 | `MAX_DT`, 1/60 s                                                                                                                                            | `unfit`                 | step.cpp; domain.cpp, with steps up to it                                             |
| A step's sub-steps                              | At least `MIN_SUB_STEPS`, 4, and no upper limit                                                                                                             | `unfit`                 | step.cpp; domain.cpp, at 4 and at 16                                                  |
| A `Dynamic` body's pull                         | `MAX_ACCELERATION`, 30 m/s^2, about 3 g                                                                                                                     | `unfit`                 | step.cpp; fast.cpp; domain.cpp                                                        |
| The other numbers of bodies and joints          | Restitution and stiffness from 0 to 1; friction, damping and `holdTorque` zero or more; `holdHertz` above zero                                              | `unfit`                 | step.cpp                                                                              |
| A load                                          | `MAX_CONTACT_LOAD`: a body carries up to 30 times its own weight, and is at least four times as thick as it then sinks                                      | Nothing                 | solver.cpp, with a heavy body on a light one; domain.cpp                              |
| How deep a resting body sinks                   | `MAX_SINK`, `(1 - CORE_SIZE) * MIN_SIZE`: 2.5 mm under its own weight, the quarter its core leaves out. A load, or one or two corners alone, sink it deeper | Nothing                 | domain.cpp, at the origin, at the world's edge and on one corner                      |
| A joint's load                                  | `MAX_JOINT_LOAD`: a link carries up to 3 times its own weight                                                                                               | Nothing                 | domain.cpp, with chains; joints.cpp, with light links of two kinds at 10 and 30 times |
| A body set on a `Dynamic` body                  | It touches that body, or falls onto it slower than its core's radius a step                                                                                 | Nothing                 | domain.cpp, with a body on a box                                                      |
| A body its caller moves                         | It is handed in where the step ends, with velocities equal to its move over `dt`                                                                            | Nothing                 | fast.cpp                                                                              |
| A body wedged between two surfaces              | It may stay as deep as it landed                                                                                                                            | A property of the model | domain.cpp, with a cradle of two logs                                                 |
| A bounce                                        | Only what comes in faster than `RESTITUTION_THRESHOLD`, 1 m/s, bounces                                                                                      | The step                | solver.cpp                                                                            |
| A contact's recovery                            | It lifts a body out of an overlap at no more than `MAX_RECOVERY_SPEED`, 3 m/s                                                                               | The step                | solver.cpp; domain.cpp, in the lift of a landing                                      |
| Energy                                          | None is made, but for the small amounts below                                                                                                               | The step                | solver.cpp, with bounces; domain.cpp, in every scene                                  |
| Sleep                                           | A body that falls asleep while it is being lifted keeps at most 0.057 mm of its overlap at 60 Hz, and twice that on a body that moves                       | The step                | domain.cpp, with bodies at rest                                                       |

### How deep a body sinks

A contact is a spring with a frequency of 30 Hz (`CONTACT_HERTZ`), so a pull of a sinks a body by a / (2 pi 30 Hz)^2. At `MAX_ACCELERATION` that is `DEEPEST_SINK`, 0.84 mm. Three things make it deeper:

- **A contact away from the body's center.** A push there also turns the body, so the spring works on less mass. The sink grows by the body's mass over the mass at that point: 1 for a ball, 4 at the end of a capsule, 5.5 at the corner of a rod-like box and 7 at the corner of a plate, the most any body has.
- **A load.** A body that carries R times its own weight sinks (1 + R) times as deep. On a body that moves too, the spring works on both, on m M / (m + M) with m its mass and M the mass below it, so it sinks 1 + m / M times deeper again. The top of a stack of n equal crates therefore sinks n^2 times as deep as one crate on the floor.
- **A wedge.** In a narrow groove each side can carry more than the body's weight.

### Why these limits

- **The least size and the pull.** A check at compile time holds a thin rod that lies on its two ends, at `MAX_ACCELERATION`, inside the outer quarter that the core of the least part leaves out, `MAX_SINK`: each end carries half of the weight, so the rod sinks twice as deep as a ball. A thin plate across two opposite corners sinks up to 3.5 times as deep as a ball, and a body that stands on one corner up to 7 times. For a part near the least size that is past `MAX_SINK` under more than about 2.6 g and 1.3 g. Its core then reaches what it stands on: the fast-body hold follows the part but does not move it, and it rests and sleeps. A core small enough for that corner would change every fast landing, so the promise names the case instead. A part only a few tenths of a millimeter thick falls through the seams of a mesh.
- **The size of the world.** At `MAX_EXTENT` neighboring floats lie closer than `CONTACT_TOLERANCE`, and twice as far out they do not. A body that rests out there lies slightly deeper, because the small moves that would lift it are rounded away.
- **The shape.** `MAX_INERTIA_SPREAD` allows a box about 447 times as long as it is thick, or a capsule 388 times. A joint's hold on an angle works with the inertia as one matrix in world space, in double. The spins it acts on are floats, which keep a small entry only to about a ten-millionth of a large one. Contacts and the points of joints use the inertia in the body's own axes, where nothing is lost.
- **The mass.** Within this range and these sizes, every inertia and every inverse is a normal float. Apart from that, the mass alone changes nothing about a step.
- **The speed.** It is about that of a rifle bullet.
- **The anchor of a `Distance` joint.** Fastened outside its body's bound, it can make energy ([Joints](#joints)).
- **The length of a step, with the pull.** In a step of `MAX_DT`, two bodies pulled at `MAX_ACCELERATION` close no wider gap than an approach at `RESTITUTION_THRESHOLD` does, which a check at compile time holds, so an approach fast enough to bounce closes any gap that a pair keeps ([gaps](#gaps)). A body let go at that pull falls 8.3 mm in such a step. One with a half-size under 1.1 cm then counts as a fast one, which costs a search and moves it no differently. A contact's spring also needs short sub-steps ([`CONTACT_HERTZ`](#where-the-constants-come-from)).
- **A load.** `MAX_CONTACT_LOAD` is what a step promises to hold. Past it the lowest body of a stack sinks deeper, until the stack squeezes it out sideways, and a light deck under a heavy body lies deep in the floor and the body as deep in the deck. A heavier or a thicker body at the bottom helps. Two ways to hold such a load stiffer were tried and dropped. A spring that stiffens with the load outruns the solver, whose pass closes only m / (m + M) of what is left: tall stacks fell and the deck shook. A contact that counts the heavier body as at most 30 times the lighter no longer keeps momentum: the floor feels less than stands on it, and a ball that bounces off a body so counted gains energy.
- **A body set on a `Dynamic` body.** The fast-body hold stops a body only at what no contact pushes, so a fast one could pass into a `Dynamic` body.
- **A body its caller moves.** The step follows such a body from where it begins to where it ends. The velocities tell the step where it begins. They are also what the body's contacts feel.
- **A wedge.** The recovery pushes a wedged body out along the normals of the two sides, and friction on the sides holds it back. Each side carries 1 / (2 (cos a - mu sin a)) of the body's weight, where a is how far its normal leans off upright and mu is the friction. Where friction is strong enough to lock the wedge, the body stays as deep as it landed. With less friction it rests where what is left of the push carries its weight.
- **A contact's recovery.** It grows with the depth, so without a limit a body placed deep inside another would shoot out.
- **Sleep.** A body sleeps once the lift out of its overlap is slower than `SLEEP_SPEED`, and keeps what the lift has not closed by then. When the load on a body is uneven, the tilt it leaves closes more slowly.

### Energy

A step may add these amounts to the energy of a scene:

- What rounding changes: half a float's spacing of each speed in every sub-step, at the larger of its speeds before and after the step and in the frame the energy is read in, and what rounding a body's turn does to its spin.
- What the spring of a contact or a joint holds at twice the sink under its load.
- What the fast-body hold puts a body back up by that its speed cannot pay for: at most its weight times its move in the step.
- What the recovery lifts a landing by. A landing is as deep as a step carries the body's fastest point, and the fast-body hold limits that to about its smallest half-size.
- The weight of the bodies times half a sub-step's travel. A sub-step updates the velocity first and then moves the body at it, so a rising body lies slightly above where its energy would put it.

### What the domain does not cover

**A bounce with friction can make energy.** The least push of a bounce is found without friction. When friction then stops a corner that was slipping, it can also change how fast the corner moves along the normal, and the bounce returns more than it should. Any law of restitution together with Coulomb's friction can do this: Newton's law does in Kane's double pendulum, and Poisson's law where more than one contact rubs (Glocker, "Energetic consistency conditions for standard impacts", parts I and II). Stronge's energetic coefficient avoids it for a single contact ("Impact Mechanics"). The sweeps have not shown it.

**A few more scenes break a promise.** Each waits for a design of its own, and the sweeps find them rarely:

- **A fast part's center passes a surface:** a thin body whose fastest point moves at half of `MAX_SPEED` or more, into a mesh or a grid.
- **A fast body gains a little energy.**
- **A link that its joints turn past `MAX_TURN` gains energy** ([Joints](#joints)).
- **A tall box of `MAX_MASS` on a grid lies deeper than twice its sink.**
- **A body of `MAX_MASS` and of the least size** falls between two logs of the least size, and a ball like it on a rod of the least size gains energy.
- **A box on two large logs far from the origin,** at restitution 1, gains a little energy.

### How the domain is tested

`tests/domain.cpp` draws whole scenes at random, at and near every corner of the domain, and checks what a step promises after each of their steps. It uses only the geometry of the scene and the numbers on this page, never what the library reports. These runs are called the **sweeps**. There are six kinds of scene: a body that is dropped, a fast one, one that rests on another or in a cradle, one that hangs on a joint, a chain, and a stack or a row that is struck.

A scene is drawn from a **seed**, a number that always gives the same scene, so a scene that fails can be run again. CI runs a fixed set of seeds of each kind at 4 and at 16 sub-steps, fewer under a sanitizer, together with the scenes that once failed. `VKM_PHYSICS_SWEEP="<first> <count>"` runs other seeds, and `VKM_PHYSICS_SWEEP_SUB_STEPS="<count>"` runs them at another number of sub-steps, `MIN_SUB_STEPS` or more. `tests/step.cpp` checks that `unfit` refuses each limit exactly at its edge.

## Why at least four sub-steps

`MIN_SUB_STEPS` is set by the length of a sub-step, and keeps the promise about a bounce with room. A step may turn a body by up to `MAX_TURN`, and its sub-steps share that turn. The contact of a bounce is found as the step begins, so the more a sub-step turns the body, the less of the bounce a corner keeps. With two, a few landings on a corner keep less than the 0.9 that the domain promises.

**The length of a sub-step decides it.** At four it is at most a quarter of `MAX_DT`, 1/240 s. `MAX_JOINT_LOAD` and the spring of a contact are stated for that length. With fewer sub-steps in a step of `MAX_DT`, chains at `MAX_JOINT_LOAD` made energy, pendulums stretched their joints, and boxes in a cradle stayed too deep. All of it went away at the same count in a step a quarter as long.

**More sub-steps break nothing.** They cost one pass of each kind, and one more rounding of each speed.

## Where the constants come from

A constant is of one of five kinds. A **limit** is a promise of the domain, tested at its edge ([The domain](#the-domain)). A **value of the method** is its author's. A **bound of rounding** follows from a float's epsilon. A **derived** value follows from other constants. An **end** stops a loop or a cost, and nothing is claimed for its value.

**The values of the method** are Catto's, as in Box2D:

- **`CONTACT_HERTZ`, 30, and `CONTACT_DAMPING`, 10**, are how stiff a contact's spring is and its damping ratio, far above 1 so that a contact never swings. `softness` cuts a spring at half the rate of the sub-steps, the most that they can follow. A stack needs a spring well under that cut, because friction and the turns of its bodies tie its contacts together: at a third of the rate, a square stack of crates swung off its place. 30 Hz is an eighth of the rate at four sub-steps of `MAX_DT`. At half the frequency, dropped bodies lay too deep and resting ones sank through their supports, and at twice the damping, dropped bodies lay too deep.
- **`MAX_RECOVERY_SPEED`, 3 m/s**, is the fastest a contact lifts a body out. A lower value only lifts it more slowly.
- **`RESTITUTION_THRESHOLD`, 1 m/s**, is the least approach that bounces.
- **`JOINT_HERTZ`, 60, and `JOINT_DAMPING`, 2**, are a joint's spring.
- **`SLEEP_SPEED`, 0.05 m/s, and `SLEEP_DELAY`, 0.5 s**. A lower speed or a longer delay only lets bodies sleep later.
- **`MAX_TURN`, a quarter of pi** ([How a body turns](#how-a-body-turns)).

**This library's own:**

- **`CORE_SIZE`, 0.75**. What it leaves out of the least part takes the sink of a thin rod on its two ends, which a check at compile time holds ([why these limits](#why-these-limits)).
- **`ALONG_SINE_SQ`, 0.5**, is 45 degrees: a capsule runs along a segment or across it.
- **`Joint::holdHertz`, 8 by default**, is a caller's setting: how stiffly a joint holds its angle.

**Derived:**

- **`MATCH_RADIUS_SQ`, (1 cm)^2**, is how far a contact may move in a step and still take the impulses of its old self. It is half the least gap between two corners of a box's face, so no corner takes those of another. A point that moves further on both bodies, as under a fast rolling ball, starts from nothing.
- **`DEEPEST_SINK`** is the sink at `MAX_ACCELERATION` ([how deep a body sinks](#how-deep-a-body-sinks)).
- **`MAX_MESH_DEPTH`, 32**: each level of a mesh's tree halves a count of triangles kept in 32 bits.

**The bounds of rounding:**

- **`BLOCK_COMPLIANCE`** is a float's epsilon: a smaller share of an impulse is lost when the impulse is kept in a float.
- **`GJK_TOLERANCE`** is eight times a float's epsilon: a corner of the difference of two boxes is rounded seven times, and its length once more.
- **`COINCIDENT_SHARE`** is the square root of a float's epsilon, and **`PARALLEL_SINE_SQ`** the epsilon itself. Two points nearer than that share, or two directions at a smaller squared sine, give no direction: its rounding would turn it by more than the share or the sine.
- **`CONTACT_TOLERANCE`** is `MAX_EXTENT` times a float's epsilon, 0.12 mm: more than the spacing of floats at `MAX_EXTENT`, 0.061 mm, which a check at compile time holds.

**The ends:**

- **`StepParams::bouncePasses`, 45 by default**, ends a bounce whose passes have not settled. It is the caller's trade of time for how much of a mixed island's bounce settles. At the default, a ball that lands at 5 m/s on six crates, at restitution 1, leaves faster than 4.7 m/s at any length of step. Most bounces end sooner ([a bounce](#a-bounce)), so a larger count costs only where they have not settled. A count from the island, one pass for each body a push has to cross, would grow with the square of a pile's size. The same end leaves part of a bounce in a contact that bounces less than the most in its island: a box of restitution 0 beside a much heavier body can leave a plank with a little speed, and more passes leave less.
- **`MAX_GJK_ITERATIONS`, 64**, ends a search that does not settle. The sweeps never reach it.
