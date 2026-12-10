#pragma once

// The library's Tracy zones, for its own sources only. On when its consumer builds it with VKM_PHYSICS_PROFILER, which links TracyClient; off, each is a free no-op.
//
//   VKM_PHYSICS_ZONE("Physics/Solve");        // a string literal
//   VKM_PHYSICS_PLOT("Physics/Bodies", count);  // a numeric series

#ifndef VKM_PHYSICS_PROFILER
    #define VKM_PHYSICS_PROFILER 0
#endif

#if VKM_PHYSICS_PROFILER

// Tracy calls vsnprintf without including <cstdio>.
#include <cstdio>

#include <tracy/Tracy.hpp>

// __LINE__ keeps zone variable names unique, so several zones in one block don't collide.
#define VKM_PHYSICS_CONCAT_(a, b) a##b
#define VKM_PHYSICS_CONCAT(a, b)  VKM_PHYSICS_CONCAT_(a, b)

#define VKM_PHYSICS_ZONE(name_literal) \
    ZoneNamedN(VKM_PHYSICS_CONCAT(vkmPhysicsZone_, __LINE__), name_literal, true)
#define VKM_PHYSICS_PLOT(name_literal, value) TracyPlot(name_literal, value)

#else

// Arguments go into an unevaluated sizeof rather than dropped, so a value that exists only to be plotted raises no unused-variable warning.
#define VKM_PHYSICS_ZONE(name_literal)        ((void)sizeof(name_literal))
#define VKM_PHYSICS_PLOT(name_literal, value) ((void)sizeof(name_literal), (void)sizeof(value))

#endif
