#pragma once

// The library's Tracy zones, for its own sources only. The consumer turns them on by building with VKM_PHYSICS_PROFILER, which links TracyClient.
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

// __LINE__ gives each zone's variable a name of its own, so one block can hold several.
#define VKM_PHYSICS_CONCAT_(a, b) a##b
#define VKM_PHYSICS_CONCAT(a, b)  VKM_PHYSICS_CONCAT_(a, b)

#define VKM_PHYSICS_ZONE(name_literal) \
    ZoneNamedN(VKM_PHYSICS_CONCAT(vkmPhysicsZone_, __LINE__), name_literal, true)
#define VKM_PHYSICS_PLOT(name_literal, value) TracyPlot(name_literal, value)

#else

// A sizeof never runs its argument, and a value that exists only to be plotted still counts as used.
#define VKM_PHYSICS_ZONE(name_literal)        ((void)sizeof(name_literal))
#define VKM_PHYSICS_PLOT(name_literal, value) ((void)sizeof(name_literal), (void)sizeof(value))

#endif
