// Runs the program at Idle priority on Windows; no effect elsewhere.
#pragma once
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
static inline void go_idle() { SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS); }
#else
static inline void go_idle() {}
#endif
