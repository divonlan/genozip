// ------------------------------------------------------------------
//   pointeר.h
//   Copyright (C) 2026-2026 Genozip Limited. Patent Pending.
//   Please see terms and conditions in the file LICENSE.txt
//
//   WARNING: Genozip is proprietary, not open source software. Modifying the source code is strictly prohibited
//   and subject to penalties specified in the license.

#pragma once

#include <stdint.h>
#include <stdio.h>

// don't #include ANY genozip files here!

// separate header file it can be included in the 3rd party library, where inclusion
// of the whole genozip.h would cause conflicts.

// Relative strings - marked with ר (Hebrew R): static strings (e.g. in .rodata)

typedef int32_t Pointeר;          // a pointer into the static area (instructions, static data) exressed as delta vs ANCHOR - 32b instead of 64b
extern const char *ANCHOR; // base address, relative to which other strings are expressed
extern void to_see_string_print__ANCHOR_plus_ר (void);

// ר is only safe with static strings (string literals or pointers to static memory), bc Pointeר is only int32_t. 
// for string literals, it will evaluate to a constant by the compiler+linker
#define ר(static_string) ((Pointeר)((uintptr_t)(void *)static_string - (uintptr_t)(void *)ANCHOR)) // static strings only!

#define unר(strר) ((rom)((int64_t)(strר) + (int64_t)ANCHOR))

typedef struct Caller {
    uint32_t funcר     : 20; // empirically: __FUNCTION__ in any function: (__FUNCTION__ - ANCHOR) ∈ [0, 600 KB]
    uint32_t code_line : 12; // up to 4095
} Caller;

#define CALLERff(caller) unר((caller).funcר), (caller).code_line /* for printf arguments */
#define CALLERf CALLERff(caller)

#ifdef DEBUG
#define 𝒹ℯ𝒷𝓊ℊ(x) x
#else
#define 𝒹ℯ𝒷𝓊ℊ(x) 
#endif

// DEBUG: verifies that __FUNCTION__ - ANCHOR < 1 MB 
#define THIS_CODE_LINE ({ \
    [[noreturn]] extern void error_exit (bool show_stack, bool is_error); \
    𝒹ℯ𝒷𝓊ℊ (if (ר(__FUNCTION__) < 0 || ר(__FUNCTION__) >= (1 << 20)) { fprintf (stderr, "❌ %s:%u: THIS_CODE_LINE: ר(%s)=%d ∉ [0, 1 MB)\n", __FUNCTION__, __LINE__, __FUNCTION__, ר(__FUNCTION__)); error_exit (false, true); }); \
    ((Caller){ .funcר = ר(__FUNCTION__), .code_line = __LINE__}); \
})
