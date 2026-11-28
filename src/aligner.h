// ------------------------------------------------------------------
//   aligner.h
//   Copyright (C) 2020-2026 Genozip Limited. Patent Pending.
//   Please see terms and conditions in the file LICENSE.txt
//
//   WARNING: Genozip is proprietary, not open source software. Modifying the source code is strictly prohibited
//   and subject to penalties specified in the license.

#pragma once

#include "genozip.h"

// note: pointers are restricted if vb is restricted
#define declare_seq_contexts ContextP           \
    𝓊𝓃𝓊𝓈ℯ𝒹 bitmap_ctx    = CTX(SAM_SQBITMAP),   \
    𝓊𝓃𝓊𝓈ℯ𝒹 nonref_ctx    = CTX(SAM_NONREF),     \
    𝓊𝓃𝓊𝓈ℯ𝒹 gpos_ctx      = CTX(SAM_GPOS),       \
    𝓊𝓃𝓊𝓈ℯ𝒹 gpos_Δ_ctx    = CTX(SAM_GPOS_DELTA), \
    𝓊𝓃𝓊𝓈ℯ𝒹 gpos_r2_ctx   = CTX(SAM_GPOS_R2),    \
    𝓊𝓃𝓊𝓈ℯ𝒹 gpos_gap_ctx  = CTX(SAM_GPOS_GAP),   \
    𝓊𝓃𝓊𝓈ℯ𝒹 junction_ctx  = CTX(SAM_JUNCTION),   \
    𝓊𝓃𝓊𝓈ℯ𝒹 strand_ctx    = CTX(SAM_STRAND),     \
    𝓊𝓃𝓊𝓈ℯ𝒹 strand_r2_ctx = CTX(SAM_STRAND_R2),  \
    𝓊𝓃𝓊𝓈ℯ𝒹 seqmis_ctx    = CTX(SAM_SEQMIS_A),   \
    𝓊𝓃𝓊𝓈ℯ𝒹 seqins_ctx    = CTX(SAM_SEQINS_A)

typedef enum { MAPPING_NO_MAPPING, MAPPING_ALIGNED, MAPPING_SPLICED, MAPPING_PERFECT, MAPPING_PERFECT_SPLICED } MappingType;

extern MappingType aligner_seg_seq (VBlockP vb, STRp(seq), bool am_i_R2, PosType64 gpos_R1, bool is_forward_R1);
extern void aligner_seg_gpos_and_fwd (VBlockP vb, uint32_t seq_len, PosType64 gpos, PosType64 gpos2, bool is_forward, uint32_t junction, bool am_i_R2, PosType64 gpos_R1, bool is_forward_R1, PosType64𐤐 G1);

typedef packed_enum { NOT_SPLICED, SPLICE_SEG_1, SPLICE_SEG_2 } SpliceStatus;
extern void aligner_reconstruct_seq (VBlockP vb, uint32_t seq_len, bool am_i_R2, SpliceStatus splice_status, bool is_perfect_alignment, ReconType reconstruct, int mismatches_len, char *mismatch_base, uint32_t *mismatch_offset, uint32_t *num_mismatches);
extern void aligner_piz_recon_gpos_fwd_prefetch_genome (VBlockP vb, bool am_i_R2, bool spliced_2nd_segment);
