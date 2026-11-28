// ------------------------------------------------------------------
//   reference.h
//   Copyright (C) 2019-2026 Genozip Limited. Patent Pending.
//   Please see terms and conditions in the file LICENSE.txt
//
//   WARNING: Genozip is proprietary, not open source software. Modifying the source code is strictly prohibited
//   and subject to penalties specified in the license.

#pragma once

#include "genozip.h"
#include "buffer.h"
#include "digest.h"
#include "bits.h"
#include "flags.h"
#include "sections.h"
#include "mutex.h"

#pragma GENDICT_PREFIX REF
#pragma GENDICT REF_CONTIG=DTYPE_FIELD=CONTIG 

#define _SHOW_CACHE "⚡ "

// reference sequences - 
// Thread safety: "ref" is set atomically as the last set in initialization. If its set, then it is correct and will never change. If it appears to be
// not set yet, it is necesarry to lock the mutex and test again, and initialize if still not set.

typedef struct Range {
    Bits ref;           // actual reference data - 2-bit array
    Bits is_set;        // a 1-bit array - SEG: a pos is set if seg set this reference PIZ: is set if SEC_REF_IS_SET said so
    int64_t num_set;    // used by ref_prepare_range_for_compress: number of set bits in in_set
    STR (chrom_name);
    WordIndex chrom;    // index to the contig of the in the CHROM of the file from which this reference was loaded.
    uint32_t range_id;  // index of range within Buffer ranges
    uint32_t range_i;   // range ordinal number within contig
    PosType64 first_pos, last_pos;  // the range that includes all loci (note: in ZIP-INTERNAL it might include unset loci too)
    PosType64 gpos;     // position of this range in the "global position". note: Contigs in reference files have a gpos which is a multiple of 64 (see ref_make_prepare_ranges_for_compress)
} Range;

#define ref_size(r) ((r) ? ((r)->last_pos - (r)->first_pos + 1) : 0)

// locks
typedef struct { int32_t first_mutex, last_mutex, first_mutex_rr, last_mutex_rr; } RefLock;
#define REFLOCK_NONE ((RefLock){-1,-1,-1,-1})

extern RefLock ref_lock (PosType64 gpos_start, uint32_t seq_len);
extern RangeP ref_seg_get_range (VBlockP vb, WordIndex chrom, STRp(chrom_name), PosType64 pos, uint32_t ref_consumed, WordIndex ref_index, RefLock *lock);
extern void ref_unlock (RefLock *lock);

// replace range if POS has moved to next rage
extern RangeP ref_seg_renew_locked_range_do (VBlockP vb, RangeP range, PosType64 pos, PosType64 seq_len, RefLock *lock);
static inline RangeP ref_seg_renew_locked_range (VBlockP vb, RangeP range, PosType64 pos, PosType64 seq_len, RefLock *lock)
{
    return (!range || range->last_pos < pos) ? ref_seg_renew_locked_range_do (vb, range, pos, seq_len, lock) : range/*same range*/;
}

typedef enum { RT_NONE,     // value of ranges.param if ranges is unallocated
               RT_MAKE_REF, // used in --make-ref one range per vb of fasta reference file - ranges in order of the fasta file
               RT_DENOVO,   // used in SAM with REF_INTERNAL 
               RT_LOADED    // one Range per chrom (contig), overlayed on genome
             } RangesType;
              
typedef enum { REF_ACCESS_RANDOM, REF_ACCESS_SEQUENTIAL } ReferenceAccessMode;

extern void ref_initialize_ranges (RangesType type);
extern void ref_finalize (bool also_free_filename);
extern void ref_load_external_reference (ContextP chrom_ctx);
extern bool ref_load_stored_reference (void);
extern bool ref_is_loaded (void);
extern bool ref_is_external_loaded (void);
extern void ref_set_reference (rom filename, ReferenceType ref_type, bool is_explicit);
extern void ref_set_ref_file_info (Digest genome_digest, DigestAlg alg, rom fasta_name, Version genozip_version);
extern void ref_unload_reference (void);
extern void ref_destroy_reference (void);
extern void ref_set_access_mode (ReferenceAccessMode genome_mode, ReferenceAccessMode refhash_mode);
extern void ref_destroy_genome (void);
extern ConstRangeP ref_piz_get_range (VBlockP vb, FailType soft_fail);
extern RangeP ref_get_range_by_ref_index (VBlockP vb, WordIndex ref_contig_index);
extern void ref_generate_reverse_complement_genome (void);
extern rom ref_get_filename (void);
extern rom ref_get_fasta_name (void);
extern Version ref_get_genozip_ver (void);
extern BufferP ref_get_stored_ra (void);
extern Digest ref_get_genome_digest (void);
extern void ref_get_genome (const Bits **genome, PosType64 *genome_nbases);
extern BitsP ref_get_genome_is_set (void);
extern uint64_t ref_get_max_gpos (void);
extern void ref_get_is_set_bytemap (VBlockP vb, PosType64 gpos, uint32_t num_bases, bool rev_comp, BufferP is_set, rom buf_name);
extern void ref_set_genome_is_used (PosType64 gpos, uint32_t len);
extern DigestAlg ref_get_genome_digest_alg (void);
extern rom ref_get_textual_seq (VBlockP vb, PosType64 gpos, STRc𐤐(ref), bool revcomp);
extern Digest reference_re_digest_genome (DigestAlg alg, bool full_genome_digest);

// ZIPping a reference
extern void ref_compress_ref (void);

// make-reference stuff
extern bool is_ref (STRp(data), bool *need_more);
extern void ref_make_ref_init (void);
extern void ref_make_seg_initialize (VBlockP vb);
extern bool ref_make_seg_is_big (ConstVBlockP vb, DictId dict_id, DictId st_dict_id);
extern void ref_consume_ref_fasta_global_area (void);
extern void ref_make_create_range (VBlockP vb);
extern void ref_make_after_compute (VBlockP vb);
extern ConstBufferP ref_make_get_contig_metadata (void);
extern void ref_make_genozip_header (SectionHeaderGenozipHeaderP header);
extern void ref_make_finalize (bool unused);
extern rom ref_fasta_to_ref (FileP file);
extern void ref_download_eval_ref (rom dt_name);
extern void ref_make_prepare_one_range_for_dispatch (VBlockP vb);

// contigs stuff
extern void ref_contigs_populate_aligned_chroms (void);
extern WordIndex ref_contigs_get_by_name (STRp(chrom_name), bool alt_ok, FailType soft_fail);
extern void ref_contigs_verify_same_contig_as_ref (rom cram_filename, STRp(chrom_name), PosType64 hdr_LN);
extern WordIndex ref_contigs_get_matching (STRp(txt_chrom), STRp(*ref_contig), bool strictly_alt, bool *is_alt, int32_t *chrom_name_growth);
extern rom ref_contigs_get_name (WordIndex ref_index, unsigned *contig_name_len);
extern ContigPkgP ref_get_ctgs (void);
extern uint32_t ref_num_contigs (void);
extern PosType64 ref_contigs_get_contig_length (WordIndex ref_contig_index, STRp(chrom_name), bool enforce);
extern WordIndex ref_contigs_ref_chrom_from_header_chrom (STRp(chrom_name), PosType64 *hdr_LN);
extern void ref_contigs_load_contigs (void);

extern uint32_t ref_contigs_get_num_contigs (void);
extern PosType64 ref_contigs_get_genome_nbases (void);

extern WordIndex ref_contig_get_by_gpos (PosType64 gpos, int32_t seq_len, PosType32 *pos, bool next_contig_if_in_gap);

// cache stuff
extern bool ref_cache_is_cached  (void);
extern bool ref_cache_is_populating (void);
extern void ref_cache_remove_do (bool cache_exists, bool verbose);
extern void ref_cache_remove (void);
typedef enum { REF_CACHE_REMOVE_ALL, REF_CACHE_REMOVE_DORMANT } RefCacheRemoveType;
extern void ref_cache_remove_all (RefCacheRemoveType rm_type);
extern void ref_cache_detach (void);
[[noreturn]] extern void ref_cache_hold (rom handle_str);
extern void ref_cache_ls (void);

// encoding of A,C,G,T to 0-3 - everything else in is 4
𝓊𝓃𝓈ℯ𝓆𝓊ℯ𝓃𝒸ℯ𝒹 static inline uint32_t nuke_encode (char c) { 
    return _nuke_encode[(uint8_t)c]; // note: L1 memory lookup (1-4 cycles) is much faster than conditional moves
}

𝓊𝓃𝓈ℯ𝓆𝓊ℯ𝓃𝒸ℯ𝒹 static inline uint32_t nuke_encode_comp (char c) { 
    extern const uint8_t _nuke_encode_comp[256];
    return _nuke_encode_comp[(uint8_t)c]; 
}

// encoding of A,C,G,T to 0-3, encodes IUPACs to one of their bases 0-3, and everything else to 0
𝓊𝓃𝓈ℯ𝓆𝓊ℯ𝓃𝒸ℯ𝒹 static inline uint32_t acgt_encode (char c) { 
    extern const uint8_t _acgt_encode[256];
    return _acgt_encode[(uint8_t)c]; 
}

𝓊𝓃𝓈ℯ𝓆𝓊ℯ𝓃𝒸ℯ𝒹 static inline uint32_t acgt_encode_comp (char c) { 
    extern const uint8_t _acgt_encode_comp[256];
    return _acgt_encode_comp[(uint8_t)c]; 
}

// note that the following work on idx and not pos! (idx is the index within the range)
static inline void ref_set_nucleotide (RangeP range, uint32_t idx, uint8_t value) 
    { bits_assign2 (&range->ref, idx*2, acgt_encode (value)); }

static inline bool ref_is_nucleotide_set (ConstRangeP range, uint32_t idx) { return (bool)bits_get (&range->is_set, idx); }

static inline bool ref_is_idx_in_range (ConstRangeP range, uint32_t idx) { return idx < range->ref.nbits / 2; }

#define decl_acgt_decode const char acgt_decoder[4] = { 'A', 'C', 'G', 'T' } /* its fastest when decoder is an automatic variable */
#define acgt_decode(x) acgt_decoder[x]
#define base_by_idx(bits, idx) acgt_decode(bits_get2 ((bits), (idx) * 2))
#define ref_base_by_idx(range, idx) base_by_idx (&(range)->ref, (idx))
#define ref_base_by_pos(range, pos) ref_base_by_idx ((range), (pos) - (range)->first_pos)

static inline void ref_assert_nucleotide_available (ConstRangeP range, PosType64 pos) {
    bool available;
    switch (flag.reference) {
        case REF_STORED   : available = ref_is_nucleotide_set (range, pos); break;
        default           : available = IN_RANGX (pos, range->first_pos, range->last_pos); break;
    }
    ASSERT (available, "reference is not set: chrom=%.*s pos=%"PRId64, (range)->chrom_name_len, (range)->chrom_name, (pos));
}

#define REF(idx)  ref_base_by_idx (range, (idx))
#define REFp(pos) ref_base_by_pos (range, (pos))

// round-robin around range
#define RR_IDX(idx) ( ((idx) > range_len) ? ((idx) - range_len) \
                    : ((idx) < 0)         ? ((idx) + range_len) \
                    :                        (idx)) // faster than mod (hopefully)

extern void ref_verify_organism (VBlockP vb);

// display
extern StrText1K ref_display_range (ConstRangeP r);
extern void ref_display_all_ranges (void);
extern void ref_print_bases_region (FILE *file, ConstBitsP bits, ConstBitsP is_set, PosType64 first_pos, uint64_t start_base, uint64_t num_of_bases, bool is_forward);
extern void ref_print_subrange (rom msg, ConstRangeP r, PosType64 start_pos, PosType64 end_pos, FILE *file);
extern void ref_print_is_set (ConstRangeP r, PosType64 around_pos, FILE *file);
extern char *ref_dis_subrange (ConstRangeP r, PosType64 start_pos, PosType64 len, char *seq, bool revcomp);
extern void ref_display_ref (void);
extern bool ref_buf_locate (void *dummy, ConstBufferP buf);

// globals
extern Serializer make_ref_merge_serializer;
extern const PosType64 *p_genome_nbases;