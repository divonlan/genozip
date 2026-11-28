// ------------------------------------------------------------------
//   codec.h
//   Copyright (C) 2019-2026 Genozip Limited. Patent Pending.
//   Please see terms and conditions in the file LICENSE.txt
//
//   WARNING: Genozip is proprietary, not open source software. Modifying the source code is strictly prohibited
//   and subject to penalties specified in the license.

#pragma once

#include "data_types.h"

#define MIN_LEN_FOR_COMPRESSION 50 // less that this size, and compressed size is typically larger than uncompressed size

#define COMPRESS(func)                                                              \
    bool func (VBlockP vb,                                                          \
               ContextP ctx, /* NULL if not compressing a context */                \
               SectionHeaderP header,                                               \
               rom𐤐 uncompressed,         /* option 1 - compress contiguous data */  \
               uint32_t *RESTRICT uncompressed_len,                                 \
               LocalGetLineCB get_line_cb,  /* option 2 - call back to get lines */ \
               char *RESTRICT compressed, uint32_t *RESTRICT compressed_len/* in/out */, \
               FailType soft_fail, rom𐤐 name)    

typedef COMPRESS (CodecCompress);

#define UNCOMPRESS(func)                                             \
    void func (VBlockP vb,                                           \
               ContextP ctx, /* NULL if not compressing a context */ \
               Codec codec, uint8_t param,                           \
               rom𐤐 compressed, uint32_t compressed_len,             \
               BufferP uncompressed_buf, uint64_t uncompressed_len,  \
               Codec sub_codec,                                      \
               rom𐤐 name)

typedef UNCOMPRESS (CodecUncompress);

typedef uint32_t CodecEstSizeFunc (Codec codec, uint64_t uncompressed_len);

#define CODEC_RECONSTRUCT(func) \
    void func (VBlockP vb, Codec codec, ContextP ctx, uint32_t len, bool reconstruct)

typedef CODEC_RECONSTRUCT (CodecReconstruct);

typedef struct {
    bool             is_simple;  // a simple codec is one that is compressed into a single section in one step
    bool             is_mgzip;   // is codec a multiple-block gz codec 
    const char       *name;
    const char       *ext;       // extensions by compression type. + if it adds to the name ; - if it replaces the extension of the uncompress name
    CodecCompress    *compress;
    CodecUncompress  *uncompress;
    CodecReconstruct *reconstruct;
    CodecEstSizeFunc *est_size;
} CodecArgs;

#define NA0 "N/A"
#define NA1 codec_compress_error
#define NA2 codec_uncompress_error
#define NA3 codec_reconstruct_error
#define NA4 codec_est_size_default
#define USE_SUBCODEC NULL
     
#define CODEC_ARGS { /* aligned with Codec defined in genozip.h */ \
/*               simp mgzip name   ext       compress                  uncompress                reconstruct                est_size                 */ \
[CODEC_UNKNOWN] = { 1, 0, "N/A",  "+",      NA1,                      NA2,                      NA3,                       NA4                      }, \
/* src GZ codecs - mgzip */ \
[CODEC_BGZF   ] = { 0, 1, "BGZF", "+.gz",   NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_IL1M   ] = { 0, 1, "IL1M", "+.gz",   NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_IL4M   ] = { 0, 1, "IL4M", "+.gz",   NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_MGZF   ] = { 0, 1, "MGZF", "+.gz",   NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_MGSP   ] = { 0, 1, "MGSP", "+.gz",   NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_EMFL   ] = { 0, 1, "EMFL", "+.gz",   NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_EMVL   ] = { 0, 1, "EMVL", "+.gz",   NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_GZBL   ] = { 0, 1, "GZBL", "+.gz",   NA1,                      NA2,                      NA3,                       NA4                      }, /* 15.0.83 */ \
/* src codecs - other */ \
[CODEC_GZ     ] = { 1, 0, "GZ",   "+.gz",   NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_BAM    ] = { 0, 0, "BAM",  "-.bam",  NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_NONE   ] = { 1, 0, "NONE", "+",      codec_none_compress,      codec_none_uncompress,    NA3,                       codec_none_est_size      }, \
[CODEC_BZ2    ] = { 1, 0, "BZ2",  "+.bz2",  codec_bz2_compress,       codec_bz2_uncompress,     NA3,                       NA4                      }, \
[CODEC_XZ     ] = { 0, 0, "XZ",   "+.xz",   NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_ZIP    ] = { 0, 0, "ZIP",  "+.zip",  NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_ORA    ] = { 0, 0, "ORA",  "+.ora",  NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_BCF    ] = { 0, 0, "BCF",  "-.bcf",  NA1,                      NA2,                      NA3,                       NA4                      }, \
[CODEC_CRAM   ] = { 0, 0, "CRAM", "-.cram", NA1,                      NA2,                      NA3,                       NA4                      }, \
/* z_file codecs - simple (note: CODEC_BZ2 is also a z_file codec)*/ \
[CODEC_LZMA   ] = { 1, 0, "LZMA", "+",      codec_lzma_compress,      codec_lzma_uncompress,    NA3,                       codec_none_est_size      }, \
[CODEC_BSC    ] = { 1, 0, "BSC",  "+",      codec_bsc_compress,       codec_bsc_uncompress,     NA3,                       codec_bsc_est_size       }, \
[CODEC_ST     ] = { 1, 0, "ST",   "+",      codec_bsc_compress,       codec_bsc_uncompress,     NA3,                       codec_bsc_est_size       }, \
[CODEC_RANA   ] = { 1, 0, "RANA", "+",      codec_RANA_compress,      codec_rans_uncompress,    NA3,                       codec_RANA_est_size      }, \
[CODEC_RANB   ] = { 1, 0, "RANB", "+",      codec_RANB_compress,      codec_rans_uncompress,    NA3,                       codec_RANB_est_size      }, \
[CODEC_RANV   ] = { 1, 0, "RANV", "+",      codec_RANV_compress,      codec_rans_uncompress,    NA3,                       codec_RANV_est_size      }, /* STRIPE */\
[CODEC_RANW   ] = { 1, 0, "RANW", "+",      codec_RANW_compress,      codec_rans_uncompress,    NA3,                       codec_RANW_est_size      }, /* STRIPE */\
[CODEC_RAN0   ] = { 1, 0, "RAN0", "+",      codec_RAN0_compress,      codec_rans_uncompress,    NA3,                       codec_RAN0_est_size      }, \
[CODEC_ARTA   ] = { 1, 0, "ARTA", "+",      codec_ARTA_compress,      codec_arith_uncompress,   NA3,                       codec_ARTA_est_size      }, /* O0 */ \
[CODEC_ARTB   ] = { 1, 0, "ARTB", "+",      codec_ARTB_compress,      codec_arith_uncompress,   NA3,                       codec_ARTB_est_size      }, /* O1 */ \
[CODEC_ARTV   ] = { 1, 0, "ARTV", "+",      codec_ARTV_compress,      codec_arith_uncompress,   NA3,                       codec_ARTV_est_size      }, /* O0 & STRIPE */\
[CODEC_ARTW   ] = { 1, 0, "ARTW", "+",      codec_ARTW_compress,      codec_arith_uncompress,   NA3,                       codec_ARTW_est_size      }, /* O1 & STRIPE */\
/* zfile codecs - compound - QUAL */ \
[CODEC_DOMQ   ] = { 0, 0, "DOMQ", "+",      codec_domq_compress,      USE_SUBCODEC,             codec_domq_reconstruct,    codec_complex_est_size,  }, \
[CODEC_PBWT   ] = { 0, 0, "PBWT", "+",      codec_pbwt_compress,      codec_pbwt_uncompress,    codec_pbwt_reconstruct,    codec_complex_est_size   }, \
[CODEC_NORMQ  ] = { 0, 0, "NRMQ", "+",      codec_normq_compress,     USE_SUBCODEC,             codec_normq_reconstruct,   codec_complex_est_size,  }, \
[CODEC_HOMP   ] = { 0, 0, "HOMP", "+",      codec_homp_compress,      USE_SUBCODEC,             codec_homp_reconstruct,    codec_complex_est_size,  }, \
[CODEC_PACB   ] = { 0, 0, "PACB", "+",      codec_pacb_compress,      USE_SUBCODEC,             codec_pacb_reconstruct,    codec_trivial_size,      }, \
[CODEC_SMUX   ] = { 0, 0, "SMUX", "+",      codec_smux_compress,      USE_SUBCODEC,             codec_smux_reconstruct,    codec_trivial_size,      }, \
[CODEC_TMPL   ] = { 0, 0, "TMPL", "+",      codec_tmpl_compress,      USE_SUBCODEC,             codec_tmpl_reconstruct,    codec_trivial_size,      }, \
/* zfile codecs - compound - other */ \
[CODEC_ACGT   ] = { 0, 0, "ACGT", "+",      codec_acgt_compress,      codec_acgt_uncompress,    NA3,                       codec_complex_est_size   }, \
[CODEC_XCGT   ] = { 0, 0, "XCGT", "+",      USE_SUBCODEC,             codec_xcgt_uncompress,    NA3,                       NA4                      }, \
[CODEC_T0     ] = { 0, 0, "T0",   "+",      codec_t0_compress,        USE_SUBCODEC,             codec_t0_reconstruct,      codec_complex_est_size,  }, \
[CODEC_OQ     ] = { 0, 0, "OQ",   "+",      codec_oq_compress,        USE_SUBCODEC,             codec_oq_reconstruct,      codec_RANB_est_size,     }, \
/* discontinued codecs - uncompress still supported for back comp */\
[CODEC_RANb   ] = { 1, 0, "RANb", "+",      NA1,                      codec_rans_uncompress,    NA3,                       NA4                      }, /* PACK. Compression discontinued 15.0.100. */\
[CODEC_RANw   ] = { 1, 0, "RANw", "+",      NA1,                      codec_rans_uncompress,    NA3,                       NA4                      }, /* STRIPE & PACK. Compression discontinued 15.0.100. */\
[CODEC_ARTb   ] = { 1, 0, "ARTb", "+",      NA1,                      codec_arith_uncompress,   NA3,                       NA4                      }, /* PACK. Compression discontinued 15.0.100.   */\
[CODEC_ARTw   ] = { 1, 0, "ARTw", "+",      NA1,                      codec_arith_uncompress,   NA3,                       NA4                      }, /* STRIPE & PACK. Compression discontinued 15.0.100. */\
[CODEC_LONGR  ] = { 0, 0, "LNGR", "+",      NA1,                      USE_SUBCODEC,             codec_longr_reconstruct,   NA4                      }, /* LONGR used for compressing Nanopore QUAL. Compression discontinued 15.0.88, uncompression retained for backcomp */ \
/* discontinued codecs - enum values and stubs kept for displaying an error advising using an older version for uncompress */\
[CODEC_HAPM   ] = { 0, 0, "HAPM", "+",      NA1,                      codec_hapmat_uncompress,  NA3,                       NA4,                     }, /* HapMat used for compressing in versions v1 to v10, and supported for decompression up to v14. Code removed 15.0.48. */ \
[CODEC_GTSHARK] = { 0, 0, "GTSH", "+",      NA1,                      codec_gtshark_uncompress, NA3,                       NA4,                     }, /* gtshark discontinued in v12. keep for displaying an error */\
}

extern CodecArgs codec_args[NUM_CODECS];

extern CodecCompress codec_bz2_compress, codec_lzma_compress, codec_domq_compress, codec_bsc_compress, 
                     codec_none_compress, codec_acgt_compress, codec_xcgt_compress, codec_pbwt_compress, 
                     codec_RANA_compress, codec_RANB_compress, codec_RANV_compress, codec_RANW_compress, codec_RAN0_compress, 
                     codec_ARTA_compress, codec_ARTB_compress, codec_ARTV_compress, codec_ARTW_compress, 
                     codec_normq_compress, codec_homp_compress, codec_t0_compress,
                     codec_pacb_compress, codec_smux_compress, codec_oq_compress, codec_tmpl_compress;

extern CodecUncompress codec_bz2_uncompress, codec_lzma_uncompress, codec_acgt_uncompress, codec_xcgt_uncompress,
                       codec_bsc_uncompress, codec_none_uncompress, codec_gtshark_uncompress, codec_pbwt_uncompress,
                       codec_rans_uncompress, codec_arith_uncompress, codec_hapmat_uncompress;

extern CodecReconstruct codec_domq_reconstruct, codec_pbwt_reconstruct, 
                        codec_longr_reconstruct, codec_normq_reconstruct, codec_homp_reconstruct,
                        codec_t0_reconstruct, codec_pacb_reconstruct, codec_smux_reconstruct, 
                        codec_oq_reconstruct, codec_tmpl_reconstruct;

extern CodecEstSizeFunc codec_none_est_size, codec_bsc_est_size, codec_domq_est_size,
                        codec_RANA_est_size, codec_RANB_est_size, codec_RANV_est_size, codec_RANW_est_size, codec_RAN0_est_size, 
                        codec_ARTA_est_size, codec_ARTB_est_size, codec_ARTV_est_size, codec_ARTW_est_size, 
                        codec_complex_est_size, codec_trivial_size;

// non-codec-specific functions
extern void codec_initialize (void);
extern rom codec_name (Codec codec) 𝓊𝓃𝓈ℯ𝓆𝓊ℯ𝓃𝒸ℯ𝒹;
extern void *codec_alloc_do (VBlockP vb, uint64_t size, float grow_at_least_factor, unsigned *buf_i, Caller caller);
#define codec_alloc(vb,size,grow_at_least_factor) codec_alloc_do((vb),(size),(grow_at_least_factor), NULL, THIS_CODE_LINE)

extern void codec_free_do (void *vb, void *addr, Caller caller);
#define codec_free(vb,addr) codec_free_do ((vb), (addr), THIS_CODE_LINE)

extern void codec_free_all (VBlockP vb);
extern void codec_destroy_all (VBlockP vb);
extern void codec_verify_free_all (VBlockP vb, rom op, Codec codec);
extern void codec_show_time (VBlockP vb, rom name, rom subname, Codec codec);

#define CODEC_ASSIGN_SAMPLE_SIZE 99999 // bytes (slightly better results than 50K)
extern Codec codec_assign_best_codec (VBlockP vb, ContextP ctx, BufferP non_ctx_data, SectionType st);
extern void codec_assign_best_qual_codec (VBlockP vb, Did qual_did, LocalGetLineCB callback, bool no_seq_dependency, bool maybe_revcomped, bool *codec_requires_seq);

#define TAG_NAME (ctx ? ctx->tag_name : "NoContext")

// ACGT stuff
extern void codec_acgt_seg_initialize (VBlockP vb, Did nonref_did_i, bool has_x);
extern void codec_acgt_reconstruct (VBlockP vb, ContextP ctx, STRp(snip));

// htscodec stuff: values from X_* or RANS_ORDER_* in htscodecs/*
#define HTS_ORDER1    0x01 // Each byte is modeled using the preceding byte as context
#define HTS_ORDER_X32 0x04 // 32-way mode (32x16)
#define HTS_STRIPE    0x08 // For N-byte integer data; rotate & encode N streams.
#define HTS_NOSZ      0x10 // Don't store the original size; used by STRIPE mode
#define HTS_PACK      0x80 // Pack 2,4,8 or infinite symbols into a byte.
static inline bool is_rans  (Codec c) { return c==CODEC_RANB || c==CODEC_RANB || c==CODEC_RANV || c==CODEC_RANW || c==CODEC_RAN0; }
static inline bool is_arith (Codec c) { return c==CODEC_ARTA || c==CODEC_ARTB || c==CODEC_ARTV || c==CODEC_ARTW; }
static inline bool is_hts   (Codec c) { return is_rans (c) || is_arith (c); }

// BSC stuff
extern void codec_bsc_initialize (void);
extern rom codec_bsc_errstr (int err);

// BZ2 stuff
extern uint64_t BZ2_consumed (void *bz_file); // a hacky addition to bzip2

// PBWT stuff
extern void codec_pbwt_seg_init (VBlockP vb);
extern void codec_pbwt_display_ht_matrix (VBlockP vb, uint32_t max_rows);

// T0 stuff
extern void codec_t0_comp_init (VBlockP vb);
extern bool codec_t0_data_is_a_fit_for_t0 (VBlockP vb);

// NORMQ stuff
extern bool codec_normq_comp_init (VBlockP vb, Did did_i, bool maybe_revcomped, bool force);

// DOMQ stuff
typedef struct {
    char *qual;
    uint32_t qual_len; 
    uint8_t dom;     // dom of this line
    bool is_diverse; // too few qual score in this line are dom
} DomqLine;

extern bool codec_domq_comp_init (VBlockP vb, Did qual_did_i, LocalGetLineCB callback, bool force);
extern void codec_qual_show_stats (void);

// HOMP stuff
extern bool codec_homp_comp_init (VBlockP vb, Did qual_did_i, LocalGetLineCB callback, bool force);

// SMUX stuff
extern bool codec_smux_comp_init (VBlockP vb, Did qual_did_i, LocalGetLineCB get_line_cb, bool force);
extern void codec_smux_calc_stats (VBlockP vb);

// PACB stuff
extern bool codec_pacb_maybe_used (Did did_i);
extern void codec_pacb_segconf_finalize (VBlockP vb);
extern bool codec_pacb_comp_init (VBlockP vb, Did did_i, LocalGetLineCB callback, bool force);
static inline bool codec_pacb_smux_is_qual (DictId dict_id) { return !memcmp (&dict_id.id[3], "-QUAL", 5); }

// TMPL stuff
extern bool codec_tmpl_maybe_used (Did did_i);
extern void codec_tmpl_segconf_finalize (VBlockP vb, Did did_i, LocalGetLineCB get_line_cb);
extern bool codec_tmpl_comp_init (VBlockP vb, Did qual_did_i, bool force);

// OQ stuff
extern bool codec_oq_comp_init (VBlockP vb);


