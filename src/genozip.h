// ------------------------------------------------------------------
//   genozip.h
//   Copyright (C) 2019-2026 Genozip Limited. Patent Pending.
//   Please see terms and conditions in the file LICENSE.txt
//
//   WARNING: Genozip is proprietary, not open source software. Modifying the source code is strictly prohibited
//   and subject to penalties specified in the license.

#pragma once
#define _FILE_OFFSET_BITS 64
#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>
#include <unistd.h> 
#include <string.h> // must be after inttypes
#include <stdnoreturn.h>
#include <stdalign.h>
#include <stdbool.h>

#include "website.h"
#include "pointer_rel.h"

#pragma GCC diagnostic ignored "-Wunknown-pragmas"    // needed for our #pragma GENDICT
#ifdef __clang__ 
#pragma GCC diagnostic ignored "-Wmicrosoft-anon-tag" // a clang warning
#endif


#ifdef DEBUG
#define 𝒹ℯ𝒷𝓊ℊ(x) x
#define X𝒹ℯ𝒷𝓊ℊ(x)
#else
#define 𝒹ℯ𝒷𝓊ℊ(x) 
#define X𝒹ℯ𝒷𝓊ℊ(x) x
#endif

#define 𝓊𝓃𝓈ℯ𝓆𝓊ℯ𝓃𝒸ℯ𝒹  __attribute__((const)) // math-like function: result depends solely on scalar parameters. does not access global variables, does not de-reference pointers (for reading or writing)
#define 𝓇ℯ𝓅𝓇ℴ𝒹𝓊𝒸𝒾𝒷𝓁ℯ __attribute__((pure))  // like 𝓊𝓃𝓈ℯ𝓆𝓊ℯ𝓃𝒸ℯ𝒹 but can depend on dereferencing pointer parameters. cannot call sprintf, cannot modify pointed data.
#define 𝓊𝓃𝓊𝓈ℯ𝒹 __attribute__((unused))


// OS and CPU macros
#ifdef _WIN32 // Windows-only code (greek letters than visually resemble "win")
#define 𝓌𝒾𝓃(x) x /* note: to cancel highlighting: Ctrl-, Unicode Highlight */
#define X𝓌𝒾𝓃(x) // NOT Windows
#else
#define 𝓌𝒾𝓃(x) 
#define X𝓌𝒾𝓃(x) x 
#endif

#ifdef __linux__
#define ℓ𝒾𝓃𝓊𝓍(x) x
#define Xℓ𝒾𝓃𝓊𝓍(x)
#else
#define ℓ𝒾𝓃𝓊𝓍(x)
#define Xℓ𝒾𝓃𝓊𝓍(x) x
#endif

#ifdef __APPLE__
#define 𝓂𝒶𝒸(x) x
#else
#define 𝓂𝒶𝒸(x)
#endif

#ifdef __x86_64__
#define χ64(x) x
#else
#define χ64(x)
#endif

#ifdef __AVX2__
#define 𝓐𝓥𝓧𝟤(x) x
#else
#define 𝓐𝓥𝓧𝟤(x)
#endif

// endianness
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__ // defined by gcc / clang
#ifndef __LITTLE_ENDIAN__
#define __LITTLE_ENDIAN__
#endif
#define ℬ𝒾ℊℰ(x)
#define ℒ𝒾𝓉ℰ(x) x
#elif __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
#ifndef __BIG_ENDIAN__
#define __BIG_ENDIAN__
#endif
#define ℬ𝒾ℊℰ(x) x
#define ℒ𝒾𝓉ℰ(x) 
#else
#error  "Neither __BIG_ENDIAN__ nor __LITTLE_ENDIAN__ is defined "
#endif    

// switch Big_Endian ⇔ Native
#define BGEN16(x)  ℬ𝒾ℊℰ(x)  ℒ𝒾𝓉ℰ(__builtin_bswap16(x))       
#define BGEN24(x)  ℬ𝒾ℊℰ(x)  ℒ𝒾𝓉ℰ(__builtin_bswap32(x) >> 8)  
#define BGEN32(x)  ℬ𝒾ℊℰ(x)  ℒ𝒾𝓉ℰ(__builtin_bswap32(x))        
#define BGEN64(x)  ℬ𝒾ℊℰ(x)  ℒ𝒾𝓉ℰ(__builtin_bswap64(x))       
#define BGEN32F(x) ℬ𝒾ℊℰ(x)  ℒ𝒾𝓉ℰ(({ union { float f;  uint32_t i; } u = {.f = (x)}; u.i = __builtin_bswap32(u.i); u.f; }))

// switch Little_Endian ⇔ Native
#define LTEN16(x)  ℒ𝒾𝓉ℰ(x)  ℬ𝒾ℊℰ(__builtin_bswap16(x))
#define LTEN32(x)  ℒ𝒾𝓉ℰ(x)  ℬ𝒾ℊℰ(__builtin_bswap32(x))         
#define LTEN64(x)  ℒ𝒾𝓉ℰ(x)  ℬ𝒾ℊℰ(__builtin_bswap64(x))
#define LTEN32F(x) ℒ𝒾𝓉ℰ(x)  ℬ𝒾ℊℰ(({ union { float f;  uint32_t i; } u = {.f = (x)}; u.i = __builtin_bswap32(u.i); u.f; }))
#define LTEN64F(x) ℒ𝒾𝓉ℰ(x)  ℬ𝒾ℊℰ(({ union { double f; uint64_t i; } u = {.f = (x)}; u.i = __builtin_bswap64(u.i); u.f; }))

#ifndef NO_RESTRICT // to cancel "restrict" (for debugging): make NO_RESTRICT=1
#define RESTRICT restrict
#else
#define RESTRICT
#endif

typedef bool *RESTRICT bool𐤐;

#define packed_enum enum __attribute__ ((packed))

typedef packed_enum { no=0, yes=1, unknown=2 } thool; // three-way "bool"

typedef packed_enum { 
    HARD_FAIL,   // display error and abort 
    SOFT_FAIL,   // silently return error
    WARNING_FAIL // display warning and return error
} FailType;

typedef packed_enum { RECON_OFF, RECON_ON, RECON_PREFIX_ONLY } ReconType;

// note: modern (but not older) x86 and ARM support unaligned acccess natively, however there is no performance penalty to __attribute__((aligned(1))).
typedef uint16_t __attribute__((aligned(1))) unaligned_uint16_t;
typedef uint32_t __attribute__((aligned(1))) unaligned_uint32_t;
typedef uint64_t __attribute__((aligned(1))) unaligned_uint64_t;
typedef float    __attribute__((aligned(1))) unaligned_float;

// uint40_t : a 5-byte unsigned integer
#define UINT40_MAX 0xffffffffffULL
typedef struct __attribute__((packed)) { // note: lo then hi even on Big Endian machines (simpler)
    uint32_t lo; 
    uint8_t hi; 
} uint40_t;
#define U40to64(b40)      (((uint64_t)(b40).hi << 32) | (uint64_t)(b40).lo)         
#define U40to64_LTEN(b40) (((uint64_t)(b40).hi << 32) | (uint64_t)LTEN32((b40).lo))         
#define U64to40(b64)      ((uint40_t){ .lo = (uint32_t)(b64), .hi = (b64) >> 32 })
#define U64to40_LTEN(b64) ((uint40_t){ .lo = LTEN32((uint32_t)(b64)), .hi = (b64) >> 32 })

typedef unsigned __int128 uint128_t;
typedef          __int128 int128_t;

𝓂𝒶𝒸(typedef int64_t off64_t;)

typedef uint128_t Timestamp;

// -----------------
// system parameters
// -----------------
#define GENOZIP_EXT ".genozip"

// envrionment variables (https://www.genozip.com/env-vars)
#define GENOZIP_REFERENCE  "GENOZIP_REFERENCE"  // reference file name (directory permitted for PIZ)
#define GENOZIP_NO_UPGRADE "GENOZIP_NO_UPGRADE" // equivalent to --no-upgrade
#define GENOZIP_LICENSE    "GENOZIP_LICENSE"    // equivalent to --licfile
#define GENOZIP_HOME       "GENOZIP_HOME"       // developer only
#define GENOZIP_TEST       "GENOZIP_TEST"       // developer only: code testing mode, set in test.sh

#define MAX_TAG_LEN 64   // including terminating nul (must be divisible by 8 for Tag struct)

#define DEFAULT_MAX_THREADS 8 // used if num_cores is not discoverable and the user didn't specifiy --threads

#define MEMORY_WARNING_THREASHOLD 0x100000000  // (4 GB) warning in some cases that we predict that user choices would cause us to consume more than this

#define NO_CALLBACK NULL

#define KB *((uint64_t)1<<10)
#define MB *((uint64_t)1<<20)
#define GB *((uint64_t)1<<30)
#define TB *((uint64_t)1<<40)
#define PB *((uint64_t)1<<50)

// ------------------------------------------------------------------------------------------------------------------------
// pointers used in header files - so we don't need to include the whole .h (and avoid cyclicity and save compilation time)
// ------------------------------------------------------------------------------------------------------------------------
typedef struct VBlock *RESTRICT VBlockP;
typedef const struct VBlock *RESTRICT ConstVBlockP;
#define NULL_VB ((VBlockP)0)
typedef struct VBlockPool *VBlockPoolP;
typedef struct File *RESTRICT FileP;
typedef const struct File *RESTRICT ConstFileP;
typedef struct Buffer *BufferP;
typedef const struct Buffer *ConstBufferP;
typedef struct Buffer *RESTRICT Buffer𐤐;
typedef struct ContainerItem *ContainerItemP;
typedef const struct ContainerItem *ConstContainerItemP;
typedef struct Context *RESTRICT ContextP;
#define CTX_NONE ((ContextP)0)
typedef const struct Context *RESTRICT ConstContextP;
typedef struct CtxNode *CtxNodeP;
typedef struct SectionHeader *SectionHeaderP;
typedef const struct SectionHeader *ConstSectionHeaderP;
typedef const struct SectionEnt *Section;
typedef struct Range *RangeP;
typedef const struct Range *ConstRangeP;
typedef struct Buffer *BitsP;
typedef const struct Buffer *ConstBitsP;
typedef struct Buffer *RESTRICT Bits𐤐;
typedef const struct Buffer *RESTRICT ConstBits𐤐;
typedef struct RAEntry *RAEntryP;
typedef const struct RAEntry *ConstRAEntryP;
typedef struct Mutex *MutexP;
typedef struct Serializer *SerializerP;
typedef struct Contig *ContigP;
typedef const struct Contig *ConstContigP;
typedef struct ContigPkg *ContigPkgP;
typedef const struct ContigPkg *ConstContigPkgP;
typedef const struct QnameFlavorStruct *QnameFlavor; 
typedef struct DispatcherData *Dispatcher;
typedef struct HuffmanChewer *HuffmanChewerP;
typedef struct HuffmanCodes *HuffmanCodesP;
typedef union BamCigarOp *BamCigarOpP;
typedef const union BamCigarOp *ConstBamCigarOpP;

// union of pointers to all sizes of containers. designed to avoid strict-aliasing issues. add as needed.
typedef union {
    // dereferencing is only through h, never through the other fields, but other fields (pointers) might be assigned
    struct Container_0 *RESTRICT h; 
    #define F(n) const struct Container_##n *c##n
    F(1);  F(2);  F(3);  F(4);  F(5);  F(6); F(7); F(8); F(9); F(10); 
    F(11); F(12); F(13); F(14); F(15); F(16); 
    F(NUM_DICTS); F(MAX_QNAME_ITEMS); F(MAX_TOKENS); F(MAX_FORMAT_FIELDS); F(FASTQ_NUM_TOP_LEVEL_FIELDS);
    F(NUM_SA_ITEMS) ; F(MAX_CB_ITEMS) ; F(MAX_CSQ_ITEMS); F(MAX_ALLELES); F(DOUBLE_MAX_ALLELES) ;
    #undef F
} ContainerP __attribute__((__transparent_union__));

// likewise, union of pointers to all sizes of multiplexors
typedef union {
    struct Multiplexer1000 *m; // dereference only through this (larger than the largest)
    #define M(n) const struct Multiplexer##n *m##n
    M(2); M(3); M(4); M(5); M(6); M(7); M(10);
    M(N_DOSAGES_IN_MUX); M(N_DOSAGEx7_IN_MUX); M(N_DOSAGEx51_IN_MUX); M(MAX_DP_FOR_MUX);
    #undef M
} MultiplexerP __attribute__((__transparent_union__));

typedef struct { char s[80];     } StrText;
typedef struct { char s[1 KB];   } StrText1K;
typedef struct { char s[4 KB];   } StrText4K;
typedef struct { char s[16 KB];  } StrText16K; 
typedef struct { char s[128 KB]; } StrText128K; 

#include "version.h" // must be after StrText definition

#define VB ((VBlockP)(vb))

// IMPORTANT: DATATYPES GO INTO THE FILE FORMAT - THEY CANNOT BE CHANGED (note: if updating, also update single-user-stats-helper.c)
typedef packed_enum { 
    DT_NONE=-1,   // used in the code logic, never written to the file
    DT_REF=0, DT_VCF=1, DT_SAM=2, DT_FASTQ=3, DT_FASTA=4, DT_GFF=5, DT_ME23=6, // these values go into SectionHeaderGenozipHeader.data_type
    DT_BAM=7, DT_GNRIC=9, 
    DT_PHYLIP=10, // OBSOLETE: 9.0.11 - 15.0.41 
    DT_CHAIN=11,  // OBSOLETE: 11.0.8 - 15.0.41
    DT_KRAKEN=12, // OBSOLETE: 12.0.2 - 15.0.41
    DT_LOCS=13, DT_BED=14, 
    DT_BCF=8, DT_CRAM=15, // used only for OUT_DT in piz and set in GenozipHeader.data_type. It is NOT used in Z_DT/TXT_DT/VB_DT.
    NUM_DATATYPES 
} DataType; 

#define Z_DT(dt)   (z_file->data_type   == (DT_##dt))
#define TXT_DT(dt) (txt_file->data_type == (DT_##dt))
#define VB_DT(dt)  (vb->data_type       == (DT_##dt))
#define OUT_DT(dt) (flag.out_dt         == (DT_##dt))

typedef enum { DTYPE_FIELD, DTYPE_1, DTYPE_2 } DictIdType;

#define DICT_ID_LEN    ((int)sizeof(uint64_t))    // VCF/GFF3 specs don't limit the field name (tag) length, we limit it to 8 chars. zero-padded. (note: if two fields have the same 8-char prefix - they will just share the same dictionary)
typedef union DictId {
    uint64_t num;             // num is just for easy comparisons - it doesn't have a numeric value and endianity should not be changed
    uint8_t id[DICT_ID_LEN];  // \0-padded ID
    uint16_t map_key[4];      // [0] is the main key into vb/z_file->d2d_map (other 3 are unused)
    struct {
        #define MAP_KEY(d) (__builtin_bswap16((d).map_key[0])) // note: swap so 2nd dict_id character is LSB - so  sub-contexts created with sub_dict_id (which differ by the 2nd char) appear near each other in d2d_map - usually in same L1 cache line (to do: don't swap on big endian (bug 1117)
        #define ALT_KEY(d) (0x10000 | ((d).alt_key.b0_4 << 11) | ((d).alt_key.b5_9 << 6) | ((d).alt_key.b10_14 << 1) | (d).alt_key.b15)
        uint64_t unused1 : 3;
        uint64_t b0_4    : 5; // 5 LSb from 1st character
        uint64_t unused2 : 3;
        uint64_t b5_9    : 5; // 5 LSb from 2nd character
        uint64_t unused3 : 3;
        uint64_t b10_14  : 5; // 5 LSb from 3rd character
        uint64_t unused4 : 7;
        uint64_t b15     : 1; // 1 LSb from 4th character
        uint64_t unused5 : 32;
    } alt_key;
} DictId __attribute__((__transparent_union__)); // DictId function parameters can receive arguments that are of the type of members of the union

typedef unsigned _BitInt(11) Did; // index of a context in vb->contexts or z_file->contexts / a counter of contexts
#define NUM_DICTS  2046   // Maximum number of contexts, also the max n_items in a container.
#define DID_EOL    ((Did)2046)
#define DID_NONE   ((Did)2047)
 
typedef uint8_t CompIType;    // comp_i 
#define COMP_MAIN ((CompIType)0)
#define COMP_ALL  ((CompIType)254)
#define COMP_NONE ((CompIType)255)
#define MAX_NUM_COMPS 254 
#define MAX_NUM_TXT_FILES_IN_ZFILE (MAX_NUM_COMPS-2) // A high number to support many FASTQs in Deep. This is the maximum bc CompIType is uint8_t. 2 components reserved for generated components (in SAM).

typedef uint32_t VBIType;       // vblock_i
typedef uint64_t CharIndex;     // index within dictionary
typedef int32_t WordIndex;      // used for word and node indices
typedef int64_t PosType64;      // used for position coordinate within a genome
typedef PosType64 *RESTRICT PosType64𐤐;
typedef int32_t PosType32;    
#define MAX_POS   ((PosType64)UINT32_MAX) // maximum allowed value for POS (constraint: fit into uint32 ctx.local). Note: in SAM the limit is 2^31-1
#define MAX_POS32 ((PosType64)0x7fffffff) // max value of a POS field in VCF and SAM per their specifications
#define NO_GPOS -1LL

typedef int32_t LineIType;      // line in vb->txt_file 
#define NO_LINE (-1)

typedef const char *rom;        // "read-only memory"
typedef const char *RESTRICT rom𐤐;      
typedef const uint8_t *bytes;   // read-only array of bytes
typedef const uint8_t *RESTRICT bytes𐤐;   

typedef uint8_t Ploidy;         // ploidy of a genotype

// note: part of SectionHeaderGenozipHeader and RefCache structures
typedef packed_enum { NO_MAKE_REF, MAKE_REF_TINY, MAKE_REF_SMALL, MAKE_REF_MEDIUM, MAKE_REF_LARGE, MAKE_REF_MINIMAL, MAKE_REF_OLD, NUM_MAKE_REF } MakeRefSize; 
#define MAKE_REF_SIZE_NAMES { "N/A",       "tiny",        "small",        "medium",        "large",        "minimal",        "old",             }

// a reference into txt_data
typedef struct { uint32_t index, len; } TxtWord; // 32b as VBs are limited to 2GB (usually used as reference into txt_data)
#define TXTWORD(snip) ((TxtWord){ .index = BNUMtxt (snip),    .len = snip##_len }) // get coordinates in txt_data
#define TXTWORDi(x,i) ((TxtWord){ .index = BNUMtxt (x##s[i]), .len = x##_lens[i] }) 

// a reference into a specific line
typedef struct { unaligned_uint16_t index/*in line*/; uint8_t len; } LineWord;  // short fields in short-read data
#define LONG_READ_LINE_INDEX_BITS 24
#define MAX_LONG_READ_LINE_INDEX ((1<<LONG_READ_LINE_INDEX_BITS) - 1)
typedef struct { uint32_t index : LONG_READ_LINE_INDEX_BITS; uint32_t len : 8; } LineWordL; // short fields in long-read data (line length is possibly > 64K) 
typedef struct { uint16_t index/*in line*/, len; } LineWordS;                   // long fields in short-read data
#define set_LineWord(dl, fld, str/*in vb*/, str_len) ({ if (IN_RANGE((int32_t)BNUMtxt(str) - (int32_t)(dl)->line_start, 0, 64 KB) && (str_len) < 256) \
                                                           (dl)->fld = (LineWord){ BNUMtxt(str) - (dl)->line_start, (str_len) }; })
#define set_LineWord_str(dl, fld, str/*in vb*/) set_LineWord((dl), fld, str, str##_len) 
#define LINEWORD(dl,snip)  ((LineWord) { .index = BNUMtxt (snip) - dl->line_start, .len = snip##_len }) // get coordinates in txt_data
#define LINEWORDL(dl,snip) ((LineWordL){ .index = BNUMtxt (snip) - dl->line_start, .len = snip##_len }) // get coordinates in txt_data

typedef struct __attribute__ ((packed,aligned(4))) { uint64_t index; uint32_t len; } BufWord; // see also ZWord

// a reference into data in z_file 
typedef struct { uint64_t index : 40; uint64_t len : 24; } ZWord; 
#define ZWORDtxt(snip) ((ZWord){ .index = BNUMtxt (snip), .len = snip##_len }) // get coordinates in txt_data

typedef union { // 64 bit
    int64_t i;
    double f;
    struct { float f, unused; } f32;  // used by bam_get_one_aux (note: struct due to clang)

    TxtWord;    // index into in txt_data (note: gcc/clang flag -fms-extensions is needed for this type of anonymous struct use)
    void *p; 
} ValueType __attribute__((__transparent_union__));
#define NO_VALUE ((ValueType){})

static inline bool is_p_in_range (const void *p, const void *start, uint64_t bytes)
{
    return p && start && (rom)p >= (rom)start && (rom)p < (rom)start + bytes;
}

// global parameters - set before any thread is created, and never change
extern uint32_t global_max_threads;
#define MAX_GLOBAL_MAX_THREADS 10000

extern char global_cmd[];            // set once in main()
extern unsigned file_i, n_files;

typedef enum { EXE_GENOZIP, EXE_GENOUNZIP, EXE_GENOCAT, EXE_GENOLS, NUM_EXE_TYPES } ExeType;
extern ExeType exe_type;

#define is_genozip   (exe_type == EXE_GENOZIP)
#define is_genounzip (exe_type == EXE_GENOUNZIP)
#define is_genocat   (exe_type == EXE_GENOCAT)
#define is_genols    (exe_type == EXE_GENOLS)


// global files (declared in file.c)
extern FileP z_file, txt_file; 

// IMPORTANT: This is part of the genozip file format. Also update codec.h/codec_args
// If making any changes, update arrays in 
// 1. CODEC_ARGS in codec.h 
// 2. for codecs that have a public file format, eg .zip: txtfile_set_seggable_size
// 3. for codecs used to compress sections: codec_show_time
typedef packed_enum { // 1 byte
    CODEC_UNKNOWN=0, CODEC_NONE=1, 
    
    // gzip codecs
    CODEC_GZ=2, CODEC_BGZF=20, CODEC_GZBL=40, // General GZIP codecs 
    CODEC_IL1M=34, CODEC_IL4M=39, // Illumina GZIP codecs 
    CODEC_MGZF=35, CODEC_MGSP=36, // MGI GZIP codecs
    CODEC_EMFL=37, CODEC_EMVL=38, // Element GZIP codecs
    CODEC_BAM=23,                 // treated as a gzip codec, with effective_codec=BGZF
    
    // other internal source codecs
    CODEC_BZ2=3, 

    // external source codecs (used by executing an external application)
    CODEC_XZ=21, CODEC_BCF=22, CODEC_CRAM=24, CODEC_ZIP=25, CODEC_ORA=32,

    // simple codecs used in genozip files
    CODEC_LZMA=4,  CODEC_BSC=5, CODEC_ST=47, /*CODEC_BZ2=3,*/
    CODEC_ARTA=44/*O0*/, CODEC_ARTB=16/*O1*/,  CODEC_ARTV=43/*striped O0*/, CODEC_ARTW=17/*striped O1*/, // Arithmetic codecs 
    CODEC_RANA=45/*O0*/, CODEC_RANB=6 /*O1*/,  CODEC_RANV=46/*striped O0*/, CODEC_RANW=7 /*striped O1*/, CODEC_RAN0=42/*rANS 32x16 O0*/,
    /*obsolete htscodecs packed: */CODEC_RANb=8, CODEC_RANw=9, CODEC_ARTb=18, CODEC_ARTw=19, 

    // complex codecs used in genozip files
    CODEC_ACGT    = 10, CODEC_XCGT = 11, // compress sequence data - slightly better compression LZMA, 20X faster (these compress NONREF and NONREF_X respectively)
    CODEC_HAPM    = 12, // compress a VCF haplotype matrix - transpose, then sort lines, then bz2. (discontinued)
    CODEC_GTSHARK = 14, // compress VCF haplotype matrix with gtshark (discontinued in v12)
    CODEC_PBWT    = 15, // compress VCF haplotype matrix with pbwt
    CODEC_DOMQ    = 13, // compress QUAL data dominated by a single character (mostly binned Illumina)
    CODEC_LONGR   = 26, // compress Nanopore QUAL data 
    CODEC_PACB    = 30, // compress PacBio QUAL data 
    CODEC_HOMP    = 28, // compress Ultima QUAL data  
    CODEC_TMPL    = 41, // compress Element QUAL data
    CODEC_SMUX    = 31, // compress some types of MGI QUAL data
    CODEC_NORMQ   = 27, // compress QUAL data
    CODEC_T0      = 29, // compress the T0:Z field (Ultima) 
    CODEC_OQ      = 33, // compress the OQ:Z field (mostly generated by GATK BQSR) 
    NUM_CODECS    = 48,
} Codec; 

// note: the numbering of the sections cannot be modified, for backward compatibility
typedef packed_enum { // 1 byte
    SEC_NONE            = -1, // doesn't appear in the file 

    SEC_RANDOM_ACCESS   = 0,  // Global section
    SEC_REFERENCE       = 1,  // Global section
    SEC_REF_IS_SET      = 2,  // Global section
    SEC_REF_HASH        = 3,  // Global section
    SEC_REF_RAND_ACC    = 4,  // Global section
    SEC_REF_CONTIGS     = 5,  // Global section
    SEC_GENOZIP_HEADER  = 6,  // Global section: SEC_GENOZIP_HEADER has been 6 since v2, so we can always read old versions' genozip header
    SEC_DICT_ID_ALIASES = 7,  // Global section
    SEC_TXT_HEADER      = 8,  // Per-component section
    SEC_VB_HEADER       = 9,  // Per-VB section
    SEC_DICT            = 10, // Global section
    SEC_B250            = 11, // Multiple sections per-VB
    SEC_LOCAL           = 12, // Multiple sections per-VB
    SEC_CHROM2REF_MAP   = 13, // Global section
    SEC_STATS           = 14, // Global section
    SEC_GZ_ISIZES       = 15, // Per-component section (optional): contains the uncompressed sizes of the source file mgzip block (called SEC_BGZF until 15.0.62 and SEC_MGZIP until 15.0.79)
    SEC_RECON_PLAN      = 16, // Per-component section (optional): used for DVCF v12-15.0.42, and for SAM gencomp v14-15.0.63
    SEC_COUNTS          = 17, // Global section: introduced v12
    SEC_REF_IUPACS      = 18, // Global section: introduced v12
    SEC_SUBDICTS        = 19, // Global section: introduced 15.0.25
    SEC_USER_MESSAGE    = 20, // Global section: introduced 15.0.30
    SEC_GENCOMP         = 21, // Section belonging to the SAM component (optional): used for SAM gencomp since v15.0.64
    SEC_HUFFMAN         = 22, // Section belonging to the SAM component (optional): huffman compression codes of QNAME (could be used for other data in the future)
    SEC_GZ_DIGESTS      = 23, // Per-component section (optional): 32b digests of each gz block in an exactable file: introduced 15.0.80
    NUM_SEC_TYPES 
} SectionType;

typedef enum { DATA_EXHAUSTED, READY_TO_COMPUTE, MORE_DATA_MIGHT_COME } DispatchStatus;

typedef enum { SKIP_PURPOSE_RECON,    // true if this section should be skipped when reading VB data for reconstruction
               SKIP_PURPOSE_PREPROC   // true if this section should be skipped when reading data for preprocessing (SAM: SA Loading FASTA: grep)
} SkipPurpose;
#define IS_SKIP(func) bool func (SectionType st, CompIType comp_i, DictId dict_id, uint8_t f8/*not SectionFlags due to #include dependencies*/, SkipPurpose purpose)
typedef IS_SKIP ((*Skip));

// PIZ / ZIP inspired by "We don't sell Duff. We sell Fudd"
typedef packed_enum { NO_COMMAND=0, ZIP='z', PIZ='d' /* this is unzip */, LIST='l', LICENSE='L', VERSION='V', HELP=140, SHOW_HEADERS=10, BIOPSY_BYTES=148, SHOW_BAI=11, GENERATE_IL1M=153, SHOW_FLAVOR=156, SHOW_GZ=157, DUMP_GZ_BLOCK=158, RM_CACHE=253, TEST_AFTER_ZIP=254 } CommandType; 
extern CommandType primary_command;
#define IS_ZIP           (flag.command == ZIP)
#define IS_PIZ           (flag.command == PIZ)
#define IS_LIST          (flag.command == LIST)
#define IS_SHOW_HEADERS  (flag.command == SHOW_HEADERS)
#define IS_SHOW_BAI      (flag.command == SHOW_BAI)
#define IS_SHOW_GZ       (flag.command == SHOW_GZ)
#define IS_DUMP_GZ_BLOCK (flag.command == DUMP_GZ_BLOCK)
#define IS_BIOPSY_BYTES  (flag.command == BIOPSY_BYTES)
#define IS_SHOW_FLAVOR   (flag.command == SHOW_FLAVOR)
#define IS_RM_CACHE      (flag.command == RM_CACHE)

typedef packed_enum { 
    NO_POOL,
    POOL_MAIN,    // used for all VBs, except non-pool VBs and BGZF VBs
    POOL_BGZF,    // PIZ only: used for BGZF-compression dispatcher
    POOL_MISC,    // Used for tasks that are embedded in the main PIZ or ZIP: for now: TASK_READ_TXT_HEADER
    POOL_NONPOOL, // pseudo-pool for NonPoolVBs
    NUM_POOLS
} VBlockPoolType;
#define POOL_NAMES    { "NO_POOL", "MAIN", "BGZF", "MISC", "NONPOOL" }

typedef packed_enum   { VB_ID_EVB, VB_ID_WRITER, VB_ID_SEGCONF, VB_ID_SCAN_VB, VB_ID_COMP_DEPN, NUM_NONPOOL_VBs } NonPoolVBs; 
#define NONPOOL_NAMES {      "EVB",     "WRITER",     "SEGCONF",     "SCAN_VB",     "COMP_DEPN" }

typedef uint16_t VBIDIndex;
typedef struct { // 2 bytes
    VBlockPoolType pool : 3;
    VBIDIndex index     : 12; // index in pool: [0, MAX_POOL_VBS)
    uint16_t unused     : 1;
} VBID; 

// tasks
typedef packed_enum { TASK_NONE, /*dispatcher tasks →*/ TASK_ZIP, TASK_PIZ, TASK_PIZ_REF, TASK_LOAD_EXT_REF, TASK_LOAD_STORED_REF, TASK_MAKE_REF_COMP, TASK_COMPRESS_REF, TASK_LOAD_REFHASH, TASK_MRH_DECIDE_OCCUPIER, TASK_MRH_OCCUPY, TASK_MRH_COMPRESS, TASK_UNCOMP_RECON_PLAN, TASK_COMP_TXT_HEADER, TASK_READ_TXT_HEADER, TASK_BAMASS_READ, TASK_BAMASS_LINK, TASK_ASSIGN_DICT_CODECS, TASK_COMP_DICTS, TASK_READ_DICTS_REF, TASK_READ_DICTS, TASK_BGZF,  /*non-dispatcher tasks →*/ TASK_EVB, TASK_WVB, TASK_SEGCONF, TASK_COMP_DEPN_BUF, TASK_FASTA_FILTER_GREP, TASK_SCAN_FOR_DEPN, NUM_TASKS } Task;
#define TASK_NAMES { "none",                         "zip",    "piz",    "piz_ref",    "load_ext_ref",    "load_stored_ref",    "make_ref_compress",    "compress_ref",    "load_refhash",    "mrh_decide_occupier",    "mrh_occupy",    "mrh_compress",    "uncomp_recon_plan",    "comp_txt_header",    "read_txt_header",    "bamass_read",    "bamass_link",    "assign_dict_codecs",    "comp_dicts",    "read_dicts_ref",    "read_dicts",    "bgzf", /*non-dispatcher tasks →*/     "evb",    "wvb",    "segconf",    "comp_depn_buf",    "fasta_filter_grep",    "scan_for_depn" }
#define IS_TASK(t) (vb->compute_task == TASK_##t)

extern VBlockP evb; // External VB

// threads
typedef int ThreadId;
#define THREAD_ID_NONE ((ThreadId)-1)

#define VER(maj) (z_file->genozip_ver.major >= (maj))
#define VER2(maj,min) (({ ASSERT0 ((maj) >= 15 && ((maj)>15 || (min)>=28), "VER2 can test versions starting 15.0.28"); /* optimized out */ \
                          VER_GE (z_file->genozip_ver, ((Version){(maj),(min)})); }))                      

#define EXACT_VER(maj) (z_file->genozip_ver.major == (maj))

// atomics
#define load_relaxed(var)        __atomic_load_n    (&var, __ATOMIC_RELAXED)
#define load_acquire(var)        __atomic_load_n    (&var, __ATOMIC_ACQUIRE)
#define store_relaxed(var,value) __atomic_store_n   (&var, (value), __ATOMIC_RELAXED)
#define store_release(var,value) __atomic_store_n   (&var, (value), __ATOMIC_RELEASE) 
#define add_relaxed(var, delta)  __atomic_add_fetch (&var, (typeof(var))(delta), __ATOMIC_RELAXED) // returns value after 
#define sub_relaxed(var, delta)  __atomic_sub_fetch (&var, (typeof(var))(delta), __ATOMIC_RELAXED) // returns value after 
#define increment_relaxed(var)   add_relaxed (var, 1) // returns value after incrementing
#define decrement_relaxed(var)   sub_relaxed (var, 1) // returns value after decrementing
#define test_and_set_relaxed(var) __atomic_test_and_set (&var, __ATOMIC_RELAXED)
#define cas_weak_relaxed(var,   expected, desired)  __atomic_compare_exchange_n (&(var), &(expected), (desired), true,  __ATOMIC_RELAXED, __ATOMIC_RELAXED)
#define cas_strong_relaxed(var, expected, desired)  __atomic_compare_exchange_n (&(var), &(expected), (desired), false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)
#define cas_strong_rel_acq(var, expected, desired)  __atomic_compare_exchange_n (&(var), &(expected), (desired), false, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)

// macros with arguments that evaluate only once 
#define MIN_(a, b) ({ typeof(a) _a_=(a); typeof(b) _b_=(b); (_a_ < _b_) ? _a_ : _b_; }) // GCC / clang "statement expressions" extension: https://gcc.gnu.org/onlinedocs/gcc/Statement-Exprs.html#Statement-Exprs
#define MAX_(a, b) ({ typeof(a) _a_=(a); typeof(b) _b_=(b); (_a_ > _b_) ? _a_ : _b_; })
#ifndef ABS
#define ABS(a) ({ typeof(a) _a_=(a); (_a_ >= 0) ? _a_ : -_a_; })
#endif
static inline uint64_t ABS64 (int64_t n) { return (n < 0) ? (uint64_t)(0 - (uint64_t)n) : (uint64_t)n; } // works for INT64_MIN too

#ifndef SQR 
#define SQR(x) ((x)*(x)) 
#endif
static inline double percent (double numerator, double denominator) { return denominator ? 100.0 * numerator / denominator : 0.0; }
static inline uint64_t fibonacci (uint64_t n, int n_bits) { return ((n * 11400714819323198485ULL) >> (64-n_bits)); }

#define MINIMIZE(var,new_val) ({ if ((new_val) < (var)) var = (new_val); })
#define MAXIMIZE(var,new_val) ({ if ((new_val) > (var)) var = (new_val); })

#define IN_RANGE(x,min,after) ((x) >= (min) && (x) < (after)) // half-open [min,after)
#define IN_RANGX(x,min,max)   ((x) >= (min) && (x) <= (max))  // closed [min,max]

#define MAXB64(x) ((uint64_t)((1ULL<<(x))-1))
#define MAXB(x) ((uint32_t)MAXB64(x))  // eg: MAXB(3) == 0b111 == 7

// round up or down to the nearest
#define ROUNDUP2(x)    (((x) + 1)       & ~(typeof(x))0x1) 
#define ROUNDDOWN2(x)  ((x)             & ~(typeof(x))0x1)
#define ROUNDUP4(x)    (((x) + 3)       & ~(typeof(x))0x3)
#define ROUNDDOWN4(x)  ((x)             & ~(typeof(x))0x3)
#define ROUNDUP8(x)    (((x) + 7)       & ~(typeof(x))0x7)
#define ROUNDDOWN8(x)  ((x)             & ~(typeof(x))0x7)
#define ROUNDUP16(x)   (((x) + 0xf)     & ~(typeof(x))0xf)
#define ROUNDDOWN16(x) ((x)             & ~(typeof(x))0xf)
#define ROUNDUP32(x)   (((x) + 0x1f)    & ~(typeof(x))0x1f)    
#define ROUNDDOWN32(x) ((x)             & ~(typeof(x))0x1f)
#define ROUNDUP64(x)   (((x) + 0x3f)    & ~(typeof(x))0x3f)
#define ROUNDDOWN64(x) ((x)             & ~(typeof(x))0x3f)
#define ROUNDUP512(x)  (((x) + 0x1ff)   & ~(typeof(x))0x1ff)    
#define ROUNDUP1M(x)   (((x) + 0xfffff) & ~(typeof(x))0xfffff) 

#define ARRAY_LEN(array) ((unsigned)(sizeof(array) / sizeof(array[0])))

#define IS_FLAG(flag, mask) (((flag) & (mask)) == (mask))

#define SWAP(a,b)     ({ typeof(a) tmp = a; a = b; b = tmp; })
#define SWAPbits(a,b) ({ uint64_t  tmp = a; a = b; b = tmp; })  // for unsigned bit fields

// safe snprintf for multiple-step string building 
#define SNPRINTF(out/*StrText*/, format, ...) \
    ({ out##_len += snprintf (&out.s[out##_len], sizeof(out.s)-out##_len, (format), __VA_ARGS__); out##_len = MIN_(out##_len, sizeof(out.s)); })

#define SNPRINTF0(out/*StrText*/, str) \
    ({ out##_len += snprintf (&out.s[out##_len], sizeof(out.s)-out##_len, (str)); out##_len = MIN_(out##_len, sizeof(out.s)); })

// note: second caller will skip block, even if first caller is still executing it
#define DO_ONCE static bool do_once=0; if (!test_and_set_relaxed (do_once))

// one lucky thread gets to execute the code, other threads stall
#define DO_ONCE_OR_STALL static bool do_once=0; if (test_and_set_relaxed (do_once)) stall(); else

// Strings - declarations
#define SNIP(len) uint32_t snip_len=(len); char snip[len]

#define STR(x)   rom x;        uint32_t x##_len
#define sSTR(x)  static rom x; static uint32_t x##_len
#define eSTR(x)  extern rom x; extern uint32_t x##_len
#define STR0(x)  rom x=NULL;   uint32_t x##_len=0
#define STRw(x)  char *x;      uint32_t x##_len    // writeable
#define STRw𐤐(x) char *RESTRICT x; uint32_t x##_len    // writeable
#define STRw0(x) char *x=NULL; uint32_t x##_len=0  // writeable, initialized
#define STRw0𐤐(x) char *RESTRICT x=NULL; uint32_t x##_len=0  
#define sSTRl(name,len) static char name[len]; static uint32_t name##_len = (len)
#define STRl(name,len) char name[len]; uint32_t name##_len
#define mSTR(name,multi) rom name##s[multi]; uint32_t name##_len##s[multi]
#define mSTRl(name,multi,len) char name##s[multi][len]; uint32_t name##_len##s[multi]
#define emSTRl(name,multi,len) extern char name##s[multi][len]; extern uint32_t name##_len##s[multi]
#define STRli(name,len) uint32_t name##_len = (len) ; char name[name##_len] // avoid evaluating len twice
#define STRlic(name,len) uint32_t name##_len = len ; char name[len]         // integer constant len
#define eSTRl(x) extern char x[]; extern uint32_t x##_len
#define txtSTR(x,txtword) rom x = Btxt ((txtword).index); uint32_t x##_len = (txtword).len
#define ASSERT_LAST_TXT_VALID(ctx) ASSERT (is_last_txt_valid(ctx), "%s.last_txt is INVALID", (ctx)->tag_name)
#define STRlast(name,did_i)    ASSERT_LAST_TXT_VALID(CTX(did_i)); rom name 𝓊𝓃𝓊𝓈ℯ𝒹 = last_txt((VBlockP)(vb), did_i); uint32_t name##_len 𝓊𝓃𝓊𝓈ℯ𝒹 = CTX(did_i)->last_txt.len
#define SETlast(name,did_i) ({ ASSERT_LAST_TXT_VALID(CTX(did_i));     name = last_txt((VBlockP)(vb), did_i);          name##_len = CTX(did_i)->last_txt.len; })

#define STR_ARRAY_(x,n) rom x##s[n]; uint32_t x##_lens[n]
#define STR_ARRAY(x,n) STR_ARRAY_(x,n); uint32_t n_##x##s 𝓊𝓃𝓊𝓈ℯ𝒹
#define STRl_ARRAY(x,n,l) char x##s[n][l]; uint32_t x##_lens[n]
#define eSTRl_ARRAY(x,n,l) extern char x##s[n][l]; extern uint32_t x##_lens[n]
#define sSTRl_ARRAY(x,n,l) static char x##s[n][l]; static uint32_t x##_lens[n]

// Strings - function parameters
#define STRp(x)   rom x,               uint32_t x##_len    
#define STR𐤐(x)   rom𐤐 x,              uint32_t x##_len    
#define STR8p(x)  bytes x,             uint32_t x##_len    
#define STR8𐤐(x)  bytes𐤐 x,            uint32_t x##_len    
#define STRc𐤐(x)  char *RESTRICT x,    uint32_t x##_len  // string is fixed-length, but editable 
#define STRc(x)   char *x,             uint32_t x##_len  // string is fixed-length, but editable 
#define STR8c(x)  uint8_t *x,          uint32_t x##_len
#define STR8c𐤐(x) uint8_t *RESTRICT x, uint32_t x##_len
#define pSTRp(x)  rom *x,              uint32_t *x##_len  
#define 𐤐STR𐤐(x)  rom𐤐 *RESTRICT x,    uint32_t *RESTRICT x##_len  
#define qSTRp(x)  char *x,             uint32_t *x##_len // function populates a string and updates its length
#define qSTR𐤐(x)  char *RESTRICT x,    uint32_t *RESTRICT x##_len // function populates a string and updates its length
#define qSTR8p(x) uint8_t *x,          uint32_t *x##_len 
#define STR𐤐s(x)  uint32_t n_##x##s, rom𐤐 RESTRICT *x##s, const uint32_t *RESTRICT x##_lens  

// Strings - function arguments
#define STRa(x)     x, x##_len                       
#define STRas(x)    n_##x##s, x##s, x##_lens                       
#define STRasi(x,i) (n_##x##s-(i)), &x##s[i], &x##_lens[i] // subset strating from item i
#define STRd(x)     x##_str, x##_len                   
#define STRb(buf)   (buf).data, (buf).len                  
#define STRb8(buf)  (uint8_t*)(buf).data, (buf).len                  
#define STRi(x,i)   x##s[i], x##_lens[i]             
#define qSTRi(x,i)  x##s[i], &x##_lens[i]             
#define pSTRa(x)    &x, &x##_len                      
#define qSTRa(x)    x, &x##_len                      
#define cSTR(x)     x, sizeof x-1                 // a use with a string literal
#define STRlst(did_i) last_txt (VB, (did_i)), vb->last_txt_len (did_i)
#define STRlstf(did_i) vb->last_txt_len (did_i), last_txt (VB, (did_i))
#define STRlst_(ctx) last_txtx (VB, (ctx)), (ctx)->last_txt.len

// for printf %.*s argument list
#define STRf(x)    ((int)x##_len), x
#define STRfNUL(x) ((int)x##_len), ((x) ? (x) : "(null)")
#define STRfi(x,i) x##_lens[i], x##s[i]
#define STRfb(buf) (int)(buf).len, (buf).data 
#define STRfw(txtword) (txtword).len, Btxt ((txtword).index) // used with TxtWord
#define STRfBw(buf,txtword) (txtword).len, Bc ((buf), (txtword).index) // used with TxtWord or ZWord
#define s_or_nil(x) ((x)!=1 ? "s" : "")
#define STRfN(x) (x), s_or_nil(x) // to match format eg "%u file%s" - singular or plural 
#define STRfQNAME dl->QNAME_len, dl_qname(dl)

#define STRtxt(txtword) Btxt ((txtword).index), (txtword).len // used with TxtWord
#define STRline(dl,fld) Btxt ((dl)->line_start + (dl)->fld.index), (dl)->fld.len // used with LineWord

#define STRcpy(dst,src)    ({ if (src##_len) { memcpy(dst,src,src##_len) ; dst##_len = src##_len; } })
#define STRcpyi(dst,i,src) ({ if (src##_len) { memcpy(dst##s[i],src,src##_len) ; dst##_lens[i] = src##_len; } })
#define STRset(dst,src)    ({ dst=src; dst##_len=src##_len; })
#define STRinc(x,n)        ({ typeof(n) my_n = (n)/*eval once*/; x += my_n; x##_len -= my_n; })
#define STRinci(x,i,n)     ({ typeof(n) my_n = (n)/*eval once*/; x##s[i] += my_n; x##_lens[i] -= my_n; })
#define STRdec(x,n)        ({ typeof(n) my_n = (n)/*eval once*/; x -= my_n; x##_len += my_n; })
#define STRLEN(x) (sizeof(x)-1) // length of constant strings excluding final \0. Allows \0 midstring which strlen doesn't 
#define _S(x) x, STRLEN(x)
#define _8(x) (bytes)x, STRLEN(x)
#define STRBw(buf,txtword) Bc ((buf), (txtword).index), (txtword).len // used with TxtWord
#define ARRAYp(name) uint32_t n_##name##s, rom name##s[], uint32_t name##_lens[] // function parameters
#define ARRAYa(name) n_##name##s, name##s, name##_lens // function arguments

// Getting and setting unaligned Little Endian words
#define GET_UINT16(p)  LTEN16 (*((unaligned_uint16_t *)(p)))
#define GET_UINT32(p)  LTEN32 (*((unaligned_uint32_t *)(p)))
#define GET_UINT64(p)  LTEN64 (*((unaligned_uint64_t *)(p)))
#define GET_FLOAT32(p) LTEN32F(*((unaligned_float    *)(p)))
#define GET_UINT8(p)   ((uint8_t)(((uint8_t*)(p))[0]))
#define GET_UINT24(p)  ({ uint8_t *_p=(uint8_t *)p; (uint32_t)GET_UINT16(_p) | ((uint32_t)(_p[2] << 16)); })

#define SET_UINT16(p,n) *((unaligned_uint16_t *)(p)) = LTEN16((uint16_t)n)
#define SET_UINT32(p,n) *((unaligned_uint32_t *)(p)) = LTEN32((uint32_t)n)
#define SET_UINT64(p,n) *((unaligned_uint64_t *)(p)) = LTEN64((uint64_t)n)
#define SET_UINT8(p,n)  ({ ((uint8_t*)(p))[0] = (n); })
#define SET_UINT24(p,n) ({ uint8_t *_p=(uint8_t *)(p); uint32_t _n=(n); SET_UINT16(_p,_n); _p[2]=_n>>16; })

// Temporary saving
#define SAVE_VALUE(var) typeof(var) save_##var = var 
#define TEMP_VALUE(var,temp) typeof(var) save_##var = var ; var = (temp)
#define RESET_VALUE(var) SAVE_VALUE(var) ; var=(typeof(var))(uint64_t)0
#define RESTORE_VALUE(var) var = save_##var

// returns true if new_value has been set
typedef enum { NO_NEW_VALUE, HAS_NEW_VALUE } HasNewValue;
#define SPECIAL_RECONSTRUCTOR(func) HasNewValue func (VBlockP vb, ContextP ctx, rom snip, uint32_t snip_len, ValueType *new_value, ReconType reconstruct)
#define SPECIAL_RECONSTRUCTOR_DT(func) HasNewValue func (VBlockP vb_/*vb_ instead of vb*/, ContextP ctx, rom snip, uint32_t snip_len, ValueType *new_value, ReconType reconstruct)
typedef SPECIAL_RECONSTRUCTOR ((*PizSpecialReconstructor));

#define SPECIAL(dt,num,name,func) \
    extern SPECIAL_RECONSTRUCTOR(func); \
    enum { dt##_SPECIAL_##name = (num + 32) }; // define constant - +32 to make it printable ASCII that can go into a snip 

// translations of Container items - when genounzipping one format translated to another
typedef unsigned _BitInt(5) TranslatorId;

#define TRANSLATOR_FUNC(func) int32_t func(VBlockP vb, ContextP ctx, char *recon, int32_t recon_len, uint32_t item_prefix_len, bool validate_only)
#define TRANSLATOR(src_dt,dst_dt,num,name,func)\
    extern TRANSLATOR_FUNC(func); \
    enum { src_dt##2##dst_dt##_##name = num }; // define constant
    
typedef struct { uint64_t qname; uint32_t seq, qual; } DeepHash;

#define QTYPE_LOWEST_VALUE -5
typedef enum { QSAM2  = -5, // SAM QNAME2, while segging deep (for example, consensus reads flavor)
               QSAM   = -4, // SAM qname, while segging deep
               Q1or3  = -3, // used in "only_q"
               QANY   = -2, 
               QNONE  = -1,
               QNAME1 = 0,  // QNAME is SAM/BAM, line1 of FASTQ up to first space
               QNAME2 = 1,  // FASTQ: either: the remainder of line1, but excluding AUX (name=value) data, OR the second (original) QNAME on an NCBI line3, but only if different than line1  
                            // SAM/BAM: A second flavor (eg of consensus reads)
               QLINE3 = 2,  // FASTQ: The NCBI QNAME on line3, but only if different than line1 
               QEMBED = 3,  // SAM/BAM/FASTQ: Embedded QNAME within another QNAME
               NUM_QTYPES } QType; // NOTE: NUM_QTYPES is in SectionHeaderTxtHeader 
#define QTYPE_NAME { "QSAM2"/*QTYPE_LOWEST_VALUE*/, "QSAM", "Q1or3", "QANY", "QNONE", "QNAME"/*0*/, "QNAME2", "LINE3", "EMBED" }
#define QTYPE_DID  {  FASTQ_QNAME,  FASTQ_QNAME2,  FASTQ_LINE3,  SAM_QEMBED }
#define QTYPE_DNUM { _FASTQ_QNAME, _FASTQ_QNAME2, _FASTQ_LINE3, _SAM_QEMBED }

// filter is called before reconstruction of a repeat or an item, and returns false if item should 
// not be processed. if not processed, contexts are not consumed. if we need the contexts consumed,
// the filter can either set *reconstruct=false and return true, or use a callback instead which is called after reconstruction,
// and erase the reconstructed txt_data.
// NOTE: for a callback to be called on items of a container, the Container.callback flag needs to be set
#define CONTAINER_FILTER_FUNC(func) bool func(VBlockP vb, DictId dict_id, ContainerP con, uint32_t rep, int item, ReconType *reconstruct)

// called after reconstruction of each repeat, IF Container.callback or Container.is_top_level is set
#define CONTAINER_CALLBACK(func) void func(VBlockP vb_, DictId dict_id, bool is_top_level, uint32_t rep, ContainerP con, \
                                           char *recon, int32_t recon_len, rom prefixes, uint32_t prefixes_len)

// called after reconstruction of an item, if CI1_ITEM_CB is specified
#define CONTAINER_ITEM_CALLBACK(func) void func(VBlockP vb_, ConstContainerItemP con_item, rom recon, uint32_t recon_len)

#define TXTHEADER_TRANSLATOR(func) void func (VBlockP comp_vb, BufferP txtheader_buf)

// IMPORTANT: This is part of the genozip file format. 
typedef packed_enum {  ENC_NONE = 0, ENC_AES256 = 1, NUM_ENCRYPTION_TYPES } EncryptionType;
#define ENC_NAMES { "NO_ENC", "AES256" }

// note: #pragma pack doesn't affect enums
typedef packed_enum { BGZF_LIBDEFLATE7=0, BGZF_ZLIB=1, BGZF_LIBDEFLATE19=2, BGZF_IGZIP=3, NUM_BGZF_LIBRARIES,
                      // the following are not part of the file format: used only in PIZ
                      BGZF_EXTERNAL_LIB, // level is sent to external compressor (used for BCF)
                      BGZF_NO_LIBRARY,
                      NUM_ALL_BGZF_LIBRARIES
                    } MgzipLibraryType; // constants for BGZF FlagsMgzip.library
#define BGZF_LIB_NAMES_LONG { "libdeflate_1.7", "zlib", "libdeflate_1.19", "igzip", "invalid", "external", "no_bgzf" }
#define BGZF_LIB_NAMES_SHRT { "libdef7",        "zlib", "libdef19",        "igzip", "invalid", "external", "no_bgzf" }

typedef packed_enum { BGZF_NOT_INITIALIZED    = -100,  
                      BGZF_EXACT              = -1,   // PIZ: use BGZF compression recorded in .genozip file 
                      BGZF_EXACT_STRICT       = -2,   // PIZ: user requested --bgzf=exact-strict
                      BGZF_EXACT_FAILED       = -3,   // PIZ: user requested --bgzf=exact[-strict], but it is not possible 
                      // 0->14 are valid compression levels in a library-dependent level-space
                      BGZF_MAX_LEVEL          = 14,
                      BGZF_COMP_LEVEL_UNKNOWN = 15 
                      #define BGZF_NO_BGZF      15    // meaning if bgzf_library=BGZF_NO_LIBRARY
} MgzipLevel;
#define IS_PIZ_EXACT (flag.bgzf == BGZF_EXACT || flag.bgzf == BGZF_EXACT_STRICT)

#define COMPRESSOR_CALLBACK(func)                                   \
void func (VBlockP vb,                                              \
           ContextP ctx, /* NULL if not compressing a context */    \
           LineIType vb_line_i,                                     \
           char *RESTRICT *line_data,                               \
           uint32_t *RESTRICT line_data_len,                        \
           uint32_t maximum_size, /* might be less than the size available if we're sampling in codec_assign_best_codec() */ \
           bool *RESTRICT is_rev) // QUAL and SEQ callbacks - must be returned in SAM/BAM and set to 0 elsewhere

#define COMPRESSOR_CALLBACK_DT(func)                                \
void func (VBlockP vb_,                                             \
           ContextP ctx, /* NULL if not compressing a context */    \
           LineIType vb_line_i,                                     \
           char *RESTRICT *line_data,                               \
           uint32_t *RESTRICT line_data_len,                        \
           uint32_t maximum_size, /* might be less than the size available if we're sampling in codec_assign_best_codec() */ \
           bool *RESTRICT is_rev)  // QUAL and SEQ callbacks - must be returned in SAM/BAM and set to 0 elsewhere

#define CALLBACK_NO_SIZE_LIMIT 0xffffffff // for maximum_size

typedef COMPRESSOR_CALLBACK (LocalGetLineCB);

#define SAFE_ASSIGNx(addr,char_val,x)   \
    char *__addr##x = (char*)(addr);    \
    char __save##x  = *__addr##x;       \
    *__addr##x = (char_val)
#define SAFE_RESTOREx(x) *__addr##x = __save##x

#define SAFE_ASSIGN(addr,char_val) SAFE_ASSIGNx ((addr), (char_val), _)

#define SAFE_NUL(addr) SAFE_ASSIGN((addr), 0)
#define SAFE_NULT(str) SAFE_ASSIGN((&str[str##_len]), 0)
#define SAFE_NULB(buf) SAFE_ASSIGN((BAFTc((buf))), 0)

#define SAFE_RESTORE SAFE_RESTOREx(_)

#define RESAFE_NUL(addr) ({ SAFE_RESTORE ; __addr_ = (char*)(addr); __save_ = *__addr_ ; *__addr_ = 0; })

// exit codes of the genozip process
typedef enum {             EXIT_OK=0, EXIT_GENERAL_ERROR=1, EXIT_INVALID_GENOZIP_FILE=2, EXIT_DOWNSTREAM_LOST=3, EXIT_SIGHUP=5, EXIT_SIGSEGV=6, EXIT_ABNORMAL=7, EXIT_STREAM=127/*value that doesn't overlap curl or wget exit codes*/, NUM_EXIT_CODES } ExitCode;
#define EXIT_CODE_NAMES { "EXIT_OK", "EXIT_GENERAL_ERROR", "EXIT_INVALID_GENOZIP_FILE", "EXIT_DOWNSTREAM_LOST", "EXIT_SIGHUP", "EXIT_SIGSEGV", "EXIT_ABNORMAL", [EXIT_STREAM]="EXIT_STREAM" }

[[noreturn]] extern void error_exit (bool show_stack, bool is_error);
#define exit_on_error(show_stack) error_exit (show_stack, true)
#define exit_ok                   error_exit (false, false)

extern FILE *info_stream;
extern bool is_info_stream_terminal; // is info_stream going to a terminal

static inline void iputc(char c) { fputc ((c), info_stream); } // no flushing

#define iprintf(format, ...)     ({ fprintf (info_stream, (format), __VA_ARGS__); fflush (info_stream); })
static inline void iprint0 (rom str) { fprintf (info_stream, "%s", str); fflush (info_stream); } 
static inline void iprint_newline (void) { fprintf (info_stream, "\n"); fflush (info_stream); } 

[[noreturn]] extern void stall (void);

extern rom main_input_filename (int file_i);

// _____________________
//      assertions
// ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾

extern void progress_newline(void);
extern StrText1K str_time (void);
extern StrText license_get_number (void);
extern rom report_support (void);
extern rom report_support_if_unexpected (void);
[[noreturn]] extern void error_assertinp_failed (rom format, ...);
[[noreturn]] extern void error_assert_failed (Caller caller, rom format, ...);
[[noreturn]] extern void error_restart (rom add_cmd_option, rom format, ...);
extern void warn (rom format, ...);

#define _ERR "❌ " // Error - usually causing termination
#define _WRN "⚠  " // Warning - the user did something legal but potentially harmful
#define _FYI "ℹ️ " // FYI - something happened that the user might want to be aware of
#define _TIP "💡 " // Tip - advice to user

#define ASSINP(condition, format, ...)       ({ if (__builtin_expect (!(condition), 0)) error_assertinp_failed ((format), ##__VA_ARGS__ ); })
#define ASSINP0(condition, string)           ASSINP (condition, string "%s", "")
#define ABORTINP(format, ...)                error_assertinp_failed ((format), ##__VA_ARGS__ )//({ progress_newline(); fprintf (stderr, "%s: ", global_cmd); fprintf (stderr, (format), __VA_ARGS__); fprintf (stderr, "\n"); fflush (stderr); exit_on_error(false);})
#define ABORTINP0(string)                    ABORTINP (string "%s", "")

#define ASSERT(condition, format, ...)       ({ if (__builtin_expect (!(condition), 0)) error_assert_failed (THIS_CODE_LINE, (format), ##__VA_ARGS__); })
#define ASSERT0(condition, string)           ASSERT (condition, string "%s", "")
#define ASSERTISNULL(p)                      ASSERT (!p, "expecting %s to be NULL", #p)
#define ASSERTNOTNULL(p)                     ASSERT (p, "%s is NULL", #p)
#define ASSERTNOTZEROn(n,name)               ASSERT ((n), "%s: %s=0", (name), #n)
#define ASSERTNOTZERO(n)                     ASSERT ((n), "%s=0", #n)
#define ASSERTISZERO(n)                      ASSERT (!(n), "%s!=0", #n)
#define ASSERTINRANGE(n, min, after)         ASSERT (IN_RANGE((n), (min), (after)), "%s=%"PRId64" ∉ [%"PRId64",%"PRId64")", #n, (int64_t)(n), (int64_t)(min), ((int64_t)(after)))
#define ASSERTINRANGX(n, min, max)           ASSERT (IN_RANGX((n), (min), (max)),   "%s=%"PRId64" ∉ [%"PRId64",%"PRId64"]", #n, (int64_t)(n), (int64_t)(min), ((int64_t)(max)))
#define ASSERT_SIZEOF(type, expected_size)   _Static_assert(sizeof(type) == (expected_size), "Expecting sizeof(" #type ") == " #expected_size) /* compile-time assertion */
#define ABORT(format, ...)                   error_assert_failed (THIS_CODE_LINE, (format), ##__VA_ARGS__)
#define ABORT0(string)                       ABORT (string "%s", "")

// Report an error: print always regardless of flag.quiet
#define ASSRET(condition, ret, format, ...)  ({ if (__builtin_expect (!(condition), 0)) { warn ((format), ##__VA_ARGS__); return ret; } })
#define ASSGOTO(condition, format, ...)      ({ if (__builtin_expect (!(condition), 0)) { warn ((format), ##__VA_ARGS__); goto error; } })

// A warning: report, but not if flag.quiet
#define WARN(format, ...)                    ({ if (!flag.quiet) warn ((format), ##__VA_ARGS__); })
#define WARN_IF(condition, format, ...)      ({ if (__builtin_expect ((condition), 0) && !flag.explicit_quiet) warn ((format), ##__VA_ARGS__); })
#define WARN_ONCE(format, ...)               ({ static bool warning_shown = false; if (!flag.quiet && !test_and_set_relaxed (warning_shown)) warn ((format), ##__VA_ARGS__); }) 

#define ASSERTW(condition, format, ...)      ({ if (__builtin_expect (!(condition), 0) && !flag.quiet) warn ((format), ##__VA_ARGS__); })
#define ASSERTWD(condition, format, ...)     ({ if (__builtin_expect (!(condition), 0) && flag.debug && !flag.quiet) warn ((format), ##__VA_ARGS__); })

#define ASSWRET(condition, ret, format, ...) ({ if (__builtin_expect (!(condition), 0)) { if (!flag.quiet) { warn ((format), ##__VA_ARGS__); } return ret; } })

// Critical error - restart with a flag that will solve the issue
#define RESTART(add_cmd_option, format, ...) ({ error_restart (add_cmd_option, (format), ##__VA_ARGS__); })
