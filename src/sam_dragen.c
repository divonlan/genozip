// ------------------------------------------------------------------
//   sam_dragen.c
//   Copyright (C) 2023-2026 Genozip Limited. Patent Pending.
//   Please see terms and conditions in the file LICENSE.txt
//
//   WARNING: Genozip is proprietary, not open source software. Modifying the source code is strictly prohibited,
//   under penalties specified in the license.

#include "sam_private.h"
#include "dyn_int.h"

void sam_dragen_seg_initialize (VBlockSAMP vb)
{
    seg_mux_init (vb, OPTION_sd_f, SAM_SPECIAL_sd, false, dragen_sd);

    ctx_consolidate_stats (VB, OPTION_ga_Z, OPTION_ga_CONTIG, OPTION_ga_POS, OPTION_ga_STRAND, OPTION_ga_CIGAR, OPTION_ga_MAPQ, OPTION_ga_NM, DID_EOL);

    ctx_set_no_stons (VB, OPTION_ga_STRAND, DID_EOL);
}

static int sd_channel_i (int seq_len, int as)
{
    return (seq_len == as);
}

void sam_dragen_seg_sd_f (VBlockSAMP vb, ZipDataLineSAM𐤐 dl, STRp(sd), ValueType numeric, unsigned add_bytes)
{
    if (dl->AS) { 
        int channel_i = sd_channel_i (dl->SEQ.len, dl->AS);
        ContextP channel_ctx = seg_mux_get_channel_ctx (VB, OPTION_sd_f, &vb->mux_dragen_sd, channel_i);

        sam_seg_float_as_snip (vb, channel_ctx, STRa(sd), numeric, add_bytes);

        seg_by_did (VB, STRa(vb->mux_dragen_sd.snip), OPTION_sd_f, 0); // de-multiplexer
    }

    // no AS in line (not expected in Dragen) or AS=0 (not expected either)
    else
        sam_seg_float_as_snip (vb, CTX(OPTION_sd_f), STRa(sd), numeric, add_bytes);
}

SPECIAL_RECONSTRUCTOR (sam_piz_special_sd)
{
    ContextP as_ctx;
    ASSPIZ0 (ctx_has_value_in_line_by_dict_id (vb, _OPTION_AS_i, &as_ctx), "AS:i was not reconstructed for this line");

    int channel_i = sd_channel_i (vb->seq_len, as_ctx->last_value.i);

    return reconstruct_demultiplex (vb, ctx, STRa(snip), channel_i, new_value, reconstruct);
}

// ga:Z is: "contig, pos, strand, CIGAR, mapQ, NM;". contig is not necessarily (and usually not) in the SAM header.
// Example: ga:Z:Edico_decoy_GRCh38_chrUn_JTFH01000594v1_decoy,1210,-,17S76M1D57M,0,12;
// Example: ga:Z:Edico_decoy_GRCh38_hub_3267197_GCA_009914755.4_hub_3267197_assembly_CP068263.2:0-15676637,5217078,+,4S147M,0,13; 
// See: https://help.dragen.illumina.com/product-guides/dragen-v4.5/dragen-host-software
void sam_dragen_seg_ga_Z (VBlockSAMP vb, STRp(ga), unsigned add_bytes)
{
    decl_ctx (OPTION_ga_Z);

    static const Container_6 container_ga = { 
        .n_items = 6,
        .repeats = 1,          
        .items   = { { .dict_id = { _OPTION_ga_CONTIG }, .separator = {','} }, // usually, not in the RNAME dict (extra contigs Illumina provides beyond the user's FASTA reference)
                     { .dict_id = { _OPTION_ga_POS    }, .separator = {','} },  
                     { .dict_id = { _OPTION_ga_STRAND }, .separator = {','} },  
                     { .dict_id = { _OPTION_ga_CIGAR  }, .separator = {','} },  
                     { .dict_id = { _OPTION_ga_MAPQ   }, .separator = {','} },  
                     { .dict_id = { _OPTION_ga_NM     }, .separator = {';'} } } 
    };

    static SegCallback callbacks[6] = { [SA_POS]   = sam_seg_0A_pos_cb, 
                                        [SA_CIGAR] = sam_seg_0A_cigar_cb, 
                                        [SA_MAPQ]  = sam_seg_0A_mapq_cb   };
     
    seg_struct (VB, ctx, &container_ga, STRa(ga), callbacks, add_bytes, true, CALLBACKS_CAN_FAIL);

    seg_set_last_txt (VB, ctx, STRa(ga));
}

static Container_3 XG_con = {
    .n_items  = 3,
    .repeats  = 1,
    .items[0] = { .dict_id.num = _OPTION_XG_LOC, .separator = "," }, // chr1_153816059_153816101
    .items[1] = { .dict_id.id  = "X1G_F1",       .separator = "," }, // 638 
    .items[2] = { .dict_id.id  = "X2G_F2",                        }, // 1[1M]1[2M]1[2M]
};

static Container_3 XG_locus_con = {
    .n_items  = 3,
    .repeats  = 1,
    .items[0] = { .dict_id.id = "X3G_CTG",  .separator = "_" }, // chr1
    .items[1] = { .dict_id.id = "X4G_STRT", .separator = "_" }, // 153816059 
    .items[2] = { .dict_id.id = "X5G_END",                   }, // 153816101
};


static Container_2 XG_F2_con = {
    .n_items  = 2,
    .repeats  = 1,
    .drop_final_repsep = true,
    .items[0] = { .dict_id.id = "X6G_INT",  .separator = "[" }, // 1
    .items[1] = { .dict_id.id = "X7G_CIGR", .separator = "]" }, // 1M 
};

// no squanking
static bool sam_seg_XG_cigar_cb (VBlockP vb, ContextP ctx, STRp(cigar), uint32_t repeat)
{
    // if its of the format "151M" we predict the number to be the length of SEQ.
    uint32_t M_len;
    if (cigar_len >= 2 && cigar[cigar_len-1] == 'M' && 
        str_get_uint32 (cigar, cigar_len-1, &M_len) && M_len == DATA_LINE (vb->line_i)->SEQ.len)

        seg_special0 (vb, SAM_SPECIAL_XG_ExtHunter_CIGAR, ctx, cigar_len);

    else if (cigar_len > MAX_CIGAR_LEN_IN_DICT)
        seg_add_to_local_string (VB, ctx, STRa(cigar), WITH_LOOKUP, cigar_len);
 
    // short CIGAR
    else 
        seg_by_ctx (vb, STRa(cigar), ctx, cigar_len);

    return true; // segged successfully
}

SPECIAL_RECONSTRUCTOR (sam_piz_special_XG_ExtHunter_CIGAR)
{
    if (reconstruct) {
        RECONSTRUCT_INT (CTX(SAM_SQBITMAP)->last_txt.len);
        RECONSTRUCT1 ('M');
    }

    return NO_NEW_VALUE;
}

// 1[1M]1[2M]1[2M]
static bool sam_seg_dragen_XG_F2 (VBlockP vb, ContextP ctx, STRp(f2), uint32_t repeat)
{
    static SegCallback callbacks[2] = { NULL, sam_seg_XG_cigar_cb };  
    seg_array_of_struct (vb, ctx, &XG_F2_con, STRa(f2), callbacks, NULL, f2_len);
    
    return true;
}

static bool sam_seg_XG_end_pos_cb (VBlockP vb, ContextP ctx, STRp(end_pos), uint32_t repeat)
{
    seg_pos_field (vb, ctx->did_i, ctx_get_ctx (vb, XG_locus_con.items[1].dict_id)->did_i, 0, 0, STRa(end_pos), 0, end_pos_len);
    return true; // segged successfully
}

// chr1_153816059_153816101
static bool sam_seg_dragen_XG_LOC (VBlockP vb, ContextP ctx, STRp(loc), uint32_t repeat)
{
    ZipDataLineSAM𐤐 dl = DATA_LINE (vb->line_i);
    ZipDataLineSAM𐤐 mate_dl = sam_has_mate ? DATA_LINE (VB_SAM->mate_line_i) : NULL;

    dl->XG_LOC = TXTWORD(loc); // for consumption by future mate                                                 

    bool do_mux = segconf.is_paired && !segconf.running;

    ContextP channel_ctx = do_mux ? seg_mux_get_channel_ctx (vb, ctx->did_i, &VB_SAM->mux_XG_LOC, !!mate_dl)
                                  : ctx;

    static SegCallback callbacks[3] = { sam_seg_0A_rname_cb, sam_seg_0A_pos_cb, sam_seg_XG_end_pos_cb };  

    if (mate_dl && str_issame_(STRa(loc), STRtxt (mate_dl->XG_LOC))) 
        seg_by_ctx (VB, STRa(copy_mate_XG_LOC_snip), channel_ctx, loc_len); 

    else 
        seg_struct (vb, channel_ctx, &XG_locus_con, STRa(loc), callbacks, loc_len, true, CALLBACKS_ALWAYS_SUCCEED);

    if (do_mux)
        seg_by_ctx (vb, STRa(VB_SAM->mux_XG_LOC.snip), ctx, 0); // de-multiplexer

    return true;
}

// Output by DRAGEN's repeat expansion analysis (ExpansionHunter)
// Examples: 
// XG:Z:chr1_153816059_153816101,1,1[1M]1[2M]1[2M]1[2M]1[2M]1[2M]1[2M]1[2M]1[2M]1[2M]1[2M]2[24M1X105M]
// XG:Z:chr1_153816059_153816101,638,0[151M]
void sam_exphunter_XG_Z (VBlockSAMP vb, ZipDataLineSAM𐤐 dl, STRp(xg), unsigned add_bytes)
{
    static SegCallback callbacks[3] = { sam_seg_dragen_XG_LOC, NULL, sam_seg_dragen_XG_F2 };  
    
    dyn_int_init_ctx (VB, ctx_get_ctx (vb, XG_con   .items[1].dict_id), 0);
    dyn_int_init_ctx (VB, ctx_get_ctx (vb, XG_F2_con.items[0].dict_id), 0);

    bool success = seg_struct (VB, CTX(OPTION_XG_Z), &XG_con, STRa(xg), callbacks, add_bytes, true, CALLBACKS_ALWAYS_SUCCEED);

    if (success && segconf.running && MP(UNKNOWN))
        segconf.sam_mapper = MP_EXPHUNTER;
}

