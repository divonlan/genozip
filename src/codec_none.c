// ------------------------------------------------------------------
//   codec_none.c
//   Copyright (C) 2019-2026 Genozip Limited. Patent Pending.
//   Please see terms and conditions in the file LICENSE.txt
//
//   WARNING: Genozip is proprietary, not open source software. Modifying the source code is strictly prohibited
//   and subject to penalties specified in the license.

#include "compressor.h"
#include "vblock.h"
#include "buffer.h"

COMPRESS (codec_none_compress)
{
    if (*compressed_len < *uncompressed_len && soft_fail) 
        return false;
    
    ASSERT (*compressed_len >= *uncompressed_len, "\"%s\": expecting compressed_len=%u >= uncompressed_len=%u for ", name, *compressed_len, *uncompressed_len);

    if (get_line_cb) {
        char *next = compressed;
        for_line {
            char *start1=0;
            uint32_t len1=0;        
            
            get_line_cb (vb, ctx, line_i, &start1, &len1, *uncompressed_len - (next - compressed), NULL);

            if (start1 && len1) { memcpy (next, start1, len1); next += len1; }
        }
    }
    else
        memcpy (compressed, uncompressed, *uncompressed_len);

    *compressed_len = *uncompressed_len;

    return true;
}

UNCOMPRESS (codec_none_uncompress)
{
    // security: prevent an attacker from building a .genozip file with compressed_len > uncompressed_len overflowing the heap allocation
    ASSERT (uncompressed_len == compressed_len, "%s: ctx=%s name=%s: expecting uncompressed_len=%u == compressed_len=%u",
            VB_NAME, ctx ? ctx->tag_name : "N/A", name, uncompressed_len, compressed_len);

    memcpy (uncompressed_buf->data, compressed, compressed_len);
}

uint32_t codec_none_est_size (Codec codec, uint64_t uncompressed_len)
{
    return (uint32_t)uncompressed_len;
}
