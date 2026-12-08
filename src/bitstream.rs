// SPDX-License-Identifier: GPL-3.0-or-later
// Port of LAME 3.100 `bitstream.c`: Layer III side-info ring buffer, `main_data_begin`
// bit-reservoir back-pointer assembly, Huffman codeword serialization, and ancillary bit draining.

use crate::{ChannelMode, MpegVersion};
use crate::frame::{GranuleInfo, SideInfo};
use crate::reservoir::Reservoir;
use crate::tables::{
    HT, NORM_TYPE, SHORT_TYPE, SLEN1_TAB, SLEN2_TAB, ScalefacBand, sample_rate_indices,
};

const MAX_HEADER_BUF: usize = 256;
const MAX_HEADER_LEN: usize = 40;
const LAME_SHORT_VER: &[u8] = b"3.100";

#[derive(Clone)]
struct HeaderSlot {
    write_timing: i32,
    ptr: usize,
    buf: [u8; MAX_HEADER_LEN],
}

impl Default for HeaderSlot {
    fn default() -> Self {
        Self {
            write_timing: 0,
            ptr: 0,
            buf: [0; MAX_HEADER_LEN],
        }
    }
}

/// Layer III bitstream formatter and header-interleaving buffer (`bitstream.c`).
#[derive(Clone)]
pub struct BitstreamWriter {
    headers: Vec<HeaderSlot>,
    h_ptr: usize,
    w_ptr: usize,
    ancillary_flag: u8,
    buf: Vec<u8>,
    buf_byte_idx: isize,
    buf_bit_idx: usize,
    totbit: i32,
    version: MpegVersion,
    sample_rate_hz: u32,
    samplerate_index: u8,
    channel_mode: ChannelMode,
    channels_out: usize,
    sideinfo_len: usize,
    disable_reservoir: bool,
}

impl std::fmt::Debug for BitstreamWriter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BitstreamWriter")
            .field("h_ptr", &self.h_ptr)
            .field("w_ptr", &self.w_ptr)
            .field("totbit", &self.totbit)
            .field("sideinfo_len", &self.sideinfo_len)
            .finish()
    }
}

impl BitstreamWriter {
    /// Initializes a new Layer III bitstream writer (`init_bit_stream_w`).
    pub fn new(
        version: MpegVersion,
        sample_rate_hz: u32,
        channel_mode: ChannelMode,
        disable_reservoir: bool,
    ) -> Self {
        let (_, samplerate_index) =
            sample_rate_indices(sample_rate_hz).expect("validated sample rate");
        let channels_out = if channel_mode == ChannelMode::Mono {
            1
        } else {
            2
        };
        let sideinfo_len = match (version, channels_out) {
            (MpegVersion::Mpeg1, 1) => 4 + 17,
            (MpegVersion::Mpeg1, _) => 4 + 32,
            (_, 1) => 4 + 9,
            (_, _) => 4 + 17,
        };

        let mut headers = vec![HeaderSlot::default(); MAX_HEADER_BUF];
        headers[0].write_timing = 0;

        Self {
            headers,
            h_ptr: 0,
            w_ptr: 0,
            ancillary_flag: 0,
            buf: Vec::with_capacity(16_384),
            buf_byte_idx: -1,
            buf_bit_idx: 0,
            totbit: 0,
            version,
            sample_rate_hz,
            samplerate_index,
            channel_mode,
            channels_out,
            sideinfo_len,
            disable_reservoir,
        }
    }

    /// Header + side-information byte count (`21` or `36` for MPEG-1; `13` or `21` for MPEG-2/2.5).
    pub const fn sideinfo_len(&self) -> usize {
        self.sideinfo_len
    }

    /// Formats one quantized frame into the internal byte buffer (`bitstream.c:format_bitstream`).
    pub fn format_bitstream(
        &mut self,
        sfb: &ScalefacBand,
        resv: &mut Reservoir,
        l3_side: &mut SideInfo,
        bitrate_index: usize,
        padding: bool,
        mode_ext: u8,
    ) {
        let bits_per_frame = resv.frame_bits(bitrate_index, padding);
        self.drain_into_ancillary(l3_side.resv_drain_pre);

        self.encode_side_info(l3_side, bitrate_index, padding, mode_ext, bits_per_frame);
        let mut bits = (8 * self.sideinfo_len) as i32;
        bits += self.write_main_data(sfb, l3_side);
        self.drain_into_ancillary(l3_side.resv_drain_post);
        bits += l3_side.resv_drain_post;

        let delta_bytes = (bits_per_frame - bits) / 8;
        if delta_bytes >= 0 {
            l3_side.main_data_begin += delta_bytes as usize;
        } else {
            l3_side.main_data_begin =
                l3_side.main_data_begin.saturating_sub((-delta_bytes) as usize);
        }

        let flush_check = self.compute_flushbits(bits_per_frame);
        debug_assert_eq!(
            flush_check, resv.resv_size,
            "flushbits ({flush_check}) != resv_size ({})",
            resv.resv_size
        );
        debug_assert_eq!(
            (l3_side.main_data_begin as i32) * 8,
            resv.resv_size,
            "main_data_begin*8 ({}) != resv_size ({})",
            l3_side.main_data_begin * 8,
            resv.resv_size
        );

        debug_assert_eq!(self.totbit % 8, 0);

        if self.totbit > 1_000_000_000 {
            for slot in &mut self.headers {
                slot.write_timing -= self.totbit;
            }
            self.totbit = 0;
        }
    }

    /// Flushes all pending frame headers and pads the final frame with ancillary bits (`flush_bitstream`).
    pub fn flush_bitstream(
        &mut self,
        resv: &mut Reservoir,
        l3_side: &mut SideInfo,
        last_bitrate_index: usize,
        last_padding: bool,
    ) {
        let last_frame_bits = resv.frame_bits(last_bitrate_index, last_padding);
        let flushbits = self.compute_flushbits(last_frame_bits);
        if flushbits < 0 {
            return;
        }
        self.drain_into_ancillary(flushbits);
        resv.resv_size = 0;
        l3_side.main_data_begin = 0;
    }

    /// Appends raw unframed bytes (such as the initial placeholder Xing/LAME tag frame) before audio headers (`add_dummy_byte`).
    pub fn add_dummy_bytes(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.putbits_noheaders(u32::from(b), 8);
            for slot in &mut self.headers {
                slot.write_timing += 8;
            }
        }
    }

    /// Drains all completed bytes currently buffered into `out` and returns the number of bytes appended (`copy_buffer`).
    pub fn take_completed_bytes(&mut self, out: &mut Vec<u8>) -> usize {
        if self.buf_byte_idx < 0 {
            return 0;
        }
        let n = (self.buf_byte_idx + 1) as usize;
        out.extend_from_slice(&self.buf[..n]);
        self.buf.clear();
        self.buf_byte_idx = -1;
        self.buf_bit_idx = 0;
        n
    }

    fn compute_flushbits(&self, bits_per_frame: i32) -> i32 {
        let first_ptr = self.w_ptr;
        let last_ptr = if self.h_ptr == 0 {
            MAX_HEADER_BUF - 1
        } else {
            self.h_ptr - 1
        };

        let mut flushbits = self.headers[last_ptr].write_timing - self.totbit;
        if flushbits >= 0 {
            let remaining_headers = if last_ptr >= first_ptr {
                1 + last_ptr - first_ptr
            } else {
                1 + last_ptr + MAX_HEADER_BUF - first_ptr
            };
            flushbits -= (remaining_headers * 8 * self.sideinfo_len) as i32;
        }
        flushbits += bits_per_frame;
        flushbits
    }

    fn ensure_buf_index(&mut self, idx: usize) {
        if idx >= self.buf.len() {
            self.buf.resize(idx + 1, 0);
        }
    }

    fn putheader_bits(&mut self) {
        let start = self.buf_byte_idx as usize;
        let end = start + self.sideinfo_len;
        self.ensure_buf_index(end);
        let hdr = self.headers[self.w_ptr].buf;
        self.buf[start..end].copy_from_slice(&hdr[..self.sideinfo_len]);
        self.buf_byte_idx += self.sideinfo_len as isize;
        self.totbit += (self.sideinfo_len * 8) as i32;
        self.w_ptr = (self.w_ptr + 1) & (MAX_HEADER_BUF - 1);
    }

    #[inline]
    fn putbits2(&mut self, val: u32, mut j: usize) {
        while j > 0 {
            if self.buf_bit_idx == 0 {
                self.buf_bit_idx = 8;
                self.buf_byte_idx += 1;
                let idx = self.buf_byte_idx as usize;
                self.ensure_buf_index(idx);
                if self.headers[self.w_ptr].write_timing == self.totbit {
                    self.putheader_bits();
                }
                let cur = self.buf_byte_idx as usize;
                self.ensure_buf_index(cur);
                self.buf[cur] = 0;
            }

            let k = j.min(self.buf_bit_idx);
            j -= k;
            self.buf_bit_idx -= k;

            let mask = if k == 32 { u32::MAX } else { (1u32 << k) - 1 };
            let bits = ((val >> j) & mask) as u8;
            let cur = self.buf_byte_idx as usize;
            self.buf[cur] |= bits << self.buf_bit_idx;
            self.totbit += k as i32;
        }
    }

    #[inline]
    fn putbits_noheaders(&mut self, val: u32, mut j: usize) {
        while j > 0 {
            if self.buf_bit_idx == 0 {
                self.buf_bit_idx = 8;
                self.buf_byte_idx += 1;
                let cur = self.buf_byte_idx as usize;
                self.ensure_buf_index(cur);
                self.buf[cur] = 0;
            }

            let k = j.min(self.buf_bit_idx);
            j -= k;
            self.buf_bit_idx -= k;

            let mask = if k == 32 { u32::MAX } else { (1u32 << k) - 1 };
            let bits = ((val >> j) & mask) as u8;
            let cur = self.buf_byte_idx as usize;
            self.buf[cur] |= bits << self.buf_bit_idx;
            self.totbit += k as i32;
        }
    }

    fn drain_into_ancillary(&mut self, mut remaining_bits: i32) {
        if remaining_bits <= 0 {
            return;
        }
        for &ch in b"LAME" {
            if remaining_bits >= 8 {
                self.putbits2(u32::from(ch), 8);
                remaining_bits -= 8;
            }
        }
        if remaining_bits >= 32 {
            for &ch in LAME_SHORT_VER {
                if remaining_bits >= 8 {
                    self.putbits2(u32::from(ch), 8);
                    remaining_bits -= 8;
                }
            }
        }
        while remaining_bits >= 1 {
            self.putbits2(u32::from(self.ancillary_flag), 1);
            if !self.disable_reservoir {
                self.ancillary_flag ^= 1;
            }
            remaining_bits -= 1;
        }
    }

    #[inline]
    fn writeheader(&mut self, val: u32, mut j: usize) {
        let slot = &mut self.headers[self.h_ptr];
        let mut ptr = slot.ptr;
        while j > 0 {
            let rem_in_byte = 8 - (ptr & 7);
            let k = j.min(rem_in_byte);
            j -= k;
            let mask = (1u32 << k) - 1;
            let bits = ((val >> j) & mask) as u8;
            slot.buf[ptr >> 3] |= bits << (rem_in_byte - k);
            ptr += k;
        }
        slot.ptr = ptr;
    }

    fn encode_side_info(
        &mut self,
        l3_side: &mut SideInfo,
        bitrate_index: usize,
        padding: bool,
        mode_ext: u8,
        bits_per_frame: i32,
    ) {
        self.headers[self.h_ptr].ptr = 0;
        self.headers[self.h_ptr].buf[..self.sideinfo_len].fill(0);

        let sync = if self.sample_rate_hz < 16_000 {
            0xffe_u32
        } else {
            0xfff_u32
        };
        let ver_bit = u32::from(self.version == MpegVersion::Mpeg1);
        let mode_bits = match self.channel_mode {
            ChannelMode::Stereo => 0_u32,
            ChannelMode::JointStereo => 1_u32,
            ChannelMode::Mono => 3_u32,
        };

        self.writeheader(sync, 12);
        self.writeheader(ver_bit, 1);
        self.writeheader(1, 2); // Layer III = 4 - 3 = 0b01
        self.writeheader(1, 1); // no CRC error protection (`!error_protection`)
        self.writeheader(bitrate_index as u32, 4);
        self.writeheader(u32::from(self.samplerate_index), 2);
        self.writeheader(u32::from(padding), 1);
        self.writeheader(0, 1); // extension
        self.writeheader(mode_bits, 2);
        self.writeheader(u32::from(mode_ext), 2);
        self.writeheader(0, 1); // copyright
        self.writeheader(1, 1); // original
        self.writeheader(0, 2); // emphasis

        if self.version == MpegVersion::Mpeg1 {
            self.writeheader(l3_side.main_data_begin as u32, 9);
            if self.channels_out == 2 {
                self.writeheader(u32::from(l3_side.private_bits), 3);
            } else {
                self.writeheader(u32::from(l3_side.private_bits), 5);
            }

            for ch in 0..self.channels_out {
                for band in 0..4 {
                    self.writeheader(u32::from(l3_side.scfsi[ch][band]), 1);
                }
            }

            for gr in 0..2 {
                for ch in 0..self.channels_out {
                    let gi = &mut l3_side.tt[gr][ch];
                    self.writeheader((gi.part2_3_length + gi.part2_length) as u32, 12);
                    self.writeheader((gi.big_values / 2) as u32, 9);
                    self.writeheader(gi.global_gain as u32, 8);
                    self.writeheader(gi.scalefac_compress as u32, 4);

                    if gi.block_type != NORM_TYPE {
                        self.writeheader(1, 1);
                        self.writeheader(gi.block_type as u32, 2);
                        self.writeheader(gi.mixed_block_flag as u32, 1);

                        for tbl in &mut gi.table_select[0..2] {
                            if *tbl == 14 {
                                *tbl = 16;
                            }
                        }
                        self.writeheader(gi.table_select[0] as u32, 5);
                        self.writeheader(gi.table_select[1] as u32, 5);
                        self.writeheader(gi.subblock_gain[0] as u32, 3);
                        self.writeheader(gi.subblock_gain[1] as u32, 3);
                        self.writeheader(gi.subblock_gain[2] as u32, 3);
                    } else {
                        self.writeheader(0, 1);
                        for tbl in &mut gi.table_select {
                            if *tbl == 14 {
                                *tbl = 16;
                            }
                        }
                        self.writeheader(gi.table_select[0] as u32, 5);
                        self.writeheader(gi.table_select[1] as u32, 5);
                        self.writeheader(gi.table_select[2] as u32, 5);
                        self.writeheader(gi.region0_count as u32, 4);
                        self.writeheader(gi.region1_count as u32, 3);
                    }
                    self.writeheader(gi.preflag as u32, 1);
                    self.writeheader(gi.scalefac_scale as u32, 1);
                    self.writeheader(gi.count1table_select as u32, 1);
                }
            }
        } else {
            self.writeheader(l3_side.main_data_begin as u32, 8);
            self.writeheader(u32::from(l3_side.private_bits), self.channels_out);

            for ch in 0..self.channels_out {
                let gi = &mut l3_side.tt[0][ch];
                self.writeheader((gi.part2_3_length + gi.part2_length) as u32, 12);
                self.writeheader((gi.big_values / 2) as u32, 9);
                self.writeheader(gi.global_gain as u32, 8);
                self.writeheader(gi.scalefac_compress as u32, 9);

                if gi.block_type != NORM_TYPE {
                    self.writeheader(1, 1);
                    self.writeheader(gi.block_type as u32, 2);
                    self.writeheader(gi.mixed_block_flag as u32, 1);

                    for tbl in &mut gi.table_select[0..2] {
                        if *tbl == 14 {
                            *tbl = 16;
                        }
                    }
                    self.writeheader(gi.table_select[0] as u32, 5);
                    self.writeheader(gi.table_select[1] as u32, 5);
                    self.writeheader(gi.subblock_gain[0] as u32, 3);
                    self.writeheader(gi.subblock_gain[1] as u32, 3);
                    self.writeheader(gi.subblock_gain[2] as u32, 3);
                } else {
                    self.writeheader(0, 1);
                    for tbl in &mut gi.table_select {
                        if *tbl == 14 {
                            *tbl = 16;
                        }
                    }
                    self.writeheader(gi.table_select[0] as u32, 5);
                    self.writeheader(gi.table_select[1] as u32, 5);
                    self.writeheader(gi.table_select[2] as u32, 5);
                    self.writeheader(gi.region0_count as u32, 4);
                    self.writeheader(gi.region1_count as u32, 3);
                }
                self.writeheader(gi.scalefac_scale as u32, 1);
                self.writeheader(gi.count1table_select as u32, 1);
            }
        }

        let old = self.h_ptr;
        debug_assert_eq!(self.headers[old].ptr, self.sideinfo_len * 8);
        self.h_ptr = (old + 1) & (MAX_HEADER_BUF - 1);
        self.headers[self.h_ptr].write_timing =
            self.headers[old].write_timing + bits_per_frame;
    }

    fn huffman_coder_count1(&mut self, gi: &GranuleInfo) -> i32 {
        let h = &HT[gi.count1table_select + 32];
        let mut bits = 0_i32;
        let mut idx = gi.big_values;
        let quads = (gi.count1 - gi.big_values) / 4;

        for _ in 0..quads {
            let mut huffbits = 0_u32;
            let mut p = 0usize;

            let v0 = gi.l3_enc[idx];
            if v0 != 0 {
                p += 8;
                if gi.xr[idx] < 0.0 {
                    huffbits += 1;
                }
            }

            let v1 = gi.l3_enc[idx + 1];
            if v1 != 0 {
                p += 4;
                huffbits <<= 1;
                if gi.xr[idx + 1] < 0.0 {
                    huffbits += 1;
                }
            }

            let v2 = gi.l3_enc[idx + 2];
            if v2 != 0 {
                p += 2;
                huffbits <<= 1;
                if gi.xr[idx + 2] < 0.0 {
                    huffbits += 1;
                }
            }

            let v3 = gi.l3_enc[idx + 3];
            if v3 != 0 {
                p += 1;
                huffbits <<= 1;
                if gi.xr[idx + 3] < 0.0 {
                    huffbits += 1;
                }
            }

            idx += 4;
            let code = huffbits + u32::from(h.table[p]);
            let len = usize::from(h.hlen[p]);
            self.putbits2(code, len);
            bits += len as i32;
        }
        bits
    }

    fn huffman_code(
        &mut self,
        tableindex: usize,
        start: usize,
        end: usize,
        gi: &GranuleInfo,
    ) -> i32 {
        if tableindex == 0 {
            return 0;
        }
        let h = &HT[tableindex];
        let linbits = usize::from(h.xlen);
        let mut bits = 0_i32;

        let mut i = start;
        while i < end {
            let mut cbits = 0_i32;
            let mut xbits = 0_i32;
            let mut xlen = usize::from(h.xlen);
            let mut ext = 0_u32;
            let mut x1 = gi.l3_enc[i] as usize;
            let mut x2 = gi.l3_enc[i + 1] as usize;

            if x1 != 0 {
                if gi.xr[i] < 0.0 {
                    ext += 1;
                }
                cbits -= 1;
            }

            if tableindex > 15 {
                if x1 >= 15 {
                    let lin_x1 = (x1 - 15) as u32;
                    ext |= lin_x1 << 1;
                    xbits = linbits as i32;
                    x1 = 15;
                }
                if x2 >= 15 {
                    let lin_x2 = (x2 - 15) as u32;
                    ext <<= linbits;
                    ext |= lin_x2;
                    xbits += linbits as i32;
                    x2 = 15;
                }
                xlen = 16;
            }

            if x2 != 0 {
                ext <<= 1;
                if gi.xr[i + 1] < 0.0 {
                    ext += 1;
                }
                cbits -= 1;
            }

            let lut_idx = x1 * xlen + x2;
            xbits -= cbits;
            cbits += i32::from(h.hlen[lut_idx]);

            self.putbits2(u32::from(h.table[lut_idx]), cbits as usize);
            self.putbits2(ext, xbits as usize);
            bits += cbits + xbits;
            i += 2;
        }
        bits
    }

    fn short_huffman_codebits(&mut self, sfb: &ScalefacBand, gi: &GranuleInfo) -> i32 {
        let reg1_start = (3 * sfb.s[3]).min(gi.big_values);
        let mut bits = self.huffman_code(gi.table_select[0], 0, reg1_start, gi);
        bits += self.huffman_code(gi.table_select[1], reg1_start, gi.big_values, gi);
        bits
    }

    fn long_huffman_codebits(&mut self, sfb: &ScalefacBand, gi: &GranuleInfo) -> i32 {
        let bigvalues = gi.big_values;
        let i1 = gi.region0_count + 1;
        let reg1_start = sfb.l[i1].min(bigvalues);
        let i2 = i1 + gi.region1_count + 1;
        let reg2_start = sfb.l[i2].min(bigvalues);

        let mut bits = self.huffman_code(gi.table_select[0], 0, reg1_start, gi);
        bits += self.huffman_code(gi.table_select[1], reg1_start, reg2_start, gi);
        bits += self.huffman_code(gi.table_select[2], reg2_start, bigvalues, gi);
        bits
    }

    fn write_main_data(&mut self, sfb: &ScalefacBand, l3_side: &SideInfo) -> i32 {
        let mut tot_bits = 0_i32;

        if self.version == MpegVersion::Mpeg1 {
            for gr in 0..2 {
                for ch in 0..self.channels_out {
                    let gi = &l3_side.tt[gr][ch];
                    let slen1 = SLEN1_TAB[gi.scalefac_compress];
                    let slen2 = SLEN2_TAB[gi.scalefac_compress];
                    let mut data_bits = 0_i32;

                    for band in 0..gi.sfbdivide {
                        if gi.scalefac[band] == -1 {
                            continue;
                        }
                        self.putbits2(gi.scalefac[band] as u32, slen1);
                        data_bits += slen1 as i32;
                    }
                    for band in gi.sfbdivide..gi.sfbmax {
                        if gi.scalefac[band] == -1 {
                            continue;
                        }
                        self.putbits2(gi.scalefac[band] as u32, slen2);
                        data_bits += slen2 as i32;
                    }
                    debug_assert_eq!(data_bits, gi.part2_length);

                    if gi.block_type == SHORT_TYPE {
                        data_bits += self.short_huffman_codebits(sfb, gi);
                    } else {
                        data_bits += self.long_huffman_codebits(sfb, gi);
                    }
                    data_bits += self.huffman_coder_count1(gi);
                    debug_assert_eq!(data_bits, gi.part2_3_length + gi.part2_length);
                    tot_bits += data_bits;
                }
            }
        } else {
            for ch in 0..self.channels_out {
                let gi = &l3_side.tt[0][ch];
                let mut data_bits = 0_i32;
                let mut scale_bits = 0_i32;
                let mut band = 0usize;

                if gi.block_type == SHORT_TYPE {
                    for partition in 0..4 {
                        let sfbs = gi.sfb_partition_table[partition] / 3;
                        let slen = gi.slen[partition];
                        for _ in 0..sfbs {
                            self.putbits2(gi.scalefac[band * 3].max(0) as u32, slen);
                            self.putbits2(gi.scalefac[band * 3 + 1].max(0) as u32, slen);
                            self.putbits2(gi.scalefac[band * 3 + 2].max(0) as u32, slen);
                            scale_bits += (3 * slen) as i32;
                            band += 1;
                        }
                    }
                    data_bits += self.short_huffman_codebits(sfb, gi);
                } else {
                    for partition in 0..4 {
                        let sfbs = gi.sfb_partition_table[partition];
                        let slen = gi.slen[partition];
                        for _ in 0..sfbs {
                            self.putbits2(gi.scalefac[band].max(0) as u32, slen);
                            scale_bits += slen as i32;
                            band += 1;
                        }
                    }
                    data_bits += self.long_huffman_codebits(sfb, gi);
                }
                data_bits += self.huffman_coder_count1(gi);
                debug_assert_eq!(data_bits, gi.part2_3_length);
                debug_assert_eq!(scale_bits, gi.part2_length);
                tot_bits += scale_bits + data_bits;
            }
        }

        tot_bits
    }
}
