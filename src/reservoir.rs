// SPDX-License-Identifier: GPL-3.0-or-later
// Port of LAME 3.100 `reservoir.c`: Layer III bit reservoir accounting and ancillary bit draining.

use crate::MpegVersion;
use crate::frame::{GranuleInfo, SideInfo};
use crate::tables::BITRATE_TABLE;

/// Bit reservoir constraint mode (`MDB_DEFAULT`, `MDB_STRICT_ISO`, `MDB_MAXIMUM`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReservoirConstraint {
    /// LAME default (`8 * 1440 = 11520` bits, size of a 320 kbps 32 kHz frame).
    Default,
    /// Strict ISO/IEC 11172-3 max-bitrate frame buffer size.
    StrictIso,
    /// Absolute format maximum (`7680` bits/granule).
    Maximum,
}

/// Persistent Layer III bit reservoir controller (`sv_enc.ResvSize` / `ResvMax`).
#[derive(Debug, Clone)]
pub struct Reservoir {
    /// Current reservoir fullness in bits (`ResvSize`).
    pub resv_size: i32,
    /// Maximum allowed reservoir size for the active frame in bits (`ResvMax`).
    pub resv_max: i32,
    /// Maximum allowed frame+reservoir buffer size in bits (`cfg.buffer_constraint`).
    pub buffer_constraint: i32,
    /// Disable bit reservoir completely (`main_data_begin == 0` on every frame).
    pub disable_reservoir: bool,
    /// MPEG version (`Mpeg1`, `Mpeg2`, `Mpeg2_5`).
    pub version: MpegVersion,
    /// Sample rate in Hz.
    pub sample_rate_hz: u32,
    /// Side-info + 4-byte header length in bytes (`cfg.sideinfo_len`: `36`/`21` or `21`/`13`).
    pub sideinfo_len: usize,
    /// Number of granules per frame (`2` for MPEG-1, `1` for MPEG-2/2.5).
    pub mode_gr: usize,
}

impl Reservoir {
    /// Creates a new initialized bit reservoir for `(version, sample_rate_hz, sideinfo_len)`.
    pub fn new(
        version: MpegVersion,
        sample_rate_hz: u32,
        sideinfo_len: usize,
        disable_reservoir: bool,
        constraint: ReservoirConstraint,
    ) -> Self {
        let mode_gr = version.granules_per_frame();
        let buffer_constraint = max_frame_buffer_bits(version, sample_rate_hz, constraint);
        Self {
            resv_size: 0,
            resv_max: 0,
            buffer_constraint,
            disable_reservoir,
            version,
            sample_rate_hz,
            sideinfo_len,
            mode_gr,
        }
    }

    /// Computes frame length in bits for `(bitrate_index, padding)` (`bitstream.c:getframebits`).
    pub fn frame_bits(&self, bitrate_index: usize, padding: bool) -> i32 {
        let ver_idx = match self.version {
            MpegVersion::Mpeg2 => 0,
            MpegVersion::Mpeg1 => 1,
            MpegVersion::Mpeg2_5 => 2,
        };
        let kbps = BITRATE_TABLE[ver_idx][bitrate_index];
        debug_assert!(kbps > 0);
        let mult = if self.version == MpegVersion::Mpeg1 {
            2
        } else {
            1
        };
        let pad = i32::from(padding);
        8 * ((mult * 72_000 * kbps) / (self.sample_rate_hz as i32) + pad)
    }

    /// Updates `resv_max` at the start of a frame and returns `(full_frame_bits, mean_bits)` (`ResvFrameBegin`).
    pub fn frame_begin(
        &mut self,
        bitrate_index: usize,
        padding: bool,
        l3_side: &mut SideInfo,
    ) -> (i32, i32) {
        let frame_length = self.frame_bits(bitrate_index, padding);
        let mean_bits =
            (frame_length - (self.sideinfo_len as i32) * 8) / (self.mode_gr as i32);

        // `main_data_begin` is 9 bits in MPEG-1 (511 bytes = 4088 bits) and 8 bits in MPEG-2/2.5 (255 bytes = 2040 bits).
        let resv_limit = (8 * 256) * (self.mode_gr as i32) - 8;

        let maxmp3buf = self.buffer_constraint;
        let mut resv_max = maxmp3buf - frame_length;
        if resv_max > resv_limit {
            resv_max = resv_limit;
        }
        if resv_max < 0 || self.disable_reservoir {
            resv_max = 0;
        }
        self.resv_max = resv_max;

        let mut full_frame_bits =
            mean_bits * (self.mode_gr as i32) + self.resv_size.min(self.resv_max);
        if full_frame_bits > maxmp3buf {
            full_frame_bits = maxmp3buf;
        }

        l3_side.resv_drain_pre = 0;
        (full_frame_bits, mean_bits)
    }

    /// Computes `(targ_bits, extra_bits)` for one granule (`ResvMaxBits`).
    pub fn max_bits(
        &self,
        mean_bits: i32,
        cbr_second_granule: bool,
        substep_shaping: &mut u8,
    ) -> (i32, i32) {
        let mut resv_size = self.resv_size;
        let mut resv_max = self.resv_max;

        if cbr_second_granule {
            resv_size += mean_bits;
        }
        if (*substep_shaping & 1) != 0 {
            resv_max = ((resv_max as f32) * 0.9) as i32;
        }

        let mut targ_bits = mean_bits;
        let add_bits;
        if resv_size * 10 > resv_max * 9 {
            add_bits = resv_size - (resv_max * 9) / 10;
            targ_bits += add_bits;
            *substep_shaping |= 0x80;
        } else {
            add_bits = 0;
            *substep_shaping &= 0x7f;
            if !self.disable_reservoir && (*substep_shaping & 1) == 0 {
                targ_bits -= ((mean_bits as f32) * 0.1) as i32;
            }
        }

        let mut extra_bits = resv_size.min((self.resv_max * 6) / 10);
        extra_bits -= add_bits;
        if extra_bits < 0 {
            extra_bits = 0;
        }

        (targ_bits, extra_bits)
    }

    /// Deducts a finalized channel-granule's bit consumption from `resv_size` (`ResvAdjust`).
    #[inline]
    pub fn adjust(&mut self, gi: &GranuleInfo) {
        self.resv_size -= gi.part2_3_length + gi.part2_length;
    }

    /// Finalizes frame reservoir accounting, byte alignment, and `resv_drain_pre`/`post` (`ResvFrameEnd`).
    pub fn frame_end(&mut self, mean_bits: i32, l3_side: &mut SideInfo) {
        self.resv_size += mean_bits * (self.mode_gr as i32);
        let mut stuffing_bits = 0;
        l3_side.resv_drain_post = 0;
        l3_side.resv_drain_pre = 0;

        let rem = self.resv_size % 8;
        if rem != 0 {
            stuffing_bits += rem;
        }

        let over_bits = (self.resv_size - stuffing_bits) - self.resv_max;
        if over_bits > 0 {
            stuffing_bits += over_bits;
        }

        let mdb_bytes = (((l3_side.main_data_begin as i32) * 8).min(stuffing_bits)) / 8;
        l3_side.resv_drain_pre += 8 * mdb_bytes;
        stuffing_bits -= 8 * mdb_bytes;
        self.resv_size -= 8 * mdb_bytes;
        l3_side.main_data_begin -= mdb_bytes as usize;

        l3_side.resv_drain_post += stuffing_bits;
        self.resv_size -= stuffing_bits;
    }
}

/// Computes LAME's `get_max_frame_buffer_size_by_constraint` in bits.
pub fn max_frame_buffer_bits(
    version: MpegVersion,
    sample_rate_hz: u32,
    constraint: ReservoirConstraint,
) -> i32 {
    let ver_idx = match version {
        MpegVersion::Mpeg2 => 0,
        MpegVersion::Mpeg1 => 1,
        MpegVersion::Mpeg2_5 => 2,
    };
    let mult = if version == MpegVersion::Mpeg1 { 2 } else { 1 };
    let max_kbps = if sample_rate_hz < 16_000 {
        BITRATE_TABLE[ver_idx][8]
    } else {
        BITRATE_TABLE[ver_idx][14]
    };

    match constraint {
        ReservoirConstraint::Default => 8 * 1440,
        ReservoirConstraint::StrictIso => {
            8 * ((mult * 72_000 * max_kbps) / (sample_rate_hz as i32))
        }
        ReservoirConstraint::Maximum => 7680 * mult,
    }
}
